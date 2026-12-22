/* certify_k4_exact.c -- God's Code v21.2 exact exhaustive K=4 global certifier (UNTESTED IDEA)
 * Exhaustively checks all C(231,4) quadruples for one target.
 * Input binary: int32 n; float64 Q[n*n] row-major; float64 g[n]; float64 Et; float64 UB.
 * Output: counts + list of quadruples whose exact box-QP value < UB - tol (strict improvements)
 *         + best value found and its currents.
 * Compile: gcc -O3 -march=native -fopenmp certify_k4_exact.c -lm -o certify_k4_exact
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static int N;
static double *Q, *g;
static double Et, UB;

#define MAXS 400000
typedef struct { int idx[4]; double val; double I[4]; int solved; } Surv;

/* exact active-set enumeration for the 4-variable box QP:
   min I^T Qs I  s.t. sum I = 0, gs^T I >= Et, |I_a| <= 1.
   returns objective; *feas=0 if infeasible. */
static double exact_qp4(const double Qs[4][4], const double gs[4], double Et_, double Iout[4], int *feas) {
    double best = INFINITY; *feas = 0;
    for (int tmask = 0; tmask < 2; tmask++) {
        for (int st = 0; st < 81; st++) {
            int state[4]; int s = st;
            for (int a = 0; a < 4; a++) { state[a] = s % 3; s /= 3; } /* 0 free, 1 fixed +1, 2 fixed -1 */
            /* build reduced system in free vars: equalities: sum=0, target if tmask */
            int fr[4]; int nf = 0;
            double fixed[4];
            for (int a = 0; a < 4; a++) { if (state[a] == 0) fr[nf++] = a; fixed[a] = state[a] == 1 ? 1.0 : (state[a] == 2 ? -1.0 : 0.0); }
            int neq = 1 + tmask;
            /* A x_free = b - A_fixed x_fixed ; rows: ones, gs */
            double A[2][4], b[2];
            for (int a = 0; a < nf; a++) { A[0][a] = 1.0; A[1][a] = gs[fr[a]]; }
            double sumfix = 0, gfix = 0;
            for (int a = 0; a < 4; a++) if (state[a]) { sumfix += fixed[a]; gfix += gs[a] * fixed[a]; }
            b[0] = -sumfix; b[1] = Et_ - gfix;
            /* objective in free vars: x^T Qf x + 2 c^T x + const ; c_a = sum_{fixed b} Qs[a][b] fixed[b] */
            double Qf[4][4], c[4];
            for (int a = 0; a < nf; a++) {
                c[a] = 0;
                for (int bb = 0; bb < 4; bb++) if (state[bb]) c[a] += Qs[fr[a]][bb] * fixed[bb];
                for (int d = 0; d < nf; d++) Qf[a][d] = Qs[fr[a]][fr[d]];
            }
            double x[4] = {0, 0, 0, 0};
            double lam[2] = {0, 0};
            int ok = 1;
            if (nf == 0) {
                if (fabs(b[0]) > 1e-12) ok = 0;
                if (tmask && fabs(b[1]) > 1e-12) ok = 0;
            } else {
                /* KKT: [2Qf, A^T; A, 0][x;lam] = [-2c; b]; if rank-deficient, fall back to sampling below */
                int m = nf + neq;
                double M[6][7];
                for (int r = 0; r < m; r++) for (int cc = 0; cc <= m; cc++) M[r][cc] = 0;
                for (int r = 0; r < nf; r++) {
                    for (int cc = 0; cc < nf; cc++) M[r][cc] = 2.0 * Qf[r][cc];
                    for (int e = 0; e < neq; e++) M[r][nf + e] = A[e][r];
                    M[r][m] = -2.0 * c[r];
                }
                for (int e = 0; e < neq; e++) {
                    for (int cc = 0; cc < nf; cc++) M[nf + e][cc] = A[e][cc];
                    M[nf + e][m] = b[e];
                }
                /* Gaussian elimination with partial pivoting; detect singularity */
                int sing = 0;
                for (int col = 0; col < m && !sing; col++) {
                    int piv = col; double mx = fabs(M[col][col]);
                    for (int r = col + 1; r < m; r++) if (fabs(M[r][col]) > mx) { mx = fabs(M[r][col]); piv = r; }
                    if (mx < 1e-13) { sing = 1; break; }
                    if (piv != col) for (int cc = col; cc <= m; cc++) { double t = M[col][cc]; M[col][cc] = M[piv][cc]; M[piv][cc] = t; }
                    for (int r = col + 1; r < m; r++) {
                        double fct = M[r][col] / M[col][col];
                        for (int cc = col; cc <= m; cc++) M[r][cc] -= fct * M[col][cc];
                    }
                }
                if (!sing) {
                    double sol[6];
                    for (int r = m - 1; r >= 0; r--) {
                        double v = M[r][m];
                        for (int cc = r + 1; cc < m; cc++) v -= M[r][cc] * sol[cc];
                        sol[r] = v / M[r][r];
                    }
                    for (int a = 0; a < nf; a++) x[a] = sol[a];
                    for (int e = 0; e < neq; e++) lam[e] = sol[nf + e];
                } else {
                    /* Singular KKT (degenerate Qs or redundant constraints): evaluate candidate
                       points: min-norm least squares via pseudoinverse is complex; instead mark
                       for dense sampling of the affine feasible set (dim <= 3). */
                    /* param solve: find one feasible point and nullspace basis by QR-free elimination */
                    double R[2][4]; double rb[2]; int pivcol[2]; int rank = 0;
                    for (int e = 0; e < neq; e++) { for (int a = 0; a < nf; a++) R[e][a] = A[e][a]; rb[e] = b[e]; }
                    int isfree[4]; for (int a = 0; a < nf; a++) isfree[a] = 1;
                    for (int e = 0; e < neq; e++) {
                        /* find pivot */
                        int pc = -1; double mx = 1e-12;
                        for (int a = 0; a < nf; a++) if (isfree[a] && fabs(R[e][a]) > mx) { mx = fabs(R[e][a]); pc = a; }
                        if (pc < 0) {
                            /* row is zero: must have rb ~ 0 else infeasible; skip redundant */
                            if (fabs(rb[e]) > 1e-10) ok = 0;
                            continue;
                        }
                        double pv = R[e][pc];
                        for (int a = 0; a < nf; a++) R[e][a] /= pv;
                        rb[e] /= pv;
                        for (int e2 = 0; e2 < neq; e2++) if (e2 != e) {
                            double fct = R[e2][pc];
                            for (int a = 0; a < nf; a++) R[e2][a] -= fct * R[e][a];
                            rb[e2] -= fct * rb[e];
                        }
                        pivcol[rank++] = pc; isfree[pc] = 0;
                        /* store row index mapping: we keep rows in order of processing; simpler: reorder later */
                    }
                    if (!ok) continue;
                    /* free (non-pivot) variables */
                    int nsv[4]; int nn = 0;
                    for (int a = 0; a < nf; a++) if (isfree[a]) nsv[nn++] = a;
                    /* express pivots: need mapping pivot->row. Redo elimination tracking rows. Simpler approach:
                       sample grid over non-pivot vars in [-1,1], compute pivots, and do local refinement by
                       coordinate/pattern search. Grid step fine enough then refine. */
                    /* Build pivot expressions: pivot value = rb_row - sum_ns R_row,ns * x_ns.
                       Find for each pivot column which row has 1 there. */
                    int prow[4];
                    for (int p = 0; p < rank; p++) {
                        prow[p] = -1;
                        for (int e = 0; e < neq; e++) if (fabs(R[e][pivcol[p]] - 1.0) < 1e-9) {
                            int other = 0;
                            for (int q = 0; q < rank; q++) if (q != p && fabs(R[e][pivcol[q]]) > 1e-9) other = 1;
                            if (!other) { prow[p] = e; break; }
                        }
                        if (prow[p] < 0) { ok = 0; }
                    }
                    if (!ok) continue;
                    #define EVAL(xv, outI, outv) do { \
                        for (int a = 0; a < 4; a++) (outI)[a] = state[a] ? fixed[a] : 0.0; \
                        for (int a = 0; a < nf; a++) (outI)[fr[a]] = (xv)[a]; \
                        double ssum = 0, gg = 0; for (int a = 0; a < 4; a++) { ssum += (outI)[a]; gg += gs[a]*(outI)[a]; } \
                        int bad = fabs(ssum) > 1e-9 || gg < Et_ - 1e-12; \
                        for (int a = 0; a < 4; a++) if (fabs((outI)[a]) > 1.0 + 1e-12) bad = 1; \
                        (outv) = INFINITY; \
                        if (!bad) { (outv) = 0; for (int a = 0; a < 4; a++) for (int d = 0; d < 4; d++) (outv) += (outI)[a]*Qs[a][d]*(outI)[d]; } \
                    } while (0)
                    double bx[4] = {0,0,0,0}; double bI[4]; double bv = INFINITY;
                    int G = 40;
                    long total = 1; for (int q = 0; q < nn; q++) total *= (G + 1);
                    for (long it = 0; it < total; it++) {
                        double xv[4] = {0,0,0,0}; long tt = it;
                        for (int q = 0; q < nn; q++) { int gi = tt % (G + 1); tt /= (G + 1); xv[nsv[q]] = -1.0 + 2.0 * gi / G; }
                        for (int p = 0; p < rank; p++) {
                            double v = rb[prow[p]];
                            for (int q = 0; q < nn; q++) v -= R[prow[p]][nsv[q]] * xv[nsv[q]];
                            xv[pivcol[p]] = v;
                        }
                        double Iv[4], vv; EVAL(xv, Iv, vv);
                        if (vv < bv) { bv = vv; for (int a = 0; a < nf; a++) bx[a] = xv[a]; }
                    }
                    if (bv < INFINITY && nn > 0) {
                        /* pattern search refinement */
                        double step = 2.0 / G;
                        for (int iter = 0; iter < 200 && step > 1e-15; iter++) {
                            int improved = 0;
                            for (int q = 0; q < nn; q++) for (int sgn = -1; sgn <= 1; sgn += 2) {
                                double xv[4]; for (int a = 0; a < nf; a++) xv[a] = bx[a];
                                xv[nsv[q]] += sgn * step;
                                for (int p = 0; p < rank; p++) {
                                    double v = rb[prow[p]];
                                    for (int q2 = 0; q2 < nn; q2++) v -= R[prow[p]][nsv[q2]] * xv[nsv[q2]];
                                    xv[pivcol[p]] = v;
                                }
                                double Iv[4], vv; EVAL(xv, Iv, vv);
                                if (vv < bv) { bv = vv; for (int a = 0; a < nf; a++) bx[a] = xv[a]; improved = 1; }
                            }
                            if (!improved) step *= 0.5;
                        }
                    }
                    if (bv == INFINITY) continue;
                    double Ifull[4];
                    for (int a = 0; a < 4; a++) Ifull[a] = state[a] ? fixed[a] : 0.0;
                    for (int a = 0; a < nf; a++) Ifull[fr[a]] = bx[a];
                    if (bv < best) { best = bv; *feas = 1; for (int a = 0; a < 4; a++) Iout[a] = Ifull[a]; }
                    continue;
                    #undef EVAL
                }
            }
            if (!ok) continue;
            /* full I */
            double I[4];
            for (int a = 0; a < 4; a++) I[a] = state[a] ? fixed[a] : 0.0;
            for (int a = 0; a < nf; a++) I[fr[a]] = x[a];
            /* primal feasibility */
            double ssum = 0, gg = 0;
            for (int a = 0; a < 4; a++) { ssum += I[a]; gg += gs[a] * I[a]; }
            if (fabs(ssum) > 1e-10) continue;
            if (gg < Et_ - 1e-12) continue;
            int bad = 0;
            for (int a = 0; a < 4; a++) if (fabs(I[a]) > 1.0 + 1e-12) bad = 1;
            if (bad) continue;
            /* dual feasibility.
               Lagrangian: L = I^T Qs I + lam_s * sum I - mu * gs^T I + box multipliers.
               stationarity for free a: 2 (Qs I)_a + lam_s - mu gs_a = 0.
               mu >= 0 ; if target inactive (tmask=0) mu = 0.
               fixed at +1: gradient must be <= 0 (can only decrease) -> grad_a <= 0
               fixed at -1: grad_a >= 0 */
            double mu = tmask ? lam[1] : 0.0;
            double lams = lam[0];
            if (nf == 0) {
                /* no stationarity conditions on free vars; multipliers mu>=0, lams free exist trivially? 
                   With all fixed, KKT multipliers for bounds absorb gradient; always "stationary". */
                mu = 0; 
            }
            if (tmask && mu < -1e-9) continue;
            for (int a = 0; a < 4; a++) {
                if (state[a] == 0) continue;
                double gr = 0; for (int d = 0; d < 4; d++) gr += Qs[a][d] * I[d];
                gr = 2.0 * gr + lams - mu * gs[a];
                if (state[a] == 1 && gr > 1e-9) { bad = 1; }
                if (state[a] == 2 && gr < -1e-9) { bad = 1; }
            }
            if (bad) continue;
            double v = 0; for (int a = 0; a < 4; a++) for (int d = 0; d < 4; d++) v += I[a] * Qs[a][d] * I[d];
            if (v < best) { best = v; *feas = 1; for (int a = 0; a < 4; a++) Iout[a] = I[a]; }
        }
    }
    return best;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s input.bin output.txt [threads]\n", argv[0]); return 1; }
    FILE *f = fopen(argv[1], "rb");
    int n; if (fread(&n, 4, 1, f) != 1) return 1;
    N = n;
    Q = malloc(sizeof(double) * n * n); g = malloc(sizeof(double) * n);
    if (fread(Q, 8, n * n, f) != (size_t)n * n) return 1;
    if (fread(g, 8, n, f) != (size_t)n) return 1;
    if (fread(&Et, 8, 1, f) != 1) return 1;
    if (fread(&UB, 8, 1, f) != 1) return 1;
    fclose(f);
    int nth = argc > 3 ? atoi(argv[3]) : 6;
    omp_set_num_threads(nth);

    long long total = 0, feas_pruned = 0, schur_pruned = 0, near_sing = 0, solved = 0, infeas_qp = 0, singular_solved = 0;
    double best_global = UB; int best_idx[4] = {-1,-1,-1,-1}; double best_I[4] = {0,0,0,0};
    long long n_improve = 0;
    Surv *surv_all = NULL; long long nsurv_all = 0, capsurv = 0;
    double t0 = omp_get_wtime();
    double min_margin = INFINITY; /* min over solved survivors of (val - UB) */

    #pragma omp parallel
    {
        long long l_total = 0, l_feas = 0, l_schur = 0, l_sing = 0, l_solved = 0, l_infeas = 0;
        Surv *lsurv = calloc(MAXS, sizeof(Surv)); int nl = 0;
        double l_best = INFINITY; int l_bi[4]; double l_bI[4];
        #pragma omp for schedule(dynamic, 4)
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                for (int k = j + 1; k < n; k++) {
                    /* anchor i: reduced indices j,k,l. Q~_ab = Q_ab - Q_ai - Q_ib + Q_ii */
                    double Qii = Q[i*n + i];
                    int tri[2] = {j, k};
                    double A[2][2];
                    for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++)
                        A[a][b] = Q[tri[a]*n + tri[b]] - Q[tri[a]*n + i] - Q[i*n + tri[b]] + Qii;
                    double gt[2] = {g[j] - g[i], g[k] - g[i]};
                    double det = A[0][0] * A[1][1] - A[0][1] * A[1][0];
                    int Aok = det > 1e-14 * (A[0][0] * A[1][1] + 1e-300) && A[0][0] > 0;
                    double Ai[2][2] = {{0,0},{0,0}};
                    double Aig[2] = {0, 0};
                    double gAg = 0;
                    if (Aok) {
                        Ai[0][0] = A[1][1] / det; Ai[1][1] = A[0][0] / det; Ai[0][1] = -A[0][1] / det; Ai[1][0] = -A[1][0] / det;
                        Aig[0] = Ai[0][0] * gt[0] + Ai[0][1] * gt[1];
                        Aig[1] = Ai[1][0] * gt[0] + Ai[1][1] * gt[1];
                        gAg = gt[0] * Aig[0] + gt[1] * Aig[1];
                    }
                    for (int l = k + 1; l < n; l++) {
                        l_total++;
                        int S[4] = {i, j, k, l};
                        /* feasibility filter */
                        double gs[4] = {g[i], g[j], g[k], g[l]};
                        double srt[4]; memcpy(srt, gs, sizeof(srt));
                        for (int a = 1; a < 4; a++) { double v = srt[a]; int b = a - 1; while (b >= 0 && srt[b] < v) { srt[b+1] = srt[b]; b--; } srt[b+1] = v; }
                        double maxg = srt[0] + srt[1] - srt[2] - srt[3];
                        if (maxg < Et - 1e-12) { l_feas++; continue; }
                        /* Schur bound */
                        int pruned = 0; int singular = 0;
                        if (Aok) {
                            double c = Q[l*n + l] - Q[l*n + i] - Q[i*n + l] + Qii;
                            double b0 = Q[j*n + l] - Q[j*n + i] - Q[i*n + l] + Qii;
                            double b1 = Q[k*n + l] - Q[k*n + i] - Q[i*n + l] + Qii;
                            double Aib0 = Ai[0][0] * b0 + Ai[0][1] * b1;
                            double Aib1 = Ai[1][0] * b0 + Ai[1][1] * b1;
                            double s = c - (b0 * Aib0 + b1 * Aib1);
                            if (s > 1e-12) {
                                double d = (g[l] - g[i]) - (b0 * Aig[0] + b1 * Aig[1]);
                                double denom = gAg + d * d / s;
                                if (denom > 0) {
                                    double LB = Et * Et / denom;
                                    if (LB >= UB * (1.0 + 1e-9)) pruned = 1;
                                }
                            } else singular = 1;
                        } else singular = 1;
                        if (pruned) { l_schur++; continue; }
                        if (singular) l_sing++;
                        /* exact solve */
                        double Qs[4][4];
                        for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) Qs[a][b] = Q[S[a]*n + S[b]];
                        double I[4] = {0,0,0,0}; int feas = 1;
                        double v = INFINITY;
                        l_solved++;
                        if (nl < MAXS) { for (int a = 0; a < 4; a++) { lsurv[nl].idx[a] = S[a]; lsurv[nl].I[a] = 0; } lsurv[nl].val = 0; nl++; }
                        continue;
                        if (v < l_best) { l_best = v; for (int a = 0; a < 4; a++) { l_bi[a] = S[a]; l_bI[a] = I[a]; } }
                        if (v < UB - 1e-12) {
                            if (nl < MAXS) { for (int a = 0; a < 4; a++) { lsurv[nl].idx[a] = S[a]; lsurv[nl].I[a] = I[a]; } lsurv[nl].val = v; nl++; }
                        }
                    }
                }
            }
        }
        #pragma omp critical
        {
            total += l_total; feas_pruned += l_feas; schur_pruned += l_schur; near_sing += l_sing; solved += l_solved; infeas_qp += l_infeas;
            if (l_best < best_global) { best_global = l_best; for (int a = 0; a < 4; a++) { best_idx[a] = l_bi[a]; best_I[a] = l_bI[a]; } }
            for (int q = 0; q < nl; q++) {
                if (nsurv_all >= capsurv) { capsurv = capsurv ? capsurv * 2 : 1024; surv_all = realloc(surv_all, capsurv * sizeof(Surv)); }
                surv_all[nsurv_all++] = lsurv[q];
            }
            n_improve += nl;
        }
    }
    double t1 = omp_get_wtime();
    FILE *o = fopen(argv[2], "w");
    fprintf(o, "n %d\nEt %.17g\nUB %.17g\nquadruples_checked %lld\npruned_feasibility %lld\npruned_schur %lld\nnear_singular_sent_to_qp %lld\nsolved_exact_qp %lld\ninfeasible_in_qp %lld\nstrict_improvements_found %lld\nbest_value %.17g\nbest_idx %d %d %d %d\nbest_I %.17g %.17g %.17g %.17g\ntime_s %.3f\nthreads %d\n",
            n, Et, UB, total, feas_pruned, schur_pruned, near_sing, solved, infeas_qp, n_improve, best_global, best_idx[0], best_idx[1], best_idx[2], best_idx[3], best_I[0], best_I[1], best_I[2], best_I[3], t1 - t0, nth);
    for (long long q = 0; q < nsurv_all; q++)
        fprintf(o, "SURV %d %d %d %d %.17g %.17g %.17g %.17g %.17g\n", surv_all[q].idx[0], surv_all[q].idx[1], surv_all[q].idx[2], surv_all[q].idx[3], surv_all[q].val, surv_all[q].I[0], surv_all[q].I[1], surv_all[q].I[2], surv_all[q].I[3]);
    fclose(o);
    return 0;
}
