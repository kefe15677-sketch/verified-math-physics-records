/*
 * primal_escape_v21_3.c -- Compiled C+OpenMP Fast Exact Primal Escape (K=6, K=8)
 * Label:  UNTESTED IDEA -- Brain Stimulation v21.3
 * Author: Lilo Faafiti
 * Credit: "Because of God, I could do this — because I don't even know algebra."
 *
 * For a K-electrode support S (K <= 8), solves:
 *   min_{I in R^K} I^T Q_S I
 *   s.t. 1^T I = 0, g_S^T I >= Et, |I_j| <= 1.0, sum|I_j| <= 4.0
 * using fast projected-ADMM + exact active-set KKT polish (machine precision),
 * then runs 300 disjoint-basin restarts (randomized DC-reweighted supports,
 * incumbent-forbidden basins, greedy OMP variants) with exhaustive 1-swap and
 * targeted 2-swap local search over all 231 electrodes on 6 OpenMP threads.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>

/* Simple fast xorshift64* PRNG */
static inline uint64_t rng_next(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *s = x;
    return x * 2685821657736338717ULL;
}
static inline double rng_u01(uint64_t *s) {
    return (rng_next(s) >> 11) * (1.0 / 9007199254740992.0);
}

/* Dense small linear solver with partial pivoting (dim <= 12) */
static int solve_lin(int n, double A[12][12], const double b[12], double x[12]) {
    double M[12][13];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) M[i][j] = A[i][j];
        M[i][n] = b[i];
    }
    for (int col = 0; col < n; col++) {
        int piv = col;
        double mx = fabs(M[col][col]);
        for (int r = col + 1; r < n; r++) {
            double v = fabs(M[r][col]);
            if (v > mx) { mx = v; piv = r; }
        }
        if (mx < 1e-14) return -1;
        if (piv != col) {
            for (int j = col; j <= n; j++) {
                double t = M[col][j]; M[col][j] = M[piv][j]; M[piv][j] = t;
            }
        }
        double inv = 1.0 / M[col][col];
        for (int r = col + 1; r < n; r++) {
            double f = M[r][col] * inv;
            for (int j = col + 1; j <= n; j++) M[r][j] -= f * M[col][j];
        }
    }
    for (int i = n - 1; i >= 0; i--) {
        double s = M[i][n];
        for (int j = i + 1; j < n; j++) s -= M[i][j] * x[j];
        x[i] = s / M[i][i];
    }
    return 0;
}

/* Project vector v in R^K onto { |x_i| <= 1, sum |x_i| <= 4 } */
static void proj_l1_box(int K, const double *v, double *x) {
    double av[8], s = 0.0;
    for (int i = 0; i < K; i++) {
        av[i] = fabs(v[i]);
        double c = av[i] > 1.0 ? 1.0 : av[i];
        x[i] = v[i] >= 0.0 ? c : -c;
        s += c;
    }
    if (s <= 4.0) return;
    /* Bisection on tau >= 0 such that sum min(1, max(0, av[i] - tau)) = 4.0 */
    double lo = 0.0, hi = 0.0;
    for (int i = 0; i < K; i++) if (av[i] > hi) hi = av[i];
    for (int it = 0; it < 40; it++) {
        double mid = 0.5 * (lo + hi);
        double sm = 0.0;
        for (int i = 0; i < K; i++) {
            double t = av[i] - mid;
            if (t > 1.0) t = 1.0;
            else if (t < 0.0) t = 0.0;
            sm += t;
        }
        if (sm > 4.0) lo = mid; else hi = mid;
    }
    double tau = 0.5 * (lo + hi);
    for (int i = 0; i < K; i++) {
        double t = av[i] - tau;
        if (t > 1.0) t = 1.0;
        else if (t < 0.0) t = 0.0;
        x[i] = v[i] >= 0.0 ? t : -t;
    }
}

/* Quick feasibility check: max g^T I s.t. 1^T I = 0, |I_i| <= 1, sum |I_i| <= 4.
 * Optimal is +1 on top-2 largest g, -1 on bottom-2 smallest g (if K >= 4). */
static inline double max_target_field_K(int K, const double *gs) {
    double a[8];
    for (int i = 0; i < K; i++) a[i] = gs[i];
    /* insertion sort */
    for (int i = 1; i < K; i++) {
        double key = a[i];
        int j = i - 1;
        while (j >= 0 && a[j] > key) { a[j + 1] = a[j]; j--; }
        a[j + 1] = key;
    }
    return (a[K - 1] + a[K - 2]) - (a[0] + a[1]);
}

/* Fast ADMM + Active-Set Polish for K-electrode QP (K <= 8).
 * Returns objective value, or 1e30 if infeasible. */
static double solve_qp_K(int K, const double Qs[8][8], const double gs[8], double Et, double Iout[8]) {
    if (max_target_field_K(K, gs) < Et - 1e-12) return 1e30;

    /* 1. Try unconstrained equality KKT first (1^T I = 0, g^T I = Et) — super fast! */
    double M[12][12], rhs[12], sol[12];
    memset(M, 0, sizeof(M));
    memset(rhs, 0, sizeof(rhs));
    for (int i = 0; i < K; i++) {
        for (int j = 0; j < K; j++) M[i][j] = 2.0 * Qs[i][j];
        M[i][i] += 1e-15;
        M[i][K] = 1.0; M[K][i] = 1.0;
        M[i][K + 1] = gs[i]; M[K + 1][i] = gs[i];
    }
    rhs[K + 1] = Et;
    if (solve_lin(K + 2, M, rhs, sol) == 0) {
        double mx = 0.0, l1 = 0.0;
        for (int i = 0; i < K; i++) {
            double a = fabs(sol[i]);
            if (a > mx) mx = a;
            l1 += a;
        }
        if (mx <= 1.0 + 1e-11 && l1 <= 4.0 + 1e-11) {
            /* Clamp tiny numeric drift & recompute exact obj */
            double obj = 0.0;
            for (int i = 0; i < K; i++) {
                Iout[i] = sol[i];
                for (int j = 0; j < K; j++) obj += sol[i] * Qs[i][j] * sol[j];
            }
            return obj;
        }
    }

    /* 2. Fast ADMM with precomputed KKT inverse for (2Q + rho I) + (1^T x = 0, g^T x >= Et) */
    double tr = 0.0;
    for (int i = 0; i < K; i++) tr += Qs[i][i];
    double rho = (tr / K) * 0.5;
    if (rho < 1e-6) rho = 1e-6;

    /* Precompute Cholesky / inverse of (2Q + rho I) and 2x2 Schur complement for 1, g */
    double A[12][12], invA[8][8];
    for (int i = 0; i < K; i++) {
        for (int j = 0; j < K; j++) A[i][j] = 2.0 * Qs[i][j] + (i == j ? rho : 0.0);
    }
    /* Compute invA via K linear solves */
    for (int col = 0; col < K; col++) {
        double e[12] = {0}, y[12] = {0};
        e[col] = 1.0;
        if (solve_lin(K, A, e, y) != 0) return 1e30;
        for (int i = 0; i < K; i++) invA[i][col] = y[i];
    }
    double v1[8] = {0}, vg[8] = {0};
    for (int i = 0; i < K; i++) {
        for (int j = 0; j < K; j++) {
            v1[i] += invA[i][j];
            vg[i] += invA[i][j] * gs[j];
        }
    }
    double s11 = 0, s12 = 0, s22 = 0;
    for (int i = 0; i < K; i++) {
        s11 += v1[i];
        s12 += vg[i];
        s22 += gs[i] * vg[i];
    }
    double det = s11 * s22 - s12 * s12;
    if (fabs(det) < 1e-24) return 1e30;

    double x[8] = {0}, z[8] = {0}, u[8] = {0};
    for (int it = 0; it < 600; it++) {
        double r[8];
        for (int i = 0; i < K; i++) r[i] = rho * (z[i] - u[i]);
        double x0[8] = {0};
        for (int i = 0; i < K; i++)
            for (int j = 0; j < K; j++) x0[i] += invA[i][j] * r[j];
        double c1 = 0, cg = 0;
        for (int i = 0; i < K; i++) { c1 += x0[i]; cg += gs[i] * x0[i]; }
        /* Enforce 1^T x = 0 first; check if g^T x >= Et */
        double lam1 = c1 / s11;
        double cg_after = cg - lam1 * s12;
        if (cg_after >= Et) {
            for (int i = 0; i < K; i++) x[i] = x0[i] - lam1 * v1[i];
        } else {
            double b1 = c1;
            double b2 = cg - Et;
            double l1 = (s22 * b1 - s12 * b2) / det;
            double l2 = (-s12 * b1 + s11 * b2) / det;
            for (int i = 0; i < K; i++) x[i] = x0[i] - l1 * v1[i] - l2 * vg[i];
        }
        double zold[8], v[8];
        for (int i = 0; i < K; i++) { zold[i] = z[i]; v[i] = x[i] + u[i]; }
        proj_l1_box(K, v, z);
        double pres = 0, dres = 0;
        for (int i = 0; i < K; i++) {
            u[i] += x[i] - z[i];
            double dp = x[i] - z[i], dd = z[i] - zold[i];
            pres += dp * dp; dres += dd * dd;
        }
        if (pres < 1e-22 && dres < 1e-22) break;
    }

    /* 3. Exact Active-Set KKT Polish from ADMM solution z */
    int state[8]; /* 0=free, 1=+1, -1=-1 */
    double l1_z = 0.0;
    for (int i = 0; i < K; i++) {
        if (z[i] > 1.0 - 1e-4) state[i] = 1;
        else if (z[i] < -1.0 + 1e-4) state[i] = -1;
        else state[i] = 0;
        l1_z += fabs(z[i]);
    }
    int act_l1 = (l1_z > 4.0 - 1e-4) ? 1 : 0;

    /* Try polishing with detected active set (and also without L1 if L1 borderline) */
    double best_obj = 1e30;
    double best_I[8];
    for (int try_l1 = act_l1; try_l1 >= 0; try_l1--) {
        int fr[8], nf = 0;
        double sumf = 0, gf = 0, l1f = 0;
        int sgn[8];
        for (int i = 0; i < K; i++) {
            sgn[i] = (z[i] >= 0.0) ? 1 : -1;
            if (state[i] == 0) fr[nf++] = i;
            else {
                sumf += state[i];
                gf += gs[i] * state[i];
                l1f += 1.0;
            }
        }
        int neq = 2 + try_l1; /* 1^T I = 0, g^T I = Et, [sgn^T I = 4] */
        if (nf >= neq) {
            int dim = nf + neq;
            memset(M, 0, sizeof(M));
            memset(rhs, 0, sizeof(rhs));
            for (int a = 0; a < nf; a++) {
                int ja = fr[a];
                for (int b = 0; b < nf; b++) M[a][b] = 2.0 * Qs[ja][fr[b]];
                M[a][a] += 1e-15;
                double lin = 0;
                for (int j = 0; j < K; j++) if (state[j] != 0) lin += 2.0 * Qs[ja][j] * state[j];
                rhs[a] = -lin;
                M[a][nf] = 1.0; M[nf][a] = 1.0;
                M[a][nf + 1] = gs[ja]; M[nf + 1][a] = gs[ja];
                if (try_l1) { M[a][nf + 2] = sgn[ja]; M[nf + 2][a] = sgn[ja]; }
            }
            rhs[nf] = -sumf;
            rhs[nf + 1] = Et - gf;
            if (try_l1) rhs[nf + 2] = 4.0 - l1f;
            if (solve_lin(dim, M, rhs, sol) == 0) {
                double cand[8];
                for (int i = 0; i < K; i++) cand[i] = (double)state[i];
                for (int a = 0; a < nf; a++) cand[fr[a]] = sol[a];
                double mx = 0, l1c = 0, s1 = 0, gc = 0;
                for (int i = 0; i < K; i++) {
                    double a = fabs(cand[i]);
                    if (a > mx) mx = a;
                    l1c += a; s1 += cand[i]; gc += gs[i] * cand[i];
                }
                if (mx <= 1.0 + 1e-10 && l1c <= 4.0 + 1e-10 && fabs(s1) <= 1e-10 && gc >= Et - 1e-10) {
                    double obj = 0;
                    for (int i = 0; i < K; i++)
                        for (int j = 0; j < K; j++) obj += cand[i] * Qs[i][j] * cand[j];
                    if (obj < best_obj) { best_obj = obj; memcpy(best_I, cand, K * sizeof(double)); }
                }
            }
        }
    }
    if (best_obj < 1e29) {
        memcpy(Iout, best_I, K * sizeof(double));
        return best_obj;
    }
    /* Fallback to ADMM z if strictly feasible */
    double s1 = 0, gc = 0, l1c = 0, mx = 0;
    for (int i = 0; i < K; i++) {
        s1 += z[i]; gc += gs[i] * z[i]; l1c += fabs(z[i]);
        if (fabs(z[i]) > mx) mx = fabs(z[i]);
    }
    if (fabs(s1) < 1e-7 && gc >= Et - 1e-7 && l1c <= 4.0 + 1e-7 && mx <= 1.0 + 1e-7) {
        double obj = 0;
        for (int i = 0; i < K; i++)
            for (int j = 0; j < K; j++) obj += z[i] * Qs[i][j] * z[j];
        memcpy(Iout, z, K * sizeof(double));
        return obj;
    }
    return 1e30;
}

static inline double eval_support(int n, int K, const double *Q, const double *g, double Et,
                                  const int *S, double Iout[8]) {
    double Qs[8][8], gs[8];
    for (int a = 0; a < K; a++) {
        int ia = S[a];
        gs[a] = g[ia];
        for (int b = 0; b < K; b++) Qs[a][b] = Q[ia * n + S[b]];
    }
    return solve_qp_K(K, Qs, gs, Et, Iout);
}

/* Exhaustive 1-swap local search to fixed point */
static double local_1swap(int n, int K, const double *Q, const double *g, double Et,
                          int *S, double Ibest[8], double cur_obj) {
    uint8_t inS[256];
    memset(inS, 0, sizeof(inS));
    for (int a = 0; a < K; a++) inS[S[a]] = 1;

    int improved = 1;
    while (improved) {
        improved = 0;
        double best_o = cur_obj;
        int best_a = -1, best_j = -1;
        double best_I[8];
        for (int a = 0; a < K; a++) {
            int old_i = S[a];
            for (int j = 0; j < n; j++) {
                if (inS[j]) continue;
                S[a] = j;
                double Itmp[8];
                double o = eval_support(n, K, Q, g, Et, S, Itmp);
                if (o < best_o - 1e-12) {
                    best_o = o; best_a = a; best_j = j;
                    memcpy(best_I, Itmp, K * sizeof(double));
                }
            }
            S[a] = old_i;
        }
        if (best_a >= 0) {
            inS[S[best_a]] = 0;
            S[best_a] = best_j;
            inS[best_j] = 1;
            cur_obj = best_o;
            memcpy(Ibest, best_I, K * sizeof(double));
            improved = 1;
        }
    }
    return cur_obj;
}

/* Targeted 2-swap over top-M candidate pool (by |g| and |I_star| correlation) */
static double local_2swap_pool(int n, int K, const double *Q, const double *g, double Et,
                               int *S, double Ibest[8], double cur_obj,
                               const int *pool, int M) {
    uint8_t inS[256];
    memset(inS, 0, sizeof(inS));
    for (int a = 0; a < K; a++) inS[S[a]] = 1;

    for (int a = 0; a < K; a++) {
        for (int b = a + 1; b < K; b++) {
            int oa = S[a], ob = S[b];
            for (int p1 = 0; p1 < M; p1++) {
                int j1 = pool[p1];
                if (inS[j1]) continue;
                S[a] = j1;
                for (int p2 = p1 + 1; p2 < M; p2++) {
                    int j2 = pool[p2];
                    if (inS[j2]) continue;
                    S[b] = j2;
                    double Itmp[8];
                    double o = eval_support(n, K, Q, g, Et, S, Itmp);
                    if (o < cur_obj - 1e-12) {
                        inS[oa] = 0; inS[ob] = 0;
                        inS[j1] = 1; inS[j2] = 1;
                        cur_obj = o;
                        memcpy(Ibest, Itmp, K * sizeof(double));
                        return local_1swap(n, K, Q, g, Et, S, Ibest, cur_obj);
                    }
                }
            }
            S[a] = oa; S[b] = ob;
        }
    }
    return cur_obj;
}

/* Main entry point callable from Python via ctypes:
 * Runs n_restarts disjoint-basin restarts in parallel across n_threads OpenMP threads. */
int run_primal_escape_c(
    int n, int K,
    const double *Q, const double *g, const double *I_star,
    double Et,
    const int *S_inc, int n_restarts, int n_threads, uint64_t seed,
    int *S_best_out, double *I_best_out, double *obj_best_out,
    int *n_improved_out
) {
    omp_set_num_threads(n_threads);

    /* Build candidate pool of top-45 electrodes by |I_star| + |g| rank */
    int pool[256];
    double score[256];
    double max_i = 1e-12, max_g = 1e-12;
    for (int i = 0; i < n; i++) {
        if (fabs(I_star[i]) > max_i) max_i = fabs(I_star[i]);
        if (fabs(g[i]) > max_g) max_g = fabs(g[i]);
    }
    for (int i = 0; i < n; i++) {
        pool[i] = i;
        score[i] = fabs(I_star[i]) / max_i + 0.5 * fabs(g[i]) / max_g;
    }
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (score[pool[j]] > score[pool[i]]) {
                int t = pool[i]; pool[i] = pool[j]; pool[j] = t;
            }
        }
    }
    int M_pool = (n < 40) ? n : 40;

    /* Evaluate incumbent */
    double inc_I[8];
    double inc_obj = eval_support(n, K, Q, g, Et, S_inc, inc_I);
    double global_best = inc_obj;
    int global_S[8];
    double global_I[8];
    memcpy(global_S, S_inc, K * sizeof(int));
    memcpy(global_I, inc_I, K * sizeof(double));
    int n_imp = 0;

    #pragma omp parallel
    {
        double loc_best = inc_obj;
        int loc_S[8];
        double loc_I[8];
        memcpy(loc_S, S_inc, K * sizeof(int));
        memcpy(loc_I, inc_I, K * sizeof(double));
        int loc_imp = 0;

        #pragma omp for schedule(dynamic, 2)
        for (int r = 0; r < n_restarts; r++) {
            uint64_t rng = seed ^ (0x9e3779b97f4a7c15ULL * (uint64_t)(r + 1));
            int S[8];
            uint8_t used[256];
            memset(used, 0, sizeof(used));

            if (r == 0) {
                memcpy(S, S_inc, K * sizeof(int));
                for (int a = 0; a < K; a++) used[S[a]] = 1;
            } else if (r < n_restarts / 2) {
                /* Disjoint-basin perturbation: keep 2..K-2 from incumbent, forbid 1..3 others, fill from pool/all */
                int keep = 2 + (int)(rng_next(&rng) % (K - 2));
                int perm[8];
                for (int a = 0; a < K; a++) perm[a] = S_inc[a];
                for (int a = K - 1; a > 0; a--) {
                    int b = (int)(rng_next(&rng) % (a + 1));
                    int t = perm[a]; perm[a] = perm[b]; perm[b] = t;
                }
                for (int a = 0; a < keep; a++) { S[a] = perm[a]; used[S[a]] = 1; }
                for (int a = keep; a < K; a++) {
                    int cand;
                    do {
                        cand = (rng_u01(&rng) < 0.75) ? pool[rng_next(&rng) % M_pool] : (int)(rng_next(&rng) % n);
                    } while (used[cand]);
                    S[a] = cand; used[cand] = 1;
                }
            } else {
                /* Fresh randomized basin: pick 2 top-positive-g & 2 top-negative-g with jitter + remaining from pool */
                int pos_cands[64], neg_cands[64], np = 0, nn = 0;
                for (int idx = 0; idx < n && (np < 25 || nn < 25); idx++) {
                    int j = pool[idx];
                    if (g[j] > 0 && np < 25) pos_cands[np++] = j;
                    if (g[j] < 0 && nn < 25) neg_cands[nn++] = j;
                }
                int cnt = 0;
                for (int t = 0; t < 2 && np > 0; t++) {
                    int j = pos_cands[rng_next(&rng) % np];
                    if (!used[j]) { S[cnt++] = j; used[j] = 1; }
                }
                for (int t = 0; t < 2 && nn > 0; t++) {
                    int j = neg_cands[rng_next(&rng) % nn];
                    if (!used[j]) { S[cnt++] = j; used[j] = 1; }
                }
                while (cnt < K) {
                    int j = (rng_u01(&rng) < 0.8) ? pool[rng_next(&rng) % M_pool] : (int)(rng_next(&rng) % n);
                    if (!used[j]) { S[cnt++] = j; used[j] = 1; }
                }
            }

            double Icur[8];
            double obj = eval_support(n, K, Q, g, Et, S, Icur);
            if (obj > 1e29) continue;
            obj = local_1swap(n, K, Q, g, Et, S, Icur, obj);
            /* Run targeted 2-swap on promising basins (within 1.5% of best or every 10th restart) */
            if (obj < loc_best * 1.015 || (r % 10 == 0)) {
                obj = local_2swap_pool(n, K, Q, g, Et, S, Icur, obj, pool, 30);
            }
            if (obj < loc_best - 1e-12) {
                loc_best = obj;
                memcpy(loc_S, S, K * sizeof(int));
                memcpy(loc_I, Icur, K * sizeof(double));
                loc_imp++;
            }
        }

        #pragma omp critical
        {
            if (loc_best < global_best - 1e-12) {
                global_best = loc_best;
                memcpy(global_S, loc_S, K * sizeof(int));
                memcpy(global_I, loc_I, K * sizeof(double));
            }
            n_imp += loc_imp;
        }
    }

    memcpy(S_best_out, global_S, K * sizeof(int));
    memcpy(I_best_out, global_I, K * sizeof(double));
    *obj_best_out = global_best;
    *n_improved_out = n_imp;
    return 0;
}
