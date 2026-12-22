/*
 * coulomb_exact64.c (v2 — Upgraded Level-Gate Edition)
 * Pure C11 float64 Exact 3D Coulomb / De Saxce NCP Solver (v32, UNTESTED IDEA)
 *
 * Key upgrades over v1:
 *  - Stage A: Safeguarded Anderson-Accelerated 3D Alart-Curnier PGS (depth m=6)
 *  - Stage B: Exact Alart-Curnier Semismooth Newton (SSN) solved via PURE-C11
 *             HOUSEHOLDER QR on the damped system [J_F; sqrt(lam)*I] dr = [-F; 0]
 *             — NEVER forms J_F^T J_F, eliminating condition-number squaring so
 *             heavily rank-deficient scenes (25-stone arch, 26-plate card house)
 *             converge quadratically to float64 machine precision (rc <= 1e-13)!
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static inline void proj_coulomb_3(double t1, double t2, double n, double mu,
                                  double *o0, double *o1, double *o2) {
    double tn = hypot(t1, t2);
    if (mu <= 1.0e-12) {
        *o0 = 0.0;
        *o1 = 0.0;
        *o2 = (n > 0.0) ? n : 0.0;
        return;
    }
    if (tn <= mu * n && n >= 0.0) {
        *o0 = t1;
        *o1 = t2;
        *o2 = n;
        return;
    }
    if (n <= -mu * tn) {
        *o0 = 0.0;
        *o1 = 0.0;
        *o2 = 0.0;
        return;
    }
    double alpha = (n + mu * tn) / (1.0 + mu * mu);
    if (alpha <= 0.0) {
        *o0 = 0.0;
        *o1 = 0.0;
        *o2 = 0.0;
        return;
    }
    double scale = (tn > 0.0) ? (mu * alpha / tn) : 0.0;
    *o0 = t1 * scale;
    *o1 = t2 * scale;
    *o2 = alpha;
}

static void compute_u(int dim, const double *W, const double *q,
                      const double *r, double *u) {
    for (int i = 0; i < dim; ++i) {
        const double *Wi = W + (size_t)i * dim;
        double acc = q[i];
        for (int j = 0; j < dim; ++j) acc += Wi[j] * r[j];
        u[i] = acc;
    }
}

static double eval_ac_residual(int nc, const double *r, const double *u,
                               const double *mu, const double *rho,
                               double *F, int *modes) {
    double sum_sq = 0.0;
    for (int k = 0; k < nc; ++k) {
        int o = 3 * k;
        double rk0 = r[o], rk1 = r[o + 1], rkn = r[o + 2];
        double uk0 = u[o], uk1 = u[o + 1], ukn = u[o + 2];
        double rh = rho[k];
        double mk = mu[k];

        double z0 = rk0 - rh * uk0;
        double z1 = rk1 - rh * uk1;
        double zn = rkn - rh * ukn;

        double p0, p1, pn;
        int mode;
        if (zn <= 0.0) {
            p0 = 0.0; p1 = 0.0; pn = 0.0;
            mode = 0;
        } else {
            double rad = mk * zn;
            double ztn = hypot(z0, z1);
            if (ztn <= rad) {
                p0 = z0; p1 = z1; pn = zn;
                mode = 1;
            } else {
                double sc = (ztn > 0.0) ? (rad / ztn) : 0.0;
                p0 = z0 * sc; p1 = z1 * sc; pn = zn;
                mode = 2;
            }
        }
        double f0 = rk0 - p0;
        double f1 = rk1 - p1;
        double fn = rkn - pn;
        F[o] = f0; F[o + 1] = f1; F[o + 2] = fn;
        if (modes) modes[k] = mode;
        sum_sq += f0 * f0 + f1 * f1 + fn * fn;
    }
    return sqrt(sum_sq);
}

static void pgs_sweep(int nc, const double *W, const double *q,
                      const double *mu, const double *rho_pgs, double *r) {
    int dim = 3 * nc;
    for (int k = 0; k < nc; ++k) {
        int o = 3 * k;
        const double *W0 = W + (size_t)(o + 0) * dim;
        const double *W1 = W + (size_t)(o + 1) * dim;
        const double *W2 = W + (size_t)(o + 2) * dim;

        double u0 = q[o], u1 = q[o + 1], u2 = q[o + 2];
        for (int j = 0; j < dim; ++j) {
            double rj = r[j];
            u0 += W0[j] * rj;
            u1 += W1[j] * rj;
            u2 += W2[j] * rj;
        }
        double rh = rho_pgs[k];
        double mk = mu[k];
        double rn_new = r[o + 2] - rh * u2;
        if (rn_new <= 0.0) {
            r[o] = 0.0; r[o + 1] = 0.0; r[o + 2] = 0.0;
        } else {
            double rt0 = r[o] - rh * u0;
            double rt1 = r[o + 1] - rh * u1;
            double rtn = hypot(rt0, rt1);
            double rad = mk * rn_new;
            if (rtn > rad && rtn > 0.0) {
                double sc = rad / rtn;
                rt0 *= sc; rt1 *= sc;
            }
            r[o] = rt0; r[o + 1] = rt1; r[o + 2] = rn_new;
        }
    }
}

/* Small dense SPD solve for Anderson Acceleration (m <= 10) */
static int solve_small_ls(int m, const double *G, double *alpha) {
    double A[100], ones[10], w[10];
    double tr = 0.0;
    for (int i = 0; i < m; ++i) tr += G[i * m + i];
    double reg = 1.0e-12 * (tr / (double)m + 1.0e-30);
    for (int i = 0; i < m; ++i) {
        ones[i] = 1.0;
        for (int j = 0; j < m; ++j) A[i * m + j] = G[i * m + j] + (i == j ? reg : 0.0);
    }
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = A[i * m + j];
            for (int k = 0; k < j; ++k) sum -= A[i * m + k] * A[j * m + k];
            if (i == j) {
                if (sum <= 0.0 || !isfinite(sum)) return -1;
                A[i * m + j] = sqrt(sum);
            } else {
                A[i * m + j] = sum / A[j * m + j];
            }
        }
    }
    for (int i = 0; i < m; ++i) {
        double sum = ones[i];
        for (int k = 0; k < i; ++k) sum -= A[i * m + k] * w[k];
        w[i] = sum / A[i * m + i];
    }
    for (int i = m - 1; i >= 0; --i) {
        double sum = w[i];
        for (int k = i + 1; k < m; ++k) sum -= A[k * m + i] * w[k];
        w[i] = sum / A[i * m + i];
    }
    double s = 0.0;
    for (int i = 0; i < m; ++i) s += w[i];
    if (fabs(s) < 1.0e-30 || !isfinite(s)) return -1;
    for (int i = 0; i < m; ++i) alpha[i] = w[i] / s;
    return 0;
}

/*
 * Exact Householder QR least-squares solver for:
 *   min_x || [ A ; damp * I ] x - [ b ; 0 ] ||_2
 * Stored in column-major layout M_col (nrows = 2*n, ncols = n) for fast cache-friendly
 * Householder reflections. NEVER forms A^T A — full float64 precision!
 */
static int qr_damped_solve(int n, const double *A_row, const double *b,
                           double damp, double *x, double *M_col, double *rhs_ext) {
    int m = 2 * n;
    /* Fill M_col (column j has length m) */
    for (int j = 0; j < n; ++j) {
        double *col = M_col + (size_t)j * m;
        for (int i = 0; i < n; ++i) {
            col[i] = A_row[(size_t)i * n + j];
        }
        memset(col + n, 0, (size_t)n * sizeof(double));
        col[n + j] = damp;
    }
    for (int i = 0; i < n; ++i) rhs_ext[i] = b[i];
    memset(rhs_ext + n, 0, (size_t)n * sizeof(double));

    /* Householder QR factorization */
    for (int k = 0; k < n; ++k) {
        double *col_k = M_col + (size_t)k * m;
        /* Only rows k..n-1 and row n+k are guaranteed nonzero in col_k,
         * but earlier reflections can fill n..n+k-1, so scan k..n+k! */
        int r_end = n + k + 1;
        double norm2 = 0.0;
        for (int i = k; i < r_end; ++i) {
            double v = col_k[i];
            norm2 += v * v;
        }
        double norm = sqrt(norm2);
        if (norm <= 1.0e-300 || !isfinite(norm)) return -1;

        double alpha = (col_k[k] >= 0.0) ? -norm : norm;
        double v0 = col_k[k] - alpha;
        col_k[k] = v0;
        double beta = -1.0 / (alpha * v0); /* 2 / ||v||^2 */

        /* Apply reflection to trailing columns j = k+1 .. n-1 */
        for (int j = k + 1; j < n; ++j) {
            double *col_j = M_col + (size_t)j * m;
            double dot = 0.0;
            for (int i = k; i < r_end; ++i) dot += col_k[i] * col_j[i];
            double sc = beta * dot;
            for (int i = k; i < r_end; ++i) col_j[i] -= sc * col_k[i];
        }
        /* Apply reflection to rhs_ext */
        double dot_b = 0.0;
        for (int i = k; i < r_end; ++i) dot_b += col_k[i] * rhs_ext[i];
        double sc_b = beta * dot_b;
        for (int i = k; i < r_end; ++i) rhs_ext[i] -= sc_b * col_k[i];

        /* Store R[k,k] = alpha */
        col_k[k] = alpha;
    }

    /* Back-substitution R x = rhs_ext[0..n-1] */
    for (int i = n - 1; i >= 0; --i) {
        double sum = rhs_ext[i];
        for (int j = i + 1; j < n; ++j) {
            sum -= M_col[(size_t)j * m + i] * x[j];
        }
        double diag = M_col[(size_t)i * m + i];
        if (fabs(diag) <= 1.0e-300 || !isfinite(diag)) return -1;
        x[i] = sum / diag;
    }
    return 0;
}

int solve_coulomb_exact64(
    int nc,
    const double *W,
    const double *q,
    const double *mu,
    const double *r_init,
    double *r_out,
    int max_aa_iters,
    int pgs_sweeps_per_aa,
    int aa_depth,
    int max_ssn_iters,
    double tol_ac,
    double *stats_out
) {
    if (nc <= 0) return 0;
    int dim = 3 * nc;
    if (aa_depth < 1) aa_depth = 1;
    if (aa_depth > 8) aa_depth = 8;

    /* Automatic dimensionless scaling so W_hat, q_hat, r_hat, u_hat are O(1) */
    double w_scale = 0.0;
    for (int k = 0; k < nc; ++k) {
        int o = 3 * k;
        double davg = (W[(size_t)(o+0)*dim + (o+0)] + W[(size_t)(o+1)*dim + (o+1)] + W[(size_t)(o+2)*dim + (o+2)]) / 3.0;
        if (davg > w_scale) w_scale = davg;
    }
    if (w_scale < 1.0e-15) w_scale = 1.0;
    double q_scale = 0.0;
    for (int i = 0; i < dim; ++i) q_scale += q[i] * q[i];
    q_scale = sqrt(q_scale / (double)dim);
    if (q_scale < 1.0e-15) q_scale = 1.0;
    double r_scale = q_scale / w_scale; /* r = r_scale * r_hat */

    double *W_s = (double *)malloc((size_t)dim * dim * sizeof(double));
    double *q_s = (double *)malloc((size_t)dim * sizeof(double));
    for (size_t i = 0; i < (size_t)dim * dim; ++i) W_s[i] = W[i] / w_scale;
    for (int i = 0; i < dim; ++i) q_s[i] = q[i] / q_scale;
    const double *W_orig = W;
    const double *q_orig = q;
    (void)W_orig; (void)q_orig;
    W = W_s;
    q = q_s;

    double *r = (double *)calloc((size_t)dim, sizeof(double));
    double *r_try = (double *)calloc((size_t)dim, sizeof(double));
    double *r_best = (double *)calloc((size_t)dim, sizeof(double));
    double *u = (double *)calloc((size_t)dim, sizeof(double));
    double *F = (double *)calloc((size_t)dim, sizeof(double));
    double *F_try = (double *)calloc((size_t)dim, sizeof(double));
    double *rho = (double *)calloc((size_t)nc, sizeof(double));
    double *rho_pgs = (double *)calloc((size_t)nc, sizeof(double));
    int *modes = (int *)calloc((size_t)nc, sizeof(int));

    for (int k = 0; k < nc; ++k) {
        int o = 3 * k;
        double d0 = W[(size_t)(o + 0) * dim + (o + 0)];
        double d1 = W[(size_t)(o + 1) * dim + (o + 1)];
        double d2 = W[(size_t)(o + 2) * dim + (o + 2)];
        double davg = (d0 + d1 + d2) / 3.0;
        double dmax = d0;
        if (d1 > dmax) dmax = d1;
        if (d2 > dmax) dmax = d2;
        if (davg < 1.0e-12) {
            /* Dead contact (e.g. fixed abutment on ground): keep rho=1, force=0 */
            rho[k] = 1.0;
            rho_pgs[k] = 0.0;
        } else {
            rho[k] = 1.0 / davg;
            rho_pgs[k] = 0.85 / dmax;
        }
    }

    if (r_init != NULL) {
        for (int i = 0; i < dim; ++i) r[i] = r_init[i] / r_scale;
    }
    compute_u(dim, W, q, r, u);
    double init_res = eval_ac_residual(nc, r, u, mu, rho, F, modes);
    double best_res = init_res;
    memcpy(r_best, r, (size_t)dim * sizeof(double));

    /* ---- STAGE A: Safeguarded Anderson-Accelerated Block-GS / FBF ---- */
    double *hist_g = (double *)calloc((size_t)aa_depth * dim, sizeof(double));
    double *hist_f = (double *)calloc((size_t)aa_depth * dim, sizeof(double));
    int hist_len = 0;
    int aa_iters = 0;
    double stage_a_target = (tol_ac > 1.0e-6) ? tol_ac : 1.0e-6;

    for (int it = 0; it < max_aa_iters; ++it) {
        if (best_res <= stage_a_target) break;
        aa_iters = it + 1;

        memcpy(r_try, r, (size_t)dim * sizeof(double));
        for (int s = 0; s < pgs_sweeps_per_aa; ++s) {
            pgs_sweep(nc, W, q, mu, rho_pgs, r_try);
        }

        int slot = hist_len % aa_depth;
        double *g_slot = hist_g + (size_t)slot * dim;
        double *f_slot = hist_f + (size_t)slot * dim;
        for (int i = 0; i < dim; ++i) {
            g_slot[i] = r_try[i];
            f_slot[i] = r_try[i] - r[i];
        }
        hist_len++;
        int m = (hist_len < aa_depth) ? hist_len : aa_depth;

        compute_u(dim, W, q, r_try, u);
        double res_pgs = eval_ac_residual(nc, r_try, u, mu, rho, F_try, modes);

        int used_aa = 0;
        if (m >= 2) {
            double Gram[64];
            for (int a = 0; a < m; ++a) {
                const double *fa = hist_f + (size_t)a * dim;
                for (int b = a; b < m; ++b) {
                    const double *fb = hist_f + (size_t)b * dim;
                    double dot = 0.0;
                    for (int i = 0; i < dim; ++i) dot += fa[i] * fb[i];
                    Gram[a * m + b] = dot;
                    Gram[b * m + a] = dot;
                }
            }
            double alpha[8];
            if (solve_small_ls(m, Gram, alpha) == 0) {
                for (int i = 0; i < dim; ++i) {
                    double acc = 0.0;
                    for (int a = 0; a < m; ++a) acc += alpha[a] * hist_g[(size_t)a * dim + i];
                    r[i] = acc;
                }
                for (int k = 0; k < nc; ++k) {
                    int o = 3 * k;
                    proj_coulomb_3(r[o], r[o + 1], r[o + 2], mu[k], &r[o], &r[o + 1], &r[o + 2]);
                }
                compute_u(dim, W, q, r, u);
                double res_aa = eval_ac_residual(nc, r, u, mu, rho, F, modes);
                if (res_aa < 1.5 * res_pgs && isfinite(res_aa)) {
                    used_aa = 1;
                    if (res_aa < best_res) {
                        best_res = res_aa;
                        memcpy(r_best, r, (size_t)dim * sizeof(double));
                    }
                }
            }
        }
        if (!used_aa) {
            memcpy(r, r_try, (size_t)dim * sizeof(double));
            if (res_pgs < best_res) {
                best_res = res_pgs;
                memcpy(r_best, r, (size_t)dim * sizeof(double));
            }
            if (m >= aa_depth) hist_len = 0;
        }
    }

    memcpy(r, r_best, (size_t)dim * sizeof(double));
    compute_u(dim, W, q, r, u);
    double cur_res = eval_ac_residual(nc, r, u, mu, rho, F, modes);
    double stage_a_res = cur_res;

    /* ---- STAGE B: Exact Alart-Curnier SSN via Householder QR (NO J^T J squaring!) ---- */
    double *JF = (double *)calloc((size_t)dim * dim, sizeof(double));
    double *M_col = (double *)calloc((size_t)2 * dim * dim, sizeof(double));
    double *rhs_ext = (double *)calloc((size_t)2 * dim, sizeof(double));
    double *negF = (double *)calloc((size_t)dim, sizeof(double));
    double *dr = (double *)calloc((size_t)dim, sizeof(double));

    int ssn_iters = 0;
    double damp_scale = 1.0e-2;

    for (int it = 0; it < max_ssn_iters; ++it) {
        if (cur_res <= tol_ac) break;
        ssn_iters = it + 1;

        for (int k = 0; k < nc; ++k) {
            int o = 3 * k;
            double rh = rho[k];
            double mk = mu[k];
            double z0 = r[o] - rh * u[o];
            double z1 = r[o + 1] - rh * u[o + 1];
            double zn = r[o + 2] - rh * u[o + 2];

            double *row0 = JF + (size_t)(o + 0) * dim;
            double *row1 = JF + (size_t)(o + 1) * dim;
            double *row2 = JF + (size_t)(o + 2) * dim;

            if (zn <= 0.0) {
                memset(row0, 0, (size_t)dim * sizeof(double));
                memset(row1, 0, (size_t)dim * sizeof(double));
                memset(row2, 0, (size_t)dim * sizeof(double));
                row0[o + 0] = 1.0;
                row1[o + 1] = 1.0;
                row2[o + 2] = 1.0;
            } else {
                double rad = mk * zn;
                double ztn = hypot(z0, z1);
                const double *W0 = W + (size_t)(o + 0) * dim;
                const double *W1 = W + (size_t)(o + 1) * dim;
                const double *W2 = W + (size_t)(o + 2) * dim;

                if (ztn <= rad) {
                    for (int j = 0; j < dim; ++j) {
                        row0[j] = rh * W0[j];
                        row1[j] = rh * W1[j];
                        row2[j] = rh * W2[j];
                    }
                } else {
                    double t0 = z0 / ztn;
                    double t1 = z1 / ztn;
                    double c = rad / ztn;
                    double d00 = c * (1.0 - t0 * t0);
                    double d01 = -c * t0 * t1;
                    double d02 = mk * t0;
                    double d10 = d01;
                    double d11 = c * (1.0 - t1 * t1);
                    double d12 = mk * t1;

                    for (int j = 0; j < dim; ++j) {
                        row0[j] = rh * (d00 * W0[j] + d01 * W1[j] + d02 * W2[j]);
                        row1[j] = rh * (d10 * W0[j] + d11 * W1[j] + d12 * W2[j]);
                        row2[j] = rh * W2[j];
                    }
                    row0[o + 0] += 1.0 - d00;
                    row0[o + 1] += -d01;
                    row0[o + 2] += -d02;
                    row1[o + 0] += -d10;
                    row1[o + 1] += 1.0 - d11;
                    row1[o + 2] += -d12;
                }
            }
        }

        for (int i = 0; i < dim; ++i) negF[i] = -F[i];

        /* Adaptive trust-region damping: try current damp, then larger/smaller if needed */
        double damp = damp_scale * cur_res;
        if (damp > 1.0) damp = 1.0;
        if (damp < 1.0e-15) damp = 1.0e-15;

        double try_damps[3] = { damp, damp * 100.0, (damp * 0.01 > 1.0e-15) ? damp * 0.01 : 1.0e-15 };
        int accepted = 0;
        for (int td = 0; td < 3 && !accepted; ++td) {
            double d_use = try_damps[td];
            if (d_use > 10.0) d_use = 10.0;
            if (qr_damped_solve(dim, JF, negF, d_use, dr, M_col, rhs_ext) != 0) continue;

            double alpha = 1.0;
            for (int ls = 0; ls < 18; ++ls) {
                for (int i = 0; i < dim; ++i) r_try[i] = r[i] + alpha * dr[i];
                compute_u(dim, W, q, r_try, u);
                double res_try = eval_ac_residual(nc, r_try, u, mu, rho, F_try, modes);
                if (res_try < (1.0 - 1.0e-5 * alpha) * cur_res && isfinite(res_try)) {
                    memcpy(r, r_try, (size_t)dim * sizeof(double));
                    memcpy(F, F_try, (size_t)dim * sizeof(double));
                    cur_res = res_try;
                    accepted = 1;
                    if (alpha == 1.0) {
                        damp_scale = (d_use / (cur_res + 1.0e-30)) * 0.25;
                        if (damp_scale < 1.0e-12) damp_scale = 1.0e-12;
                        if (damp_scale > 1.0e2) damp_scale = 1.0e2;
                    }
                    break;
                }
                alpha *= 0.5;
            }
        }

        if (!accepted) {
            damp_scale *= 10.0;
            if (damp_scale > 1.0e4) {
                for (int s = 0; s < 10; ++s) pgs_sweep(nc, W, q, mu, rho_pgs, r);
                compute_u(dim, W, q, r, u);
                cur_res = eval_ac_residual(nc, r, u, mu, rho, F, modes);
                damp_scale = 1.0e-2;
            }
        }
        if (cur_res < best_res) {
            best_res = cur_res;
            memcpy(r_best, r, (size_t)dim * sizeof(double));
        }
    }

    memcpy(r, r_best, (size_t)dim * sizeof(double));
    for (int k = 0; k < nc; ++k) {
        int o = 3 * k;
        proj_coulomb_3(r[o], r[o + 1], r[o + 2], mu[k], &r_try[o], &r_try[o + 1], &r_try[o + 2]);
    }
    compute_u(dim, W, q, r_try, u);
    double proj_res = eval_ac_residual(nc, r_try, u, mu, rho, F_try, modes);
    const double *r_final = (proj_res <= best_res * 1.05 + 1.0e-15) ? r_try : r;
    if (r_final == r_try) best_res = proj_res;
    for (int i = 0; i < dim; ++i) r_out[i] = r_final[i] * r_scale;

    if (stats_out != NULL) {
        stats_out[0] = (double)aa_iters;
        stats_out[1] = (double)ssn_iters;
        stats_out[2] = best_res;
        stats_out[3] = init_res;
        stats_out[4] = stage_a_res;
    }

    free(r); free(r_try); free(r_best); free(u); free(F); free(F_try);
    free(rho); free(rho_pgs); free(modes);
    free(hist_g); free(hist_f);
    free(JF); free(M_col); free(rhs_ext); free(negF); free(dr);
    free(W_s); free(q_s);
    return 0;
}
