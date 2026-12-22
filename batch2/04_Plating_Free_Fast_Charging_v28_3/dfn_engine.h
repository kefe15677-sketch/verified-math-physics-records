/*
 * UNTESTED IDEA — simulated full DFN electrochemical cell model only
 * Author: Lilo Faafiti
 * Credit: "Because of God, I could do this — because I don't even know algebra."
 *
 * Full Spatially-Resolved Doyle-Fuller-Newman (DFN / P2D) + Lumped Thermal Model
 * Official Chen et al. (2020) LG INR21700-M50 parameters.
 * Exact tridiagonal Schur-complement solid diffusion + Newton-Raphson DAE for (phi_s, phi_e, j).
 */
#ifndef DFN_ENGINE_H
#define DFN_ENGINE_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define R_GAS    8.314462618
#define FARADAY  96485.33212

/* Official Chen2020 LG M50 parameters */
#define P_LN       8.52e-5
#define P_LS       1.20e-5
#define P_LP       7.56e-5
#define P_A        (0.065 * 1.58)
#define P_ACOOL    0.00531
#define P_HCONV    10.0
#define P_TAMB     298.15
#define P_TREF     298.15
#define P_SIGMAN   215.0
#define P_CSN_MAX  33133.0
#define P_DSN      3.3e-14
#define P_EPS_EN   0.25
#define P_EPS_SN   0.75
#define P_RN       5.86e-6
#define P_BRUG_EN  1.5
#define P_MN_REF   6.48e-7
#define P_ERN      35000.0
#define P_CSN_100  29866.0

#define P_SIGMAP   0.18
#define P_CSP_MAX  63104.0
#define P_DSP      4.0e-15
#define P_EPS_EP   0.335
#define P_EPS_SP   0.665
#define P_RP       5.22e-6
#define P_BRUG_EP  1.5
#define P_MP_REF   3.42e-6
#define P_ERP      17800.0
#define P_CSP_100  17038.0

#define P_EPS_ES   0.47
#define P_BRUG_ES  1.5
#define P_CE0      1000.0
#define P_TPLUS    0.2594
#define P_QCAP     5.099464446
#define P_CTH      42.77529886

#define P_AN       (3.0 * P_EPS_SN / P_RN)
#define P_AP       (3.0 * P_EPS_SP / P_RP)

#define MAX_NN 40
#define MAX_NS 16
#define MAX_NP 40
#define MAX_NE (MAX_NN + MAX_NS + MAX_NP)
#define MAX_NR 32

static inline double clamp_d(double x, double lo, double hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

static inline double U_n(double sto) {
    sto = clamp_d(sto, 1e-6, 1.0 - 1e-6);
    return 1.9793 * exp(-39.3631 * sto) + 0.2482
         - 0.0909 * tanh(29.8538 * (sto - 0.1234))
         - 0.04478 * tanh(14.9159 * (sto - 0.2769))
         - 0.0205 * tanh(30.4444 * (sto - 0.6103));
}

static inline double dU_n(double sto) {
    sto = clamp_d(sto, 1e-6, 1.0 - 1e-6);
    double t1 = tanh(29.8538 * (sto - 0.1234));
    double t2 = tanh(14.9159 * (sto - 0.2769));
    double t3 = tanh(30.4444 * (sto - 0.6103));
    return -1.9793 * 39.3631 * exp(-39.3631 * sto)
         - 0.0909 * 29.8538 * (1.0 - t1 * t1)
         - 0.04478 * 14.9159 * (1.0 - t2 * t2)
         - 0.0205 * 30.4444 * (1.0 - t3 * t3);
}

static inline double U_p(double sto) {
    sto = clamp_d(sto, 1e-6, 1.0 - 1e-6);
    return -0.8090 * sto + 4.4875
         - 0.0428 * tanh(18.5138 * (sto - 0.5542))
         - 17.7326 * tanh(15.7890 * (sto - 0.3117))
         + 17.5842 * tanh(15.9308 * (sto - 0.3120));
}

static inline double dU_p(double sto) {
    sto = clamp_d(sto, 1e-6, 1.0 - 1e-6);
    double t1 = tanh(18.5138 * (sto - 0.5542));
    double t2 = tanh(15.7890 * (sto - 0.3117));
    double t3 = tanh(15.9308 * (sto - 0.3120));
    return -0.8090
         - 0.0428 * 18.5138 * (1.0 - t1 * t1)
         - 17.7326 * 15.7890 * (1.0 - t2 * t2)
         + 17.5842 * 15.9308 * (1.0 - t3 * t3);
}

static inline double D_e_func(double c_e) {
    double x = c_e / 1000.0;
    return 8.794e-11 * x * x - 3.972e-10 * x + 4.862e-10;
}

static inline double kappa_e_func(double c_e) {
    double x = c_e / 1000.0;
    if (x < 1e-4) x = 1e-4;
    return 0.1297 * x * x * x - 2.51 * x * sqrt(x) + 3.329 * x;
}

typedef struct {
    int Nn, Ns, Np, Ne, Nr;
    int thermal;
    double dt;
    double dr;
    double dx_n, dx_s, dx_p;
    double dx[MAX_NE];
    double eps_e[MAX_NE];
    double eps_brugg[MAX_NE];
    double dx_if[MAX_NE];
    double vol_r[MAX_NR];

    /* Precomputed tridiagonal LU factors for Backward Euler radial diffusion:
     * (I - dt * L_r) c_new = c_old + dt * b_r * j
     */
    double an_sub[MAX_NR], an_diag[MAX_NR], an_sup[MAX_NR], gn_vec[MAX_NR];
    double ap_sub[MAX_NR], ap_diag[MAX_NR], ap_sup[MAX_NR], gp_vec[MAX_NR];
    double alpha_n; /* d(c_sn_surf)/d(j_n) = gn_vec[Nr-1] - 0.5*dr*R_n/(F*D_sn) */
    double alpha_p; /* d(c_sp_surf)/d(j_p) = gp_vec[Nr-1] - 0.5*dr*R_p/(F*D_sp) */
} DFNMesh;

typedef struct {
    double csn[MAX_NN][MAX_NR];
    double csp[MAX_NP][MAX_NR];
    double ce[MAX_NE];
    double T;
    double dphi_n[MAX_NN]; /* warm-start for Newton DAE */
    double dphi_p[MAX_NP];
} DFNState;

typedef struct {
    double V;
    double soc;
    double min_eta_pl_center; /* min over all anode cell centers */
    double eta_pl_sep;        /* exact extrapolated anode/separator face x = L_n */
    double min_eta_pl_all;    /* min(min_eta_pl_center, eta_pl_sep) */
    double min_ce;
    double max_th_ns;
    double min_th_ps;
    double Q_gen;             /* exact total heat generation [W] */
    double Q_gen_local;       /* local sum check [W] */
    double charge_err_n;      /* |sum a_n j_n dx_n - (-i_app)| */
    double charge_err_p;      /* |sum a_p j_p dx_p - (+i_app)| */
    double jn[MAX_NN];
    double jp[MAX_NP];
    double phi_e[MAX_NE];
    int newton_iters_n, newton_iters_p;
    int converged;
} DFNObs;

static void solve_tridiag(int n, const double *sub, const double *diag, const double *sup,
                          const double *rhs, double *x) {
    double c_prime[MAX_NE];
    double d_prime[MAX_NE];
    double inv = 1.0 / diag[0];
    c_prime[0] = sup[0] * inv;
    d_prime[0] = rhs[0] * inv;
    for (int i = 1; i < n; i++) {
        double m = 1.0 / (diag[i] - sub[i] * c_prime[i - 1]);
        c_prime[i] = sup[i] * m;
        d_prime[i] = (rhs[i] - sub[i] * d_prime[i - 1]) * m;
    }
    x[n - 1] = d_prime[n - 1];
    for (int i = n - 2; i >= 0; i--) {
        x[i] = d_prime[i] - c_prime[i] * x[i + 1];
    }
}

static void dfn_setup_radial(int Nr, double D_s, double R_s, double dt,
                             const double *vol_r,
                             double *sub, double *diag, double *sup,
                             double *g_vec, double *alpha_out) {
    double dr = 1.0 / Nr;
    double coef = D_s / (R_s * R_s);
    double rhs[MAX_NR];
    for (int i = 0; i < Nr; i++) {
        double r_lo = i * dr;
        double r_hi = (i + 1) * dr;
        double c_lo = (i > 0) ? (coef * (r_lo * r_lo / dr) / vol_r[i]) : 0.0;
        double c_hi = (i < Nr - 1) ? (coef * (r_hi * r_hi / dr) / vol_r[i]) : 0.0;
        sub[i]  = -dt * c_lo;
        sup[i]  = -dt * c_hi;
        diag[i] = 1.0 + dt * (c_lo + c_hi);
        rhs[i]  = 0.0;
    }
    /* Surface flux: dc/dt[Nr-1] += (-j / (F * R_s)) / vol_r[Nr-1] */
    rhs[Nr - 1] = dt * (-1.0 / (FARADAY * R_s)) / vol_r[Nr - 1];
    solve_tridiag(Nr, sub, diag, sup, rhs, g_vec);
    /* c_surf = c[Nr-1] + 0.5*dr*R_s*(-j/(F*D_s)) = c_free[Nr-1] + (g_vec[Nr-1] - 0.5*dr*R_s/(F*D_s)) * j */
    *alpha_out = g_vec[Nr - 1] - 0.5 * dr * R_s / (FARADAY * D_s);
}

static void dfn_init_mesh(DFNMesh *m, int Nn, int Ns, int Np, int Nr, int thermal, double dt) {
    memset(m, 0, sizeof(*m));
    m->Nn = Nn; m->Ns = Ns; m->Np = Np; m->Ne = Nn + Ns + Np; m->Nr = Nr;
    m->thermal = thermal;
    m->dt = dt;
    m->dr = 1.0 / Nr;
    for (int i = 0; i < Nr; i++) {
        double r0 = i * m->dr, r1 = (i + 1) * m->dr;
        m->vol_r[i] = (r1*r1*r1 - r0*r0*r0) / 3.0;
    }
    m->dx_n = P_LN / Nn;
    m->dx_s = P_LS / Ns;
    m->dx_p = P_LP / Np;
    for (int i = 0; i < Nn; i++) {
        m->dx[i] = m->dx_n; m->eps_e[i] = P_EPS_EN;
        m->eps_brugg[i] = pow(P_EPS_EN, P_BRUG_EN);
    }
    for (int i = 0; i < Ns; i++) {
        int k = Nn + i;
        m->dx[k] = m->dx_s; m->eps_e[k] = P_EPS_ES;
        m->eps_brugg[k] = pow(P_EPS_ES, P_BRUG_ES);
    }
    for (int i = 0; i < Np; i++) {
        int k = Nn + Ns + i;
        m->dx[k] = m->dx_p; m->eps_e[k] = P_EPS_EP;
        m->eps_brugg[k] = pow(P_EPS_EP, P_BRUG_EP);
    }
    for (int i = 0; i < m->Ne - 1; i++) {
        m->dx_if[i] = 0.5 * (m->dx[i] + m->dx[i + 1]);
    }
    dfn_setup_radial(Nr, P_DSN, P_RN, dt, m->vol_r, m->an_sub, m->an_diag, m->an_sup, m->gn_vec, &m->alpha_n);
    dfn_setup_radial(Nr, P_DSP, P_RP, dt, m->vol_r, m->ap_sub, m->ap_diag, m->ap_sup, m->gp_vec, &m->alpha_p);
}

static void dfn_init_state(const DFNMesh *m, DFNState *s, double soc0) {
    double q_dis = P_QCAP * (1.0 - soc0);
    double cn0 = P_CSN_100 - q_dis * 3600.0 / (FARADAY * P_EPS_SN * P_LN * P_A);
    double cp0 = P_CSP_100 + q_dis * 3600.0 / (FARADAY * P_EPS_SP * P_LP * P_A);
    for (int k = 0; k < m->Nn; k++) {
        for (int r = 0; r < m->Nr; r++) s->csn[k][r] = cn0;
        s->dphi_n[k] = U_n(cn0 / P_CSN_MAX);
    }
    for (int k = 0; k < m->Np; k++) {
        for (int r = 0; r < m->Nr; r++) s->csp[k][r] = cp0;
        s->dphi_p[k] = U_p(cp0 / P_CSP_MAX);
    }
    for (int k = 0; k < m->Ne; k++) s->ce[k] = P_CE0;
    s->T = P_TAMB;
}

static double dfn_soc(const DFNMesh *m, const DFNState *s) {
    double cn_sum = 0.0;
    for (int k = 0; k < m->Nn; k++) {
        double c_avg = 0.0;
        for (int r = 0; r < m->Nr; r++) c_avg += m->vol_r[r] * s->csn[k][r];
        cn_sum += 3.0 * c_avg;
    }
    double cn_mean = cn_sum / m->Nn;
    return 1.0 - (P_CSN_100 - cn_mean) * (FARADAY * P_EPS_SN * P_LN * P_A) / (3600.0 * P_QCAP);
}

/* Solve scalar implicit BV relation for j given dphi, c_surf_free, alpha, ce, T:
 *   j = 2 * i0(c_surf) * sinh( gamma * (dphi - U(c_surf / c_max)) )
 *   where c_surf = c_surf_free + alpha * j
 * Returns j and derivative dj/d(dphi).
 */
static inline void solve_local_bv(double dphi, double c_free, double alpha, double c_max,
                                  double ce_k, double m_ref, double arr, double gamma,
                                  int is_anode, double *j_out, double *dj_ddphi_out) {
    /* Initial guess with explicit c_surf = c_free */
    double cs = clamp_d(c_free, 1e-5 * c_max, (1.0 - 1e-5) * c_max);
    double th = cs / c_max;
    double U = is_anode ? U_n(th) : U_p(th);
    double i0 = m_ref * arr * sqrt(ce_k * cs * (c_max - cs));
    double arg = clamp_d(gamma * (dphi - U), -30.0, 30.0);
    double j = 2.0 * i0 * sinh(arg);

    if (fabs(alpha) < 1e-30) {
        *j_out = j;
        *dj_ddphi_out = 2.0 * i0 * gamma * cosh(arg);
        return;
    }

    /* Scalar Newton for f(j) = j - 2*i0(cs)*sinh(gamma*(dphi - U(cs/c_max))) = 0 */
    /* Clamp j so cs stays strictly inside (1e-5, 1-1e-5)*c_max */
    double j_lo = ((1.0 - 1e-5) * c_max - c_free) / alpha; /* alpha < 0 -> j_lo < 0 */
    double j_hi = (1e-5 * c_max - c_free) / alpha;         /* alpha < 0 -> j_hi > 0 */
    if (j_lo > j_hi) { double tmp = j_lo; j_lo = j_hi; j_hi = tmp; }
    j = clamp_d(j, j_lo * 0.99, j_hi * 0.99);

    double df_dj = 1.0, df_ddphi = -1.0;
    for (int it = 0; it < 12; it++) {
        cs = clamp_d(c_free + alpha * j, 1e-5 * c_max, (1.0 - 1e-5) * c_max);
        th = cs / c_max;
        U = is_anode ? U_n(th) : U_p(th);
        double dU = (is_anode ? dU_n(th) : dU_p(th)) / c_max;
        double prod = cs * (c_max - cs);
        i0 = m_ref * arr * sqrt(ce_k * prod);
        double di0_dcs = i0 * 0.5 * (c_max - 2.0 * cs) / prod;
        arg = clamp_d(gamma * (dphi - U), -30.0, 30.0);
        double sh = sinh(arg), ch = cosh(arg);
        double bv = 2.0 * i0 * sh;
        double f = j - bv;
        double dbv_dcs = 2.0 * di0_dcs * sh - 2.0 * i0 * ch * gamma * dU;
        df_dj = 1.0 - dbv_dcs * alpha;
        df_ddphi = -2.0 * i0 * ch * gamma;
        if (fabs(f) < 1e-13 * (1.0 + fabs(j))) break;
        double step = f / df_dj;
        double j_new = j - step;
        if (j_new <= j_lo) j_new = 0.5 * (j + j_lo);
        if (j_new >= j_hi) j_new = 0.5 * (j + j_hi);
        j = j_new;
    }
    *j_out = j;
    *dj_ddphi_out = -df_ddphi / df_dj;
}

/* Solve electrode DAE (tridiagonal Newton in dphi[0..N-1]) */
static int solve_electrode_dae(int N, double dx, double sigma_s, double a_s,
                               double i_app, int is_anode,
                               const double *ce_el, const double *eps_brugg_el,
                               const double *c_free, double alpha, double c_max,
                               double m_ref, double arr, double T,
                               double *dphi, double *j_out, double *dphi_e_if) {
    double beta_T = 2.0 * R_GAS * T * (1.0 - P_TPLUS) / FARADAY;
    double gamma = FARADAY / (2.0 * R_GAS * T);

    /* Precompute interface conductivities & conductances */
    double kap_if[MAX_NN];
    double G_if[MAX_NN];
    double dlnc[MAX_NN];
    for (int k = 0; k < N - 1; k++) {
        double k0 = eps_brugg_el[k] * kappa_e_func(ce_el[k]);
        double k1 = eps_brugg_el[k + 1] * kappa_e_func(ce_el[k + 1]);
        kap_if[k] = 2.0 * k0 * k1 / (k0 + k1);
        G_if[k] = (sigma_s * kap_if[k]) / ((sigma_s + kap_if[k]) * dx);
        dlnc[k] = log(ce_el[k + 1] / ce_el[k]);
    }

    double sub[MAX_NN], diag[MAX_NN], sup[MAX_NN], res[MAX_NN], step[MAX_NN];
    int converged = 0;
    int it = 0;
    for (it = 0; it < 40; it++) {
        double max_res = 0.0;
        double ie_if[MAX_NN + 1];
        ie_if[0] = is_anode ? 0.0 : -i_app;
        ie_if[N] = is_anode ? -i_app : 0.0;
        for (int k = 0; k < N - 1; k++) {
            double frac = kap_if[k] / (sigma_s + kap_if[k]);
            ie_if[k + 1] = frac * (-i_app) + G_if[k] * ((dphi[k + 1] - dphi[k]) + beta_T * dlnc[k]);
        }
        for (int k = 0; k < N; k++) {
            double jk, djk;
            solve_local_bv(dphi[k], c_free[k], alpha, c_max, ce_el[k], m_ref, arr, gamma, is_anode, &jk, &djk);
            j_out[k] = jk;
            double Fk = (ie_if[k + 1] - ie_if[k]) - a_s * dx * jk;
            res[k] = -Fk;
            if (fabs(Fk) > max_res) max_res = fabs(Fk);
            double gL = (k > 0) ? G_if[k - 1] : 0.0;
            double gR = (k < N - 1) ? G_if[k] : 0.0;
            sub[k]  = gL;
            sup[k]  = gR;
            diag[k] = -(gL + gR) - a_s * dx * djk;
        }
        if (max_res < 1e-11 * (1.0 + fabs(i_app))) {
            converged = 1;
            break;
        }
        solve_tridiag(N, sub, diag, sup, res, step);
        double max_step = 0.0;
        for (int k = 0; k < N; k++) if (fabs(step[k]) > max_step) max_step = fabs(step[k]);
        double damp = (max_step > 0.2) ? (0.2 / max_step) : 1.0;
        for (int k = 0; k < N; k++) dphi[k] += damp * step[k];
        if (max_step < 1e-14 && max_res < 1e-10 * (1.0 + fabs(i_app))) { converged = 1; break; }
    }
    /* Compute interface electrolyte potential increments */
    for (int k = 0; k < N - 1; k++) {
        dphi_e_if[k] = (i_app * dx - sigma_s * (dphi[k + 1] - dphi[k]) + kap_if[k] * beta_T * dlnc[k])
                       / (sigma_s + kap_if[k]);
    }
    return converged ? it : -it;
}

/* Compute exact algebraic DAE observables at current state (use_implicit_cs=0 for instantaneous obs,
 * use_implicit_cs=1 for coupled Backward Euler step).
 */
static void dfn_eval_dae(const DFNMesh *m, DFNState *s, double I_chg,
                         int use_implicit_cs,
                         double csn_free[][MAX_NR], double csp_free[][MAX_NR],
                         DFNObs *obs) {
    double i_app = I_chg / P_A;
    double T = s->T;
    double beta_T = 2.0 * R_GAS * T * (1.0 - P_TPLUS) / FARADAY;
    double arr_n = exp(P_ERN / R_GAS * (1.0 / P_TREF - 1.0 / T));
    double arr_p = exp(P_ERP / R_GAS * (1.0 / P_TREF - 1.0 / T));

    double ce_safe[MAX_NE];
    double min_ce = 1e9;
    for (int k = 0; k < m->Ne; k++) {
        ce_safe[k] = s->ce[k] > 1.0 ? s->ce[k] : 1.0;
        if (s->ce[k] < min_ce) min_ce = s->ce[k];
    }

    double cn_surf_free[MAX_NN], cp_surf_free[MAX_NP];
    double alpha_n = use_implicit_cs ? m->alpha_n : (-0.5 * m->dr * P_RN / (FARADAY * P_DSN));
    double alpha_p = use_implicit_cs ? m->alpha_p : (-0.5 * m->dr * P_RP / (FARADAY * P_DSP));

    for (int k = 0; k < m->Nn; k++) {
        if (use_implicit_cs) {
            solve_tridiag(m->Nr, m->an_sub, m->an_diag, m->an_sup, s->csn[k], csn_free[k]);
            cn_surf_free[k] = csn_free[k][m->Nr - 1];
        } else {
            cn_surf_free[k] = s->csn[k][m->Nr - 1];
        }
    }
    for (int k = 0; k < m->Np; k++) {
        if (use_implicit_cs) {
            solve_tridiag(m->Nr, m->ap_sub, m->ap_diag, m->ap_sup, s->csp[k], csp_free[k]);
            cp_surf_free[k] = csp_free[k][m->Nr - 1];
        } else {
            cp_surf_free[k] = s->csp[k][m->Nr - 1];
        }
    }

    double dphi_en_if[MAX_NN], dphi_ep_if[MAX_NP];
    int it_n = solve_electrode_dae(m->Nn, m->dx_n, P_SIGMAN, P_AN, i_app, 1,
                                   ce_safe, m->eps_brugg, cn_surf_free, alpha_n, P_CSN_MAX,
                                   P_MN_REF, arr_n, T, s->dphi_n, obs->jn, dphi_en_if);
    int it_p = solve_electrode_dae(m->Np, m->dx_p, P_SIGMAP, P_AP, i_app, 0,
                                   &ce_safe[m->Nn + m->Ns], &m->eps_brugg[m->Nn + m->Ns],
                                   cp_surf_free, alpha_p, P_CSP_MAX,
                                   P_MP_REF, arr_p, T, s->dphi_p, obs->jp, dphi_ep_if);

    obs->newton_iters_n = it_n >= 0 ? it_n : -it_n;
    obs->newton_iters_p = it_p >= 0 ? it_p : -it_p;
    obs->converged = (it_n >= 0 && it_p >= 0) ? 1 : 0;

    /* Reconstruct phi_e across entire cell (gauge: phi_e[0] = -dphi_n[0] + i_app*dx_n/(2*sigma_n) so phi_sn(0)=0) */
    obs->phi_e[0] = -s->dphi_n[0] + i_app * m->dx_n / (2.0 * P_SIGMAN);
    for (int k = 0; k < m->Nn - 1; k++) {
        obs->phi_e[k + 1] = obs->phi_e[k] + dphi_en_if[k];
    }
    /* Across anode/sep, sep, sep/cathode: i_e = -i_app */
    for (int k = m->Nn - 1; k < m->Nn + m->Ns; k++) {
        double k0 = m->eps_brugg[k] * kappa_e_func(ce_safe[k]);
        double k1 = m->eps_brugg[k + 1] * kappa_e_func(ce_safe[k + 1]);
        double w0 = 0.5 * m->dx[k] / m->dx_if[k];
        double w1 = 0.5 * m->dx[k + 1] / m->dx_if[k];
        double kap_h = 1.0 / (w0 / k0 + w1 / k1);
        obs->phi_e[k + 1] = obs->phi_e[k] + (i_app * m->dx_if[k]) / kap_h
                          + beta_T * log(ce_safe[k + 1] / ce_safe[k]);
    }
    for (int k = 0; k < m->Np - 1; k++) {
        int idx = m->Nn + m->Ns + k;
        obs->phi_e[idx + 1] = obs->phi_e[idx] + dphi_ep_if[k];
    }

    /* Terminal voltage V = phi_sp(L) - phi_sn(0) */
    obs->V = (obs->phi_e[m->Ne - 1] + s->dphi_p[m->Np - 1]) + i_app * m->dx_p / (2.0 * P_SIGMAP);

    /* Plating overpotential across all anode nodes + exact separator face x = L_n */
    double min_eta_c = 1e9;
    double max_th_ns = 0.0, min_th_ps = 1.0;
    double sum_jn = 0.0, sum_jp = 0.0;
    double sum_Un_jn = 0.0, sum_Up_jp = 0.0;
    for (int k = 0; k < m->Nn; k++) {
        if (s->dphi_n[k] < min_eta_c) min_eta_c = s->dphi_n[k];
        double cs = cn_surf_free[k] + alpha_n * obs->jn[k];
        double th = cs / P_CSN_MAX;
        if (th > max_th_ns) max_th_ns = th;
        sum_jn += P_AN * obs->jn[k] * m->dx_n;
        sum_Un_jn += P_AN * obs->jn[k] * m->dx_n * U_n(th);
    }
    for (int k = 0; k < m->Np; k++) {
        double cs = cp_surf_free[k] + alpha_p * obs->jp[k];
        double th = cs / P_CSP_MAX;
        if (th < min_th_ps) min_th_ps = th;
        sum_jp += P_AP * obs->jp[k] * m->dx_p;
        sum_Up_jp += P_AP * obs->jp[k] * m->dx_p * U_p(th);
    }
    /* Extrapolated eta_pl at exact anode/separator interface x = L_n */
    int last_n = m->Nn - 1;
    double k_n = m->eps_brugg[last_n] * kappa_e_func(ce_safe[last_n]);
    double ce_if = (m->dx[last_n + 1] * ce_safe[last_n] + m->dx[last_n] * ce_safe[last_n + 1])
                   / (m->dx[last_n] + m->dx[last_n + 1]);
    double dphi_e_half = (0.5 * m->dx_n * i_app) / k_n + beta_T * log(ce_if / ce_safe[last_n]);
    obs->eta_pl_sep = s->dphi_n[last_n] - dphi_e_half;
    obs->min_eta_pl_center = min_eta_c;
    obs->min_eta_pl_all = (obs->eta_pl_sep < min_eta_c) ? obs->eta_pl_sep : min_eta_c;
    obs->min_ce = min_ce;
    obs->max_th_ns = max_th_ns;
    obs->min_th_ps = min_th_ps;
    obs->charge_err_n = fabs(sum_jn - (-i_app));
    obs->charge_err_p = fabs(sum_jp - (+i_app));

    /* Exact total heat generation (reversible dU/dT = 0 in Chen2020) */
    obs->Q_gen = I_chg * obs->V - P_A * (sum_Up_jp + sum_Un_jn);
    obs->soc = dfn_soc(m, s);
}

/* Advance full DFN + Lumped Thermal state by one implicit Backward Euler step dt */
static void dfn_step(const DFNMesh *m, DFNState *s, double I_chg, DFNObs *obs) {
    double csn_free[MAX_NN][MAX_NR];
    double csp_free[MAX_NP][MAX_NR];

    /* 1. Coupled implicit solid diffusion + Newton-Raphson DAE solve */
    dfn_eval_dae(m, s, I_chg, 1, csn_free, csp_free, obs);

    /* 2. Update solid concentrations exactly using Schur complement */
    for (int k = 0; k < m->Nn; k++) {
        double jk = obs->jn[k];
        for (int r = 0; r < m->Nr; r++) {
            s->csn[k][r] = csn_free[k][r] + m->gn_vec[r] * jk;
        }
    }
    for (int k = 0; k < m->Np; k++) {
        double jk = obs->jp[k];
        for (int r = 0; r < m->Nr; r++) {
            s->csp[k][r] = csp_free[k][r] + m->gp_vec[r] * jk;
        }
    }

    /* 3. Implicit Backward Euler update for electrolyte concentration c_e */
    double sub[MAX_NE], diag[MAX_NE], sup[MAX_NE], rhs[MAX_NE], ce_new[MAX_NE];
    double D_if[MAX_NE];
    for (int k = 0; k < m->Ne - 1; k++) {
        double c0 = s->ce[k] > 1.0 ? s->ce[k] : 1.0;
        double c1 = s->ce[k + 1] > 1.0 ? s->ce[k + 1] : 1.0;
        double D0 = m->eps_brugg[k] * D_e_func(c0);
        double D1 = m->eps_brugg[k + 1] * D_e_func(c1);
        double w0 = 0.5 * m->dx[k] / m->dx_if[k];
        double w1 = 0.5 * m->dx[k + 1] / m->dx_if[k];
        D_if[k] = 1.0 / (w0 / D0 + w1 / D1);
    }
    double src_coef = (1.0 - P_TPLUS) / FARADAY;
    for (int k = 0; k < m->Ne; k++) {
        double cL = (k > 0) ? (D_if[k - 1] / (m->dx_if[k - 1] * m->dx[k] * m->eps_e[k])) : 0.0;
        double cR = (k < m->Ne - 1) ? (D_if[k] / (m->dx_if[k] * m->dx[k] * m->eps_e[k])) : 0.0;
        sub[k]  = -m->dt * cL;
        sup[k]  = -m->dt * cR;
        diag[k] = 1.0 + m->dt * (cL + cR);
        double src = 0.0;
        if (k < m->Nn) src = src_coef * (P_AN * obs->jn[k]) / m->eps_e[k];
        else if (k >= m->Nn + m->Ns) src = src_coef * (P_AP * obs->jp[k - m->Nn - m->Ns]) / m->eps_e[k];
        rhs[k] = s->ce[k] + m->dt * src;
    }
    solve_tridiag(m->Ne, sub, diag, sup, rhs, ce_new);
    for (int k = 0; k < m->Ne; k++) s->ce[k] = ce_new[k];

    /* 4. Implicit lumped thermal update */
    if (m->thermal) {
        double hA = P_HCONV * P_ACOOL;
        s->T = (s->T + (m->dt / P_CTH) * (obs->Q_gen + hA * P_TAMB)) / (1.0 + (m->dt / P_CTH) * hA);
    }
    obs->soc = dfn_soc(m, s);
}

#endif /* DFN_ENGINE_H */
