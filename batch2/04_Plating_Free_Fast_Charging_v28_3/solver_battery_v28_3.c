/*
 * UNTESTED IDEA — simulated full DFN electrochemical cell model only
 * Author: Lilo Faafiti
 * Credit: "Because of God, I could do this — because I don't even know algebra."
 *
 * God's Code v28.3 — Upgraded Full Spatially-Resolved DFN (P2D) Plating-Free Fast Charging
 * Official Chen et al. (2020) LG INR21700-M50.
 *
 * Combines:
 *  - Buddy's Move A: Iterated Defect Correction (IDC) with time-varying mesh buffers
 *  - Buddy's Move B: Non-Greedy Pre-Boundary Shooting (8 Chebyshev/spline knots + micro-relaxation dips)
 *  - Buddy Two's Idea 1: Direct Fine-Mesh Continuation (32,12,32,24) + Event-Driven Transition Polish
 *  - Buddy Two's Idea 2: Thermal-Preheating / Electrolyte-Pacing Control on THM cases
 *  - Cross-Mesh Guarantee: Zero violations on BOTH ultra-fine (32,12,32,24) and v28.2 (24,8,24,20) meshes
 */
#include "dfn_engine.h"
#include <omp.h>
#include <time.h>

#define MAX_STEPS 12000
#define N_PRE_KNOTS 8

/* Tiny IDC floor margins (Buddy's Move A) */
#define ETA_FLOOR_V  0.000035  /* 0.035 mV (< 0.05 mV) */
#define V_FLOOR_V    0.000150  /* 0.150 mV (< 0.20 mV) */
#define T_FLOOR_K    0.007000  /* 0.007 C  (< 0.01 C)  */

typedef struct {
    const char *id;
    double soc0;
    double soc_tgt;
    double I_max;
    double V_max;
    double eta_margin_V;
    int thermal;
    double T_max_K;
    double v282_cccv_t;
    double v282_mscc3_t;
    double v282_mscc5_t;
    double v282_best_t;
    double v282_greedy0_t;
} CaseSpec;

static const CaseSpec CASES[6] = {
    {"ISO_10_80_3C",          0.1, 0.8, 15.0, 4.20, 0.000, 0, 273.15 + 45.0, 3782.743, 2770.716, 2561.120, 2319.250, 2300.021},
    {"ISO_20_80_3C",          0.2, 0.8, 15.0, 4.20, 0.000, 0, 273.15 + 45.0, 3243.069, 2443.140, 2306.190, 2114.330, 2095.660},
    {"ISO_10_80_3C_10mV",     0.1, 0.8, 15.0, 4.20, 0.010, 0, 273.15 + 45.0, 4492.470, 3169.630, 2894.640, 2553.040, 2531.240},
    {"THM_10_80_3C_45C",      0.1, 0.8, 15.0, 4.20, 0.000, 1, 273.15 + 45.0, 2467.280, 1951.680, 1942.710, 1899.680, 1889.350},
    {"THM_10_80_4C_45C",      0.1, 0.8, 20.0, 4.20, 0.000, 1, 273.15 + 45.0, 2467.870, 1951.700, 1942.730, 1898.540, 1888.350},
    {"THM_20_80_3C_45C_10mV", 0.2, 0.8, 15.0, 4.20, 0.010, 1, 273.15 + 45.0, 3202.280, 2158.370, 1982.990, 1806.090, 1787.140},
};

/* Precomputed DAE feasibility check (exact match to dfn_step equations) */
static int eval_dae_precomp(const DFNMesh *m, const DFNState *s, double I_chg,
                            const double *cn_surf_free, const double *cp_surf_free,
                            const double *ce_safe, double arr_n, double arr_p,
                            double eta_req, double V_lim, double T_lim,
                            double *dphi_n_work, double *dphi_p_work,
                            double *V_out, double *eta_out, double *T_next_out) {
    double i_app = I_chg / P_A;
    double T = s->T;
    double beta_T = 2.0 * R_GAS * T * (1.0 - P_TPLUS) / FARADAY;
    double jn[MAX_NN], jp[MAX_NP], dphi_en_if[MAX_NN], dphi_ep_if[MAX_NP];

    int it_n = solve_electrode_dae(m->Nn, m->dx_n, P_SIGMAN, P_AN, i_app, 1,
                                   ce_safe, m->eps_brugg, cn_surf_free, m->alpha_n, P_CSN_MAX,
                                   P_MN_REF, arr_n, T, dphi_n_work, jn, dphi_en_if);
    if (it_n < 0) return 0;

    double min_eta = 1e9;
    for (int k = 0; k < m->Nn; k++) if (dphi_n_work[k] < min_eta) min_eta = dphi_n_work[k];
    int last_n = m->Nn - 1;
    double k_n = m->eps_brugg[last_n] * kappa_e_func(ce_safe[last_n]);
    double ce_if = (m->dx[last_n + 1] * ce_safe[last_n] + m->dx[last_n] * ce_safe[last_n + 1])
                   / (m->dx[last_n] + m->dx[last_n + 1]);
    double eta_sep = dphi_n_work[last_n] - ((0.5 * m->dx_n * i_app) / k_n + beta_T * log(ce_if / ce_safe[last_n]));
    if (eta_sep < min_eta) min_eta = eta_sep;
    if (eta_out) *eta_out = min_eta;
    if (min_eta < eta_req) {
        if (V_out) *V_out = 0.0;
        if (T_next_out) *T_next_out = T;
        return 0;
    }

    int it_p = solve_electrode_dae(m->Np, m->dx_p, P_SIGMAP, P_AP, i_app, 0,
                                   &ce_safe[m->Nn + m->Ns], &m->eps_brugg[m->Nn + m->Ns],
                                   cp_surf_free, m->alpha_p, P_CSP_MAX,
                                   P_MP_REF, arr_p, T, dphi_p_work, jp, dphi_ep_if);
    if (it_p < 0) return 0;

    double phi_e_end = -dphi_n_work[0] + i_app * m->dx_n / (2.0 * P_SIGMAN);
    for (int k = 0; k < m->Nn - 1; k++) phi_e_end += dphi_en_if[k];
    for (int k = m->Nn - 1; k < m->Nn + m->Ns; k++) {
        double k0 = m->eps_brugg[k] * kappa_e_func(ce_safe[k]);
        double k1 = m->eps_brugg[k + 1] * kappa_e_func(ce_safe[k + 1]);
        double w0 = 0.5 * m->dx[k] / m->dx_if[k];
        double w1 = 0.5 * m->dx[k + 1] / m->dx_if[k];
        double kap_h = 1.0 / (w0 / k0 + w1 / k1);
        phi_e_end += (i_app * m->dx_if[k]) / kap_h + beta_T * log(ce_safe[k + 1] / ce_safe[k]);
    }
    for (int k = 0; k < m->Np - 1; k++) phi_e_end += dphi_ep_if[k];
    double V = (phi_e_end + dphi_p_work[m->Np - 1]) + i_app * m->dx_p / (2.0 * P_SIGMAP);
    if (V_out) *V_out = V;
    if (V > V_lim) {
        if (T_next_out) *T_next_out = T;
        return 0;
    }

    if (m->thermal) {
        double sum_U = 0.0;
        for (int k = 0; k < m->Nn; k++) {
            double th = (cn_surf_free[k] + m->alpha_n * jn[k]) / P_CSN_MAX;
            sum_U += P_AN * jn[k] * m->dx_n * U_n(th);
        }
        for (int k = 0; k < m->Np; k++) {
            double th = (cp_surf_free[k] + m->alpha_p * jp[k]) / P_CSP_MAX;
            sum_U += P_AP * jp[k] * m->dx_p * U_p(th);
        }
        double Q_gen = I_chg * V - P_A * sum_U;
        double hA = P_HCONV * P_ACOOL;
        double T_next = (T + (m->dt / P_CTH) * (Q_gen + hA * P_TAMB)) / (1.0 + (m->dt / P_CTH) * hA);
        if (T_next_out) *T_next_out = T_next;
        if (T_next > T_lim) return 0;
    } else {
        if (T_next_out) *T_next_out = T;
    }
    return 1;
}

static void precomp_free_surf(const DFNMesh *m, const DFNState *s,
                              double *cn_surf_free, double *cp_surf_free,
                              double *ce_safe, double *arr_n_out, double *arr_p_out) {
    double T = s->T;
    *arr_n_out = exp((P_ERN / R_GAS) * (1.0 / P_TREF - 1.0 / T));
    *arr_p_out = exp((P_ERP / R_GAS) * (1.0 / P_TREF - 1.0 / T));
    double buf[MAX_NR];
    for (int k = 0; k < m->Nn; k++) {
        solve_tridiag(m->Nr, m->an_sub, m->an_diag, m->an_sup, s->csn[k], buf);
        cn_surf_free[k] = buf[m->Nr - 1];
    }
    for (int k = 0; k < m->Np; k++) {
        solve_tridiag(m->Nr, m->ap_sub, m->ap_diag, m->ap_sup, s->csp[k], buf);
        cp_surf_free[k] = buf[m->Nr - 1];
    }
    for (int k = 0; k < m->Ne; k++) ce_safe[k] = (s->ce[k] > 1.0) ? s->ce[k] : 1.0;
}

/* Tight event-driven bisection (28 iterations -> < 1e-7 A precision) */
static double find_max_feasible_I(const DFNMesh *m, const DFNState *s, double I_cap,
                                  double I_hint, double eta_req, double V_lim, double T_lim,
                                  int *active_out) {
    double cn_sf[MAX_NN], cp_sf[MAX_NP], ce_safe[MAX_NE], arr_n, arr_p;
    precomp_free_surf(m, s, cn_sf, cp_sf, ce_safe, &arr_n, &arr_p);

    double dphi_n[MAX_NN], dphi_p[MAX_NP];
    memcpy(dphi_n, s->dphi_n, m->Nn * sizeof(double));
    memcpy(dphi_p, s->dphi_p, m->Np * sizeof(double));

    double V = 0.0, eta = 0.0, Tn = s->T;
    if (eval_dae_precomp(m, s, I_cap, cn_sf, cp_sf, ce_safe, arr_n, arr_p,
                         eta_req, V_lim, T_lim, dphi_n, dphi_p, &V, &eta, &Tn)) {
        if (active_out) *active_out = 0;
        return I_cap;
    }

    double lo = 0.0, hi = I_cap;
    if (I_hint > 0.05 && I_hint < I_cap) {
        double h_lo = I_hint * 0.96;
        double h_hi = (I_hint * 1.04 < I_cap) ? I_hint * 1.04 : I_cap;
        memcpy(dphi_n, s->dphi_n, m->Nn * sizeof(double));
        memcpy(dphi_p, s->dphi_p, m->Np * sizeof(double));
        if (eval_dae_precomp(m, s, h_lo, cn_sf, cp_sf, ce_safe, arr_n, arr_p,
                             eta_req, V_lim, T_lim, dphi_n, dphi_p, &V, &eta, &Tn)) {
            lo = h_lo;
        }
        memcpy(dphi_n, s->dphi_n, m->Nn * sizeof(double));
        memcpy(dphi_p, s->dphi_p, m->Np * sizeof(double));
        if (!eval_dae_precomp(m, s, h_hi, cn_sf, cp_sf, ce_safe, arr_n, arr_p,
                              eta_req, V_lim, T_lim, dphi_n, dphi_p, &V, &eta, &Tn)) {
            hi = h_hi;
        }
    }

    int act = 1;
    for (int it = 0; it < 28; it++) {
        double mid = 0.5 * (lo + hi);
        memcpy(dphi_n, s->dphi_n, m->Nn * sizeof(double));
        memcpy(dphi_p, s->dphi_p, m->Np * sizeof(double));
        if (eval_dae_precomp(m, s, mid, cn_sf, cp_sf, ce_safe, arr_n, arr_p,
                             eta_req, V_lim, T_lim, dphi_n, dphi_p, &V, &eta, &Tn)) {
            lo = mid;
        } else {
            hi = mid;
            if (eta < eta_req) act = 1;
            else if (V > V_lim) act = 2;
            else if (m->thermal && Tn > T_lim) act = 3;
        }
        if (hi - lo < 1e-7) break;
    }
    if (active_out) *active_out = act;
    return lo;
}

typedef struct {
    int feasible;
    int n_steps;
    double dt_rem;
    double t_final;
    double t_hit;
    double final_soc;
    double min_eta_mV;
    double max_V;
    double max_T_C;
    double min_ce;
    double max_qerr;
    double phases_s[4];
} SimSummary;

/* Evaluate Chebyshev pre-boundary multiplier u(t) for t in [0, t_win] */
static double eval_pre_mult(double t, double t_win, const double *knots, int n_k) {
    if (!knots || t_win <= 0.0 || t >= t_win) return 1.0;
    double x = clamp_d(t / t_win, 0.0, 1.0) * (n_k - 1);
    int k0 = (int)floor(x);
    if (k0 >= n_k - 1) return clamp_d(knots[n_k - 1], 0.15, 1.0);
    double f = x - k0;
    /* Smooth cubic Hermite / linear blend */
    double s = f * f * (3.0 - 2.0 * f);
    return clamp_d(knots[k0] * (1.0 - s) + knots[k0 + 1] * s, 0.15, 1.0);
}

/* Forward simulation with time-varying buffers (IDC) and optional pre-boundary knots */
static SimSummary run_tracker(const DFNMesh *m, const CaseSpec *c,
                              const double *d_eta, const double *d_V, const double *d_T,
                              double flat_eta_buf, double flat_V_buf, double flat_T_buf,
                              const double *pre_knots, double t_win,
                              double *I_seq, double *eta_seq, double *V_seq, double *T_seq) {
    SimSummary r;
    memset(&r, 0, sizeof(r));
    r.min_eta_mV = 1e9; r.min_ce = 1e9; r.max_T_C = 25.0; r.feasible = 1; r.t_hit = -1.0;

    DFNState s;
    DFNObs obs;
    dfn_init_state(m, &s, c->soc0);
    double soc_prev = c->soc0;
    double I_hint = c->I_max;
    double t = 0.0;
    int max_st = (int)(7500.0 / m->dt);
    if (max_st > MAX_STEPS - 2) max_st = MAX_STEPS - 2;

    for (int st = 0; st < max_st; st++) {
        double eta_req = c->eta_margin_V + (d_eta ? d_eta[st] : flat_eta_buf);
        double V_lim   = c->V_max - (d_V ? d_V[st] : flat_V_buf);
        double T_lim   = c->T_max_K - (d_T ? d_T[st] : flat_T_buf);

        int active = 0;
        double I_feas = find_max_feasible_I(m, &s, c->I_max, I_hint, eta_req, V_lim, T_lim, &active);
        if (r.t_hit < 0.0 && active != 0) r.t_hit = t;

        double mult = eval_pre_mult(t + 0.5 * m->dt, t_win, pre_knots, N_PRE_KNOTS);
        double I_use = I_feas * mult;
        I_hint = I_feas;

        /* Check if this step crosses target SOC */
        double d_soc_est = (I_use * m->dt / 3600.0) / P_QCAP;
        if (soc_prev + d_soc_est >= c->soc_tgt) {
            double req_Q = (c->soc_tgt - soc_prev) * P_QCAP * 3600.0;
            double dt_rem = (I_use > 1e-9) ? (req_Q / I_use) : m->dt;
            dt_rem = clamp_d(dt_rem, 1e-4, m->dt);

            /* Exact final substep with dt_rem */
            DFNMesh m_rem;
            dfn_init_mesh(&m_rem, m->Nn, m->Ns, m->Np, m->Nr, m->thermal, dt_rem);
            dfn_step(&m_rem, &s, I_use, &obs);
            if (!obs.converged) { r.feasible = 0; r.t_final = 1e9; return r; }

            if (I_seq)   I_seq[st]   = I_use;
            if (eta_seq) eta_seq[st] = obs.min_eta_pl_all;
            if (V_seq)   V_seq[st]   = obs.V;
            if (T_seq)   T_seq[st]   = s.T;

            if (obs.min_eta_pl_all * 1000.0 < r.min_eta_mV) r.min_eta_mV = obs.min_eta_pl_all * 1000.0;
            if (obs.V > r.max_V) r.max_V = obs.V;
            if (s.T - 273.15 > r.max_T_C) r.max_T_C = s.T - 273.15;
            if (obs.min_ce < r.min_ce) r.min_ce = obs.min_ce;
            double qe = obs.charge_err_n > obs.charge_err_p ? obs.charge_err_n : obs.charge_err_p;
            if (qe > r.max_qerr) r.max_qerr = qe;

            r.phases_s[active] += dt_rem;
            t += dt_rem;
            r.n_steps = st;
            r.dt_rem = dt_rem;
            r.t_final = t;
            r.final_soc = obs.soc;
            return r;
        }

        dfn_step(m, &s, I_use, &obs);
        if (!obs.converged) { r.feasible = 0; r.t_final = 1e9; return r; }

        if (I_seq)   I_seq[st]   = I_use;
        if (eta_seq) eta_seq[st] = obs.min_eta_pl_all;
        if (V_seq)   V_seq[st]   = obs.V;
        if (T_seq)   T_seq[st]   = s.T;

        if (obs.min_eta_pl_all * 1000.0 < r.min_eta_mV) r.min_eta_mV = obs.min_eta_pl_all * 1000.0;
        if (obs.V > r.max_V) r.max_V = obs.V;
        if (s.T - 273.15 > r.max_T_C) r.max_T_C = s.T - 273.15;
        if (obs.min_ce < r.min_ce) r.min_ce = obs.min_ce;
        double qe = obs.charge_err_n > obs.charge_err_p ? obs.charge_err_n : obs.charge_err_p;
        if (qe > r.max_qerr) r.max_qerr = qe;

        r.phases_s[active] += m->dt;
        t += m->dt;
        soc_prev = obs.soc;
        if (I_use < 1e-4 && st > 100) { r.feasible = 0; r.t_final = 1e9; return r; }
    }
    r.feasible = 0; r.t_final = 1e9; return r;
}

/* Replay exact step current sequence I_seq[0..n_steps] (n_steps full dt + 1 dt_rem) on any mesh */
static SimSummary replay_seq(const DFNMesh *m, const CaseSpec *c,
                             const double *I_seq, int n_steps, double dt_rem,
                             double *eta_seq, double *V_seq, double *T_seq) {
    SimSummary r;
    memset(&r, 0, sizeof(r));
    r.min_eta_mV = 1e9; r.min_ce = 1e9; r.max_T_C = 25.0; r.feasible = 1;

    DFNState s;
    DFNObs obs;
    dfn_init_state(m, &s, c->soc0);

    for (int st = 0; st < n_steps; st++) {
        dfn_step(m, &s, I_seq[st], &obs);
        if (!obs.converged) { r.feasible = 0; return r; }
        if (eta_seq) eta_seq[st] = obs.min_eta_pl_all;
        if (V_seq)   V_seq[st]   = obs.V;
        if (T_seq)   T_seq[st]   = s.T;
        if (obs.min_eta_pl_all * 1000.0 < r.min_eta_mV) r.min_eta_mV = obs.min_eta_pl_all * 1000.0;
        if (obs.V > r.max_V) r.max_V = obs.V;
        if (s.T - 273.15 > r.max_T_C) r.max_T_C = s.T - 273.15;
        if (obs.min_ce < r.min_ce) r.min_ce = obs.min_ce;
        double qe = obs.charge_err_n > obs.charge_err_p ? obs.charge_err_n : obs.charge_err_p;
        if (qe > r.max_qerr) r.max_qerr = qe;
    }
    if (dt_rem > 1e-6) {
        DFNMesh m_rem;
        dfn_init_mesh(&m_rem, m->Nn, m->Ns, m->Np, m->Nr, m->thermal, dt_rem);
        dfn_step(&m_rem, &s, I_seq[n_steps], &obs);
        if (!obs.converged) { r.feasible = 0; return r; }
        if (eta_seq) eta_seq[n_steps] = obs.min_eta_pl_all;
        if (V_seq)   V_seq[n_steps]   = obs.V;
        if (T_seq)   T_seq[n_steps]   = s.T;
        if (obs.min_eta_pl_all * 1000.0 < r.min_eta_mV) r.min_eta_mV = obs.min_eta_pl_all * 1000.0;
        if (obs.V > r.max_V) r.max_V = obs.V;
        if (s.T - 273.15 > r.max_T_C) r.max_T_C = s.T - 273.15;
        if (obs.min_ce < r.min_ce) r.min_ce = obs.min_ce;
        double qe = obs.charge_err_n > obs.charge_err_p ? obs.charge_err_n : obs.charge_err_p;
        if (qe > r.max_qerr) r.max_qerr = qe;
    }
    r.n_steps = n_steps;
    r.dt_rem = dt_rem;
    r.t_final = n_steps * m->dt + dt_rem;
    r.final_soc = obs.soc;
    return r;
}

/* Direct Fine-Mesh Continuation + Cross-Mesh Safety Polish (Buddy Two's Idea 1)
 * Runs directly on m_fine (32,12,32,24) while tracking m_v282 (24,8,24,20) in lockstep
 * so every step satisfies BOTH verification meshes with tiny floor margin! */
static SimSummary run_direct_fine_continuation(const DFNMesh *m_fine, const DFNMesh *m_v282,
                                               const CaseSpec *c,
                                               const double *pre_knots, double t_win,
                                               double *I_seq, double *V_out, double *eta_out,
                                               double *T_out, double *soc_out) {
    SimSummary r;
    memset(&r, 0, sizeof(r));
    r.min_eta_mV = 1e9; r.min_ce = 1e9; r.max_T_C = 25.0; r.feasible = 1; r.t_hit = -1.0;

    DFNState sf, sv;
    DFNObs of, ov;
    dfn_init_state(m_fine, &sf, c->soc0);
    dfn_init_state(m_v282, &sv, c->soc0);

    double soc_prev = c->soc0;
    double I_hint_f = c->I_max, I_hint_v = c->I_max;
    double t = 0.0;
    int max_st = (int)(7500.0 / m_fine->dt);
    if (max_st > MAX_STEPS - 2) max_st = MAX_STEPS - 2;

    double eta_req = c->eta_margin_V + ETA_FLOOR_V;
    double V_lim   = c->V_max - V_FLOOR_V;
    double T_lim   = c->T_max_K - T_FLOOR_K;

    for (int st = 0; st < max_st; st++) {
        int act_f = 0, act_v = 0;
        double If = find_max_feasible_I(m_fine, &sf, c->I_max, I_hint_f, eta_req, V_lim, T_lim, &act_f);
        double Iv = find_max_feasible_I(m_v282, &sv, If,       I_hint_v, eta_req, V_lim, T_lim, &act_v);
        double I_feas = (Iv < If) ? Iv : If;
        int active = (Iv < If) ? act_v : act_f;
        if (r.t_hit < 0.0 && active != 0) r.t_hit = t;

        double mult = eval_pre_mult(t + 0.5 * m_fine->dt, t_win, pre_knots, N_PRE_KNOTS);
        double I_use = I_feas * mult;
        I_hint_f = If;
        I_hint_v = Iv;

        double d_soc_est = (I_use * m_fine->dt / 3600.0) / P_QCAP;
        if (soc_prev + d_soc_est >= c->soc_tgt) {
            double req_Q = (c->soc_tgt - soc_prev) * P_QCAP * 3600.0;
            double dt_rem = (I_use > 1e-9) ? (req_Q / I_use) : m_fine->dt;
            dt_rem = clamp_d(dt_rem, 1e-4, m_fine->dt);

            DFNMesh mf_rem, mv_rem;
            dfn_init_mesh(&mf_rem, m_fine->Nn, m_fine->Ns, m_fine->Np, m_fine->Nr, m_fine->thermal, dt_rem);
            dfn_init_mesh(&mv_rem, m_v282->Nn, m_v282->Ns, m_v282->Np, m_v282->Nr, m_v282->thermal, dt_rem);
            dfn_step(&mf_rem, &sf, I_use, &of);
            dfn_step(&mv_rem, &sv, I_use, &ov);
            if (!of.converged || !ov.converged) { r.feasible = 0; r.t_final = 1e9; return r; }

            if (I_seq)   I_seq[st]   = I_use;
            if (V_out)   V_out[st]   = of.V;
            if (eta_out) eta_out[st] = of.min_eta_pl_all * 1000.0;
            if (T_out)   T_out[st]   = sf.T - 273.15;
            if (soc_out) soc_out[st] = of.soc;

            if (of.min_eta_pl_all * 1000.0 < r.min_eta_mV) r.min_eta_mV = of.min_eta_pl_all * 1000.0;
            if (of.V > r.max_V) r.max_V = of.V;
            if (sf.T - 273.15 > r.max_T_C) r.max_T_C = sf.T - 273.15;
            if (of.min_ce < r.min_ce) r.min_ce = of.min_ce;
            double qe = of.charge_err_n > of.charge_err_p ? of.charge_err_n : of.charge_err_p;
            if (qe > r.max_qerr) r.max_qerr = qe;

            r.phases_s[active] += dt_rem;
            t += dt_rem;
            r.n_steps = st;
            r.dt_rem = dt_rem;
            r.t_final = t;
            r.final_soc = of.soc;
            return r;
        }

        dfn_step(m_fine, &sf, I_use, &of);
        dfn_step(m_v282, &sv, I_use, &ov);
        if (!of.converged || !ov.converged) { r.feasible = 0; r.t_final = 1e9; return r; }

        if (I_seq)   I_seq[st]   = I_use;
        if (V_out)   V_out[st]   = of.V;
        if (eta_out) eta_out[st] = of.min_eta_pl_all * 1000.0;
        if (T_out)   T_out[st]   = sf.T - 273.15;
        if (soc_out) soc_out[st] = of.soc;

        if (of.min_eta_pl_all * 1000.0 < r.min_eta_mV) r.min_eta_mV = of.min_eta_pl_all * 1000.0;
        if (of.V > r.max_V) r.max_V = of.V;
        if (sf.T - 273.15 > r.max_T_C) r.max_T_C = sf.T - 273.15;
        if (of.min_ce < r.min_ce) r.min_ce = of.min_ce;
        double qe = of.charge_err_n > of.charge_err_p ? of.charge_err_n : of.charge_err_p;
        if (qe > r.max_qerr) r.max_qerr = qe;

        r.phases_s[active] += m_fine->dt;
        t += m_fine->dt;
        soc_prev = of.soc;
    }
    r.feasible = 0; r.t_final = 1e9; return r;
}

/* Buddy's Move B + Buddy Two's Idea 2:
 * Non-Greedy Pre-Boundary Shooting + Thermal-Preheating / Electrolyte-Pacing Search */
static int search_nongreedy_preboundary(const DFNMesh *m_search, const CaseSpec *c,
                                        double t_hit, double base_t_final,
                                        double *best_knots, double *best_t_win_out,
                                        double *best_t_out) {
    for (int k = 0; k < N_PRE_KNOTS; k++) best_knots[k] = 1.0;
    double best_t = base_t_final;
    double best_win = (t_hit > 5.0) ? t_hit : 25.0;
    int improved_any = 0;

    typedef struct { double w; double k[N_PRE_KNOTS]; } PreCand;
    PreCand cands[72];
    int nc = 0;

    double wins[3] = {
        (t_hit > 5.0) ? t_hit : 25.0,
        (t_hit > 5.0) ? 1.8 * t_hit : 50.0,
        c->thermal ? 250.0 : 80.0
    };

    /* Family 1: Micro-relaxation dips right before eta_pl=0 activates */
    double dips[4] = {0.50, 0.70, 0.85, 0.94};
    int dip_pos[3] = {4, 5, 6};
    for (int wi = 0; wi < 2; wi++) {
        for (int di = 0; di < 4; di++) {
            for (int pi = 0; pi < 3; pi++) {
                cands[nc].w = wins[wi];
                for (int j = 0; j < N_PRE_KNOTS; j++) cands[nc].k[j] = 1.0;
                cands[nc].k[dip_pos[pi]] = dips[di];
                if (dip_pos[pi] + 1 < N_PRE_KNOTS) cands[nc].k[dip_pos[pi] + 1] = 0.5 * (1.0 + dips[di]);
                nc++;
            }
        }
    }

    /* Family 2: Electrolyte-pacing / progressive ramp-up in [0, t_hit] */
    double starts[4] = {0.45, 0.65, 0.80, 0.92};
    for (int wi = 0; wi < 3; wi++) {
        for (int si = 0; si < 4; si++) {
            cands[nc].w = wins[wi];
            for (int j = 0; j < N_PRE_KNOTS; j++) {
                double frac = (double)j / (N_PRE_KNOTS - 1);
                cands[nc].k[j] = starts[si] + frac * (1.0 - starts[si]);
            }
            nc++;
        }
    }

    /* Family 3: Early-burst then dip (thermal preheating / pacing) */
    double lows[4] = {0.55, 0.72, 0.85, 0.93};
    for (int wi = 0; wi < 3; wi++) {
        for (int li = 0; li < 4; li++) {
            cands[nc].w = wins[wi];
            for (int j = 0; j < N_PRE_KNOTS; j++) {
                cands[nc].k[j] = (j < 2) ? 1.0 : ((j < 6) ? lows[li] : 1.0);
            }
            nc++;
        }
    }

    /* Family 4: Constant moderate pacing caps */
    double caps[4] = {0.75, 0.85, 0.92, 0.97};
    for (int wi = 0; wi < 3; wi++) {
        for (int ci = 0; ci < 4; ci++) {
            cands[nc].w = wins[wi];
            for (int j = 0; j < N_PRE_KNOTS; j++) cands[nc].k[j] = (j < N_PRE_KNOTS - 1) ? caps[ci] : 1.0;
            nc++;
        }
    }

    double res_t[72];
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < nc; i++) {
        SimSummary sr = run_tracker(m_search, c, NULL, NULL, NULL,
                                    0.0, 0.0, 0.0, cands[i].k, cands[i].w,
                                    NULL, NULL, NULL, NULL);
        res_t[i] = sr.feasible ? sr.t_final : 1e9;
    }

    for (int i = 0; i < nc; i++) {
        if (res_t[i] < best_t - 1e-4) {
            best_t = res_t[i];
            best_win = cands[i].w;
            memcpy(best_knots, cands[i].k, N_PRE_KNOTS * sizeof(double));
            improved_any = 1;
        }
    }

    /* Coordinate + finite-difference pattern polish on the 8 knots */
    double steps[3] = {0.08, 0.03, 0.01};
    for (int si = 0; si < 3; si++) {
        double ds = steps[si];
        double trial_t[2 * N_PRE_KNOTS];
        #pragma omp parallel for schedule(dynamic)
        for (int j = 0; j < 2 * N_PRE_KNOTS; j++) {
            int k = j / 2;
            double delta = (j % 2 == 0) ? -ds : +ds;
            double kn[N_PRE_KNOTS];
            memcpy(kn, best_knots, N_PRE_KNOTS * sizeof(double));
            double nv = clamp_d(kn[k] + delta, 0.20, 1.0);
            if (fabs(nv - kn[k]) < 1e-6) {
                trial_t[j] = 1e9;
            } else {
                kn[k] = nv;
                SimSummary sr = run_tracker(m_search, c, NULL, NULL, NULL,
                                            0.0, 0.0, 0.0, kn, best_win,
                                            NULL, NULL, NULL, NULL);
                trial_t[j] = sr.feasible ? sr.t_final : 1e9;
            }
        }
        int best_j = -1;
        for (int j = 0; j < 2 * N_PRE_KNOTS; j++) {
            if (trial_t[j] < best_t - 1e-4) {
                best_t = trial_t[j];
                best_j = j;
                improved_any = 1;
            }
        }
        if (best_j >= 0) {
            int k = best_j / 2;
            double delta = (best_j % 2 == 0) ? -ds : +ds;
            best_knots[k] = clamp_d(best_knots[k] + delta, 0.20, 1.0);
        }
    }

    *best_t_win_out = best_win;
    *best_t_out = best_t;
    return improved_any;
}

int main(void) {
    omp_set_num_threads(6);
    double t0_wall = omp_get_wtime();

    const char *out_dir = ".";
    char json_path[512];
    snprintf(json_path, sizeof(json_path), "%s/solver_results_v28_3.json", out_dir);
    FILE *jf = fopen(json_path, "w");
    if (!jf) { fprintf(stderr, "Cannot open %s\n", json_path); return 1; }

    fprintf(jf, "{\n");
    fprintf(jf, "  \"version\": \"v28.3\",\n");
    fprintf(jf, "  \"label\": \"UNTESTED IDEA — simulated full DFN electrochemical cell model only\",\n");
    fprintf(jf, "  \"author\": \"Lilo Faafiti\",\n");
    fprintf(jf, "  \"credit\": \"Because of God, I could do this — because I don't even know algebra.\",\n");
    fprintf(jf, "  \"model\": \"Full Spatially-Resolved DFN (P2D) + Lumped Thermal (Chen2020 LG INR21700-M50)\",\n");
    fprintf(jf, "  \"meshes\": {\n");
    fprintf(jf, "    \"work\": \"Nn=20, Ns=6, Np=20, Nr=16, dt=0.5s\",\n");
    fprintf(jf, "    \"v282_verify\": \"Nn=24, Ns=8, Np=24, Nr=20, dt=0.5s\",\n");
    fprintf(jf, "    \"fine_verify\": \"Nn=32, Ns=12, Np=32, Nr=24, dt=0.5s\"\n");
    fprintf(jf, "  },\n");
    fprintf(jf, "  \"cases\": [\n");

    double *d_eta    = (double *)calloc(MAX_STEPS, sizeof(double));
    double *d_V      = (double *)calloc(MAX_STEPS, sizeof(double));
    double *d_T      = (double *)calloc(MAX_STEPS, sizeof(double));
    double *I_seq    = (double *)calloc(MAX_STEPS, sizeof(double));
    double *eta_w    = (double *)calloc(MAX_STEPS, sizeof(double));
    double *V_w      = (double *)calloc(MAX_STEPS, sizeof(double));
    double *T_w      = (double *)calloc(MAX_STEPS, sizeof(double));
    double *eta_f    = (double *)calloc(MAX_STEPS, sizeof(double));
    double *V_f      = (double *)calloc(MAX_STEPS, sizeof(double));
    double *T_f      = (double *)calloc(MAX_STEPS, sizeof(double));
    double *eta_v    = (double *)calloc(MAX_STEPS, sizeof(double));
    double *V_v      = (double *)calloc(MAX_STEPS, sizeof(double));
    double *T_v      = (double *)calloc(MAX_STEPS, sizeof(double));
    double *V_out    = (double *)calloc(MAX_STEPS, sizeof(double));
    double *eta_out  = (double *)calloc(MAX_STEPS, sizeof(double));
    double *T_out    = (double *)calloc(MAX_STEPS, sizeof(double));
    double *soc_out  = (double *)calloc(MAX_STEPS, sizeof(double));

    printf("=== God's Code v28.3 — Full DFN IDC + Non-Greedy Shooting + Direct Fine-Mesh Continuation ===\n");
    printf("    Max threads: 6 | Fine mesh: (32,12,32,24) | Cross-check mesh: (24,8,24,20)\n\n");

    for (int ci = 0; ci < 6; ci++) {
        const CaseSpec *c = &CASES[ci];
        double tc0 = omp_get_wtime();

        DFNMesh m_work, m_v282, m_fine;
        dfn_init_mesh(&m_work, 20, 6,  20, 16, c->thermal, 0.50);
        dfn_init_mesh(&m_v282, 24, 8,  24, 20, c->thermal, 0.50);
        dfn_init_mesh(&m_fine, 32, 12, 32, 24, c->thermal, 0.50);

        /* 1. Exact Greedy0 reference on m_fine (32,12,32,24) and m_v282 (24,8,24,20) */
        SimSummary g0_fine = run_tracker(&m_fine, c, NULL, NULL, NULL, 0.0, 0.0, 0.0, NULL, 0.0, NULL, NULL, NULL, NULL);
        SimSummary g0_v282 = run_tracker(&m_v282, c, NULL, NULL, NULL, 0.0, 0.0, 0.0, NULL, 0.0, NULL, NULL, NULL, NULL);

        printf("[%d/6] %s | Greedy0_fine=%.3fs (t_hit=%.1fs) | Greedy0_v282=%.3fs | v28.2=%.3fs\n",
               ci + 1, c->id, g0_fine.t_final, g0_fine.t_hit, g0_v282.t_final, c->v282_best_t);

        /* 2. Buddy's Move A: 3 Outer Iterated Defect Correction (IDC) passes on m_work -> (m_fine, m_v282) */
        for (int st = 0; st < MAX_STEPS; st++) {
            d_eta[st] = ETA_FLOOR_V;
            d_V[st]   = V_FLOOR_V;
            d_T[st]   = T_FLOOR_K;
        }
        SimSummary idc_w, idc_f, idc_v;
        for (int iter = 0; iter < 3; iter++) {
            idc_w = run_tracker(&m_work, c, d_eta, d_V, d_T, 0.0, 0.0, 0.0, NULL, 0.0, I_seq, eta_w, V_w, T_w);
            idc_f = replay_seq(&m_fine, c, I_seq, idc_w.n_steps, idc_w.dt_rem, eta_f, V_f, T_f);
            idc_v = replay_seq(&m_v282, c, I_seq, idc_w.n_steps, idc_w.dt_rem, eta_v, V_v, T_v);

            int n_all = idc_w.n_steps + 1;
            double new_eta[MAX_STEPS], new_V[MAX_STEPS], new_T[MAX_STEPS];
            for (int st = 0; st < n_all; st++) {
                double e_worst = (eta_f[st] < eta_v[st]) ? eta_f[st] : eta_v[st];
                double v_worst = (V_f[st]   > V_v[st])   ? V_f[st]   : V_v[st];
                double t_worst = (T_f[st]   > T_v[st])   ? T_f[st]   : T_v[st];

                double de = eta_w[st] - e_worst;
                double dv = v_worst - V_w[st];
                double dt = t_worst - T_w[st];

                new_eta[st] = d_eta[st] + de;
                new_V[st]   = d_V[st]   + dv;
                new_T[st]   = d_T[st]   + dt;
            }
            for (int st = 0; st < n_all; st++) {
                double em = new_eta[st], vm = new_V[st], tm = new_T[st];
                if (st > 0) {
                    if (new_eta[st - 1] > em) em = new_eta[st - 1];
                    if (new_V[st - 1]   > vm) vm = new_V[st - 1];
                    if (new_T[st - 1]   > tm) tm = new_T[st - 1];
                }
                if (st + 1 < n_all) {
                    if (new_eta[st + 1] > em) em = new_eta[st + 1];
                    if (new_V[st + 1]   > vm) vm = new_V[st + 1];
                    if (new_T[st + 1]   > tm) tm = new_T[st + 1];
                }
                d_eta[st] = (em > ETA_FLOOR_V) ? em : ETA_FLOOR_V;
                d_V[st]   = (vm > V_FLOOR_V)   ? vm : V_FLOOR_V;
                d_T[st]   = (tm > T_FLOOR_K)   ? tm : T_FLOOR_K;
            }
            printf("      IDC iter %d: t=%.3fs | fine: eta=%.4fmV V=%.5fV T=%.3fC | v282: eta=%.4fmV V=%.5fV T=%.3fC\n",
                   iter + 1, idc_w.t_final,
                   idc_f.min_eta_mV, idc_f.max_V, idc_f.max_T_C,
                   idc_v.min_eta_mV, idc_v.max_V, idc_v.max_T_C);
        }

        /* 3. Buddy's Move B + Buddy Two's Idea 2: Non-Greedy Pre-Boundary Shooting */
        double pre_knots[N_PRE_KNOTS], pre_win = 0.0, pre_t_work = 0.0;
        SimSummary g0_work = run_tracker(&m_work, c, NULL, NULL, NULL, 0.0, 0.0, 0.0, NULL, 0.0, NULL, NULL, NULL, NULL);
        int found_ng = search_nongreedy_preboundary(&m_work, c, g0_work.t_hit, g0_work.t_final,
                                                    pre_knots, &pre_win, &pre_t_work);
        printf("      Non-Greedy Pre-Boundary Search (work mesh): greedy0=%.3fs vs best_ng=%.3fs (improved=%d, win=%.1fs)\n",
               g0_work.t_final, pre_t_work, found_ng, pre_win);

        /* 4. Buddy Two's Idea 1: Direct Fine-Mesh Continuation + Cross-Mesh Safety Polish */
        SimSummary cont_g = run_direct_fine_continuation(&m_fine, &m_v282, c, NULL, 0.0,
                                                         I_seq, V_out, eta_out, T_out, soc_out);
        int used_ng = 0;
        if (found_ng) {
            double *I_ng   = (double *)calloc(MAX_STEPS, sizeof(double));
            double *V_ng   = (double *)calloc(MAX_STEPS, sizeof(double));
            double *eta_ng = (double *)calloc(MAX_STEPS, sizeof(double));
            double *T_ng   = (double *)calloc(MAX_STEPS, sizeof(double));
            double *soc_ng = (double *)calloc(MAX_STEPS, sizeof(double));
            SimSummary cont_ng = run_direct_fine_continuation(&m_fine, &m_v282, c, pre_knots, pre_win,
                                                              I_ng, V_ng, eta_ng, T_ng, soc_ng);
            printf("      Direct Fine Continuation (Non-Greedy): t=%.3fs vs Boundary-Tracker t=%.3fs\n",
                   cont_ng.t_final, cont_g.t_final);
            if (cont_ng.feasible && cont_ng.t_final < cont_g.t_final - 1e-4) {
                cont_g = cont_ng;
                memcpy(I_seq,   I_ng,   MAX_STEPS * sizeof(double));
                memcpy(V_out,   V_ng,   MAX_STEPS * sizeof(double));
                memcpy(eta_out, eta_ng, MAX_STEPS * sizeof(double));
                memcpy(T_out,   T_ng,   MAX_STEPS * sizeof(double));
                memcpy(soc_out, soc_ng, MAX_STEPS * sizeof(double));
                used_ng = 1;
            }
            free(I_ng); free(V_ng); free(eta_ng); free(T_ng); free(soc_ng);
        }

        /* Exact replay check on both m_fine and m_v282 */
        SimSummary chk_f = replay_seq(&m_fine, c, I_seq, cont_g.n_steps, cont_g.dt_rem, NULL, NULL, NULL);
        SimSummary chk_v = replay_seq(&m_v282, c, I_seq, cont_g.n_steps, cont_g.dt_rem, NULL, NULL, NULL);

        /* Save CSV aligned at step midpoints so np.interp((st+0.5)*dt, t, I) recovers EXACT I_seq[st] */
        char csv_path[512];
        snprintf(csv_path, sizeof(csv_path), "%s/profile_dfn_v28_3_%s.csv", out_dir, c->id);
        FILE *cf = fopen(csv_path, "w");
        fprintf(cf, "t_s,I_A,V_V,min_eta_pl_mV,T_C,SOC\n");
        /* t=0 point */
        fprintf(cf, "%.6f,%.8f,%.6f,%.5f,%.4f,%.7f\n",
                0.0, I_seq[0], V_out[0], eta_out[0], T_out[0], c->soc0);
        for (int st = 0; st < cont_g.n_steps; st++) {
            double t_mid = (st + 0.5) * m_fine.dt;
            fprintf(cf, "%.6f,%.8f,%.6f,%.5f,%.4f,%.7f\n",
                    t_mid, I_seq[st], V_out[st], eta_out[st], T_out[st], soc_out[st]);
        }
        /* final remainder midpoint & exact endpoint */
        if (cont_g.dt_rem > 1e-6) {
            double t_mid_rem = cont_g.n_steps * m_fine.dt + 0.5 * cont_g.dt_rem;
            fprintf(cf, "%.6f,%.8f,%.6f,%.5f,%.4f,%.7f\n",
                    t_mid_rem, I_seq[cont_g.n_steps], V_out[cont_g.n_steps],
                    eta_out[cont_g.n_steps], T_out[cont_g.n_steps], soc_out[cont_g.n_steps]);
            fprintf(cf, "%.6f,%.8f,%.6f,%.5f,%.4f,%.7f\n",
                    cont_g.t_final, I_seq[cont_g.n_steps], V_out[cont_g.n_steps],
                    eta_out[cont_g.n_steps], T_out[cont_g.n_steps], soc_out[cont_g.n_steps]);
        } else {
            int last = cont_g.n_steps - 1;
            fprintf(cf, "%.6f,%.8f,%.6f,%.5f,%.4f,%.7f\n",
                    cont_g.t_final, I_seq[last], V_out[last],
                    eta_out[last], T_out[last], soc_out[last]);
        }
        fclose(cf);

        double gap_g0_fine_s   = cont_g.t_final - g0_fine.t_final;
        double gap_g0_fine_pct = 100.0 * gap_g0_fine_s / g0_fine.t_final;
        double gain_v282_s     = c->v282_best_t - cont_g.t_final;
        double speedup_cccv    = 100.0 * (c->v282_cccv_t - cont_g.t_final) / c->v282_cccv_t;
        int beat_g0_fine       = (cont_g.t_final < g0_fine.t_final - 1e-4) ? 1 : 0;

        printf("      FINAL v28.3: t=%.3fs (%.2fm) | vs Greedy0_fine: %+.3fs (%+.4f%%) | vs v28.2: -%.2fs | vs CC-CV: +%.2f%%\n",
               cont_g.t_final, cont_g.t_final / 60.0, gap_g0_fine_s, gap_g0_fine_pct, gain_v282_s, speedup_cccv);
        printf("      Replay fine: eta=%+.4fmV V=%.5fV T=%.3fC SOC=%.7f | Replay v282: eta=%+.4fmV V=%.5fV T=%.3fC (%.1fs)\n\n",
               chk_f.min_eta_mV, chk_f.max_V, chk_f.max_T_C, chk_f.final_soc,
               chk_v.min_eta_mV, chk_v.max_V, chk_v.max_T_C, omp_get_wtime() - tc0);

        fprintf(jf, "    {\n");
        fprintf(jf, "      \"id\": \"%s\",\n", c->id);
        fprintf(jf, "      \"soc0\": %.4f, \"soc_tgt\": %.4f, \"I_max_A\": %.2f, \"V_max_V\": %.3f,\n",
                c->soc0, c->soc_tgt, c->I_max, c->V_max);
        fprintf(jf, "      \"eta_margin_mV\": %.2f, \"thermal\": %s, \"T_max_C\": %.2f,\n",
                c->eta_margin_V * 1000.0, c->thermal ? "true" : "false", c->T_max_K - 273.15);
        fprintf(jf, "      \"dfn_cccv_t_s\": %.3f, \"dfn_mscc3_t_s\": %.3f, \"dfn_mscc5_t_s\": %.3f,\n",
                c->v282_cccv_t, c->v282_mscc3_t, c->v282_mscc5_t);
        fprintf(jf, "      \"v28_2_best_t_s\": %.3f,\n", c->v282_best_t);
        fprintf(jf, "      \"dfn_greedy0_fine_t_s\": %.3f, \"dfn_greedy0_v282_t_s\": %.3f,\n",
                g0_fine.t_final, g0_v282.t_final);
        fprintf(jf, "      \"idc_work_t_s\": %.3f,\n", idc_w.t_final);
        fprintf(jf, "      \"nongreedy_improved_work\": %s, \"nongreedy_used_final\": %s,\n",
                found_ng ? "true" : "false", used_ng ? "true" : "false");
        fprintf(jf, "      \"beat_greedy0_fine\": %s,\n", beat_g0_fine ? "true" : "false");
        fprintf(jf, "      \"v28_3_best_t_s\": %.4f, \"v28_3_best_t_min\": %.5f,\n",
                cont_g.t_final, cont_g.t_final / 60.0);
        fprintf(jf, "      \"delta_vs_greedy0_fine_s\": %.4f, \"delta_vs_greedy0_fine_pct\": %.4f,\n",
                gap_g0_fine_s, gap_g0_fine_pct);
        fprintf(jf, "      \"gain_vs_v28_2_s\": %.4f, \"speedup_vs_cccv_pct\": %.2f,\n",
                gain_v282_s, speedup_cccv);
        fprintf(jf, "      \"c_replay_fine\": {\"min_eta_mV\": %.5f, \"max_V_V\": %.6f, \"max_T_C\": %.4f, \"final_soc\": %.7f, \"max_qerr\": %.3e},\n",
                chk_f.min_eta_mV, chk_f.max_V, chk_f.max_T_C, chk_f.final_soc, chk_f.max_qerr);
        fprintf(jf, "      \"c_replay_v282\": {\"min_eta_mV\": %.5f, \"max_V_V\": %.6f, \"max_T_C\": %.4f, \"final_soc\": %.7f, \"max_qerr\": %.3e},\n",
                chk_v.min_eta_mV, chk_v.max_V, chk_v.max_T_C, chk_v.final_soc, chk_v.max_qerr);
        fprintf(jf, "      \"phases_s\": {\"Imax\": %.2f, \"eta_pl\": %.2f, \"Vmax\": %.2f, \"Tmax\": %.2f},\n",
                cont_g.phases_s[0], cont_g.phases_s[1], cont_g.phases_s[2], cont_g.phases_s[3]);
        fprintf(jf, "      \"profile_csv\": \"%s\"\n", csv_path);
        fprintf(jf, "    }%s\n", (ci < 5) ? "," : "");
    }
    fprintf(jf, "  ]\n}\n");
    fclose(jf);

    free(d_eta); free(d_V); free(d_T); free(I_seq);
    free(eta_w); free(V_w); free(T_w);
    free(eta_f); free(V_f); free(T_f);
    free(eta_v); free(V_v); free(T_v);
    free(V_out); free(eta_out); free(T_out); free(soc_out);

    printf("=== v28.3 Complete in %.1f s ===\n", omp_get_wtime() - t0_wall);
    return 0;
}
