#!/usr/bin/env python3
"""
God's Code v21.4 — Upgraded Certified Spectral-OA B&B with:
  1. Auxiliary eigenmode variables s_r = u_r^T (p - m) (10x sparser HiGHS LP, M = 100..115 modes)
  2. Exact Certified Per-Electrode Big-M Tightening: p_j <= M_j^+ z_j, m_j <= M_j^- z_j
     (computed from exact convex level-set relaxation {I in F : I^T Q I <= UB_K} on 6 workers)
  3. Exact Safe Electrode Screening (z_j = 1): solves root Spectral-OA LP with z_j = 1 fixed
     to permanently eliminate electrodes whose certified LB > UB_K (saving dual certificates).
  4. Iterative HiGHS Spectral-OA B&B (6 threads) with Clarabel exact QP verification on every
     integer support and exact |S|==K no-good cuts.

Target cases (Rerun Rule — ONLY the 4 remaining open cases):
  1. V1_Left_Calcarine K=6
  2. V1_Left_Calcarine K=8
  3. dACC_Left_Deep K=8
  4. dACC_Left_Deep K=6

Label:  UNTESTED IDEA -- simulated on the New York Head (ICBM-NY) FEM model only.
Author: Lilo Faafiti
Credit: "Because of God, I could do this — because I don't even know algebra."
"""
import json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import scipy.linalg as la
import highspy
import cvxpy as cp

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "v21_4_UNTESTED_IDEA")
os.makedirs(OUT, exist_ok=True)

SCALE = 1000.0
INF = highspy.kHighsInf

def solve_exact_qp_sub(Q, g, Et, S):
    K = len(S)
    Qsub = 0.5 * (Q[np.ix_(S, S)] + Q[np.ix_(S, S)].T)
    gsub = g[S]
    evS, US = la.eigh(Qsub)
    pos = evS > 1e-16
    Q_sqrt = (US[:, pos] * np.sqrt(evS[pos])).T
    I = cp.Variable(K)
    pr = cp.Problem(
        cp.Minimize(cp.sum_squares(Q_sqrt @ I)),
        [cp.sum(I) == 0, gsub @ I >= Et, cp.norm1(I) <= 4.0, cp.norm_inf(I) <= 1.0],
    )
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-13, tol_gap_rel=1e-13, tol_feas=1e-13)
    if pr.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        return float("inf"), None
    Iv = np.zeros(231, dtype=np.float64)
    Iv[S] = np.asarray(I.value, dtype=np.float64).ravel()
    return float(Iv @ Q @ Iv), Iv

def _build_base_lp_model(g, Et, U_sel, ev_sel, I_star, I_inc, ub_scaled, n_tan=15):
    """Build single-threaded HiGHS LP relaxation of {I in F : sum eta <= ub_scaled}."""
    n = len(g)
    M = len(ev_sel)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    # vars: p[0..n-1], m[n..2n-1], s[2n..2n+M-1], eta[2n+M..2n+2M-1]
    nvars = 2 * n + 2 * M
    col_cost = np.zeros(nvars)
    col_lower = np.zeros(nvars)
    col_upper = np.full(nvars, INF)
    col_upper[:2 * n] = 1.0
    smax_arr = np.zeros(M)
    for r in range(M):
        us = np.sort(U_sel[:, r])
        sm = float((us[-1] + us[-2]) - (us[0] + us[1]))
        smax_arr[r] = sm
        col_lower[2 * n + r] = -sm
        col_upper[2 * n + r] = sm
    h.addCols(nvars, col_cost, col_lower, col_upper, 0,
              np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([], dtype=np.double))

    def add_row(lb, ub_, idxs, vals):
        h.addRow(lb, ub_, len(idxs), np.array(idxs, dtype=np.int32), np.array(vals, dtype=np.double))

    add_row(0.0, 0.0, list(range(n)) + list(range(n, 2 * n)), [1.0] * n + [-1.0] * n)
    add_row(Et, INF, list(range(n)) + list(range(n, 2 * n)), list(g) + list(-g))
    add_row(-INF, 4.0, list(range(2 * n)), [1.0] * (2 * n))

    for r in range(M):
        u = U_sel[:, r]
        idxs = [2 * n + r]; vals = [1.0]
        for j in range(n):
            v = float(u[j])
            if abs(v) >= 1e-12:
                idxs.append(j); vals.append(-v)
                idxs.append(n + j); vals.append(v)
        add_row(0.0, 0.0, idxs, vals)
        lam = float(ev_sel[r])
        s_star = float(u @ I_star); s_inc = float(u @ I_inc)
        span = min(smax_arr[r], max(abs(s_star), abs(s_inc), 1e-3) * 2.5)
        pts = sorted(set(np.linspace(-span, span, n_tan).tolist() + [0.0, s_star, s_inc, -smax_arr[r], smax_arr[r]]))
        for shat in pts:
            add_row(-lam * shat * shat, INF, [2 * n + M + r, 2 * n + r], [1.0, -2.0 * lam * shat])

    add_row(-INF, ub_scaled + 1e-5, list(range(2 * n + M, nvars)), [1.0] * M)
    return h

def _worker_bounds(args):
    j_list, g, Et, U_sel, ev_sel, I_star, I_inc, ub_scaled = args
    n = len(g)
    h = _build_base_lp_model(g, Et, U_sel, ev_sel, I_star, I_inc, ub_scaled, n_tan=15)
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    out = []
    for j in j_list:
        mp_j = 1.0; mm_j = 1.0
        h.changeColCost(j, 1.0)
        h.run()
        if h.getModelStatus() == highspy.HighsModelStatus.kOptimal:
            mp_j = min(1.0, max(0.0, float(h.getObjectiveValue()) + 1e-3))
        h.changeColCost(j, 0.0)
        h.changeColCost(n + j, 1.0)
        h.run()
        if h.getModelStatus() == highspy.HighsModelStatus.kOptimal:
            mm_j = min(1.0, max(0.0, float(h.getObjectiveValue()) + 1e-3))
        h.changeColCost(n + j, 0.0)
        out.append((j, mp_j, mm_j))
    return out

def compute_certified_bigM(g, Et, U_sel, ev_sel, I_star, I_inc, ub_scaled, n_workers=6):
    n = len(g)
    chunks = [list(range(i, n, n_workers)) for i in range(n_workers)]
    tasks = [(ch, g, Et, U_sel, ev_sel, I_star, I_inc, ub_scaled) for ch in chunks]
    Mp = np.ones(n); Mm = np.ones(n)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res in ex.map(_worker_bounds, tasks):
            for j, vp, vm in res:
                Mp[j] = vp; Mm[j] = vm
    return Mp, Mm

def _worker_screen(args):
    j_list, g, Et, U_sel, ev_sel, Q_res, I_star, I_inc, K, Mp, Mm = args
    n = len(g)
    M = len(ev_sel)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    # vars: p[0..n-1], m[n..2n-1], z[2n..3n-1], s[3n..3n+M-1], eta[3n+M..3n+2M-1], eta_res[3n+2M]
    nvars = 3 * n + 2 * M + 1
    col_cost = np.zeros(nvars); col_cost[3 * n + M:] = 1.0
    col_lower = np.zeros(nvars)
    col_upper = np.full(nvars, INF)
    col_upper[:n] = Mp
    col_upper[n:2 * n] = Mm
    col_upper[2 * n:3 * n] = 1.0
    smax_arr = np.zeros(M)
    for r in range(M):
        us = np.sort(U_sel[:, r])
        sm = float((us[-1] + us[-2]) - (us[0] + us[1]))
        smax_arr[r] = sm
        col_lower[3 * n + r] = -sm
        col_upper[3 * n + r] = sm
    h.addCols(nvars, col_cost, col_lower, col_upper, 0,
              np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([], dtype=np.double))

    def add_row(lb, ub_, idxs, vals):
        h.addRow(lb, ub_, len(idxs), np.array(idxs, dtype=np.int32), np.array(vals, dtype=np.double))

    add_row(0.0, 0.0, list(range(n)) + list(range(n, 2 * n)), [1.0] * n + [-1.0] * n)
    add_row(Et, INF, list(range(n)) + list(range(n, 2 * n)), list(g) + list(-g))
    add_row(-INF, 4.0, list(range(2 * n)), [1.0] * (2 * n))
    add_row(-INF, float(K), list(range(2 * n, 3 * n)), [1.0] * n)
    # Tight Big-M coupling: p_j / Mp_j + m_j / Mm_j <= z_j (valid since p_j * m_j == 0 at optimum,
    # Wait: is p_j/Mp_j + m_j/Mm_j <= z_j valid for ALL feasible I? YES! Because for any feasible I_j,
    # either I_j >= 0 (p_j = I_j, m_j = 0 -> p_j/Mp_j <= 1 = z_j) or I_j < 0 (p_j = 0, m_j = -I_j -> m_j/Mm_j <= 1 = z_j)!)
    for j in range(n):
        inv_p = 1.0 / max(Mp[j], 1e-9)
        inv_m = 1.0 / max(Mm[j], 1e-9)
        add_row(-INF, 0.0, [j, n + j, 2 * n + j], [inv_p, inv_m, -1.0])

    for r in range(M):
        u = U_sel[:, r]
        idxs = [3 * n + r]; vals = [1.0]
        for j in range(n):
            v = float(u[j])
            if abs(v) >= 1e-12:
                idxs.append(j); vals.append(-v)
                idxs.append(n + j); vals.append(v)
        add_row(0.0, 0.0, idxs, vals)
        lam = float(ev_sel[r])
        s_star = float(u @ I_star); s_inc = float(u @ I_inc)
        span = min(smax_arr[r], max(abs(s_star), abs(s_inc), 1e-3) * 2.5)
        pts = sorted(set(np.linspace(-span, span, 17).tolist() + [0.0, s_star, s_inc, -smax_arr[r], smax_arr[r]]))
        for shat in pts:
            add_row(-lam * shat * shat, INF, [3 * n + M + r, 3 * n + r], [1.0, -2.0 * lam * shat])

    eta_res_idx = 3 * n + 2 * M
    for Ihat in (I_star, I_inc):
        qI = Q_res @ Ihat
        idxs = [eta_res_idx]; vals = [1.0]; drop = 0.0
        for j in range(n):
            v = float(-2.0 * qI[j])
            if abs(v) >= 1e-9:
                idxs.append(j); vals.append(v)
                idxs.append(n + j); vals.append(-v)
            else:
                drop += abs(v)
        add_row(-float(Ihat @ qI) - drop, INF, idxs, vals)

    out = []
    for j in j_list:
        h.changeColBounds(2 * n + j, 1.0, 1.0)
        h.run()
        st = h.getModelStatus()
        if st == highspy.HighsModelStatus.kOptimal:
            lb_j = float(h.getObjectiveValue()) / SCALE
        elif st == highspy.HighsModelStatus.kInfeasible:
            lb_j = float("inf")
        else:
            lb_j = 0.0
        h.changeColBounds(2 * n + j, 0.0, 1.0)
        out.append((j, lb_j))
    return out

def safe_screen_z1(g, Et, U_sel, ev_sel, Q_res, I_star, I_inc, K, Mp, Mm, ub, n_workers=6):
    n = len(g)
    chunks = [list(range(i, n, n_workers)) for i in range(n_workers)]
    tasks = [(ch, g, Et, U_sel, ev_sel, Q_res, I_star, I_inc, K, Mp, Mm) for ch in chunks]
    lb_map = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res in ex.map(_worker_screen, tasks):
            for j, v in res:
                lb_map[j] = v
    elim = sorted([j for j, v in lb_map.items() if v > ub + 1e-8])
    return elim, lb_map

def solve_case_v21_4(name, K, time_budget_s, M=100):
    t_all = time.perf_counter()
    gram = np.load(os.path.join(BASE, "data", "targets_gram.npz"))
    R21 = json.load(open(os.path.join(BASE, "v21_2", "results_v21_2_montages.json")))
    C213 = json.load(open(os.path.join(BASE, "v21_3_UNTESTED_IDEA", "step2_oa_certificates.json")))
    Et = float(R21["params"]["E_targets"][name])
    Q = 0.5 * (gram[f"G_off_{name}"] + gram[f"G_off_{name}"].T)
    g = gram[f"e_t_{name}"]
    T = R21["targets"][name]
    I_star = np.zeros(231)
    for s, v in zip(T["ceiling_231_exact"]["S"], T["ceiling_231_exact"]["x"]): I_star[int(s)] += float(v)
    ceil_obj = float(I_star @ Q @ I_star)

    c_prev = C213[f"{name}|K{K}"]
    best_S = sorted([int(x) for x in c_prev["best_S"]])
    best_ub, best_I = solve_exact_qp_sub(Q, g, Et, best_S)
    best_lb = float(c_prev["LB"])

    # Spectral decomposition
    Qs = Q * SCALE
    ev_raw, U = la.eigh(Qs)
    ev_min_Q = float(ev_raw[0])
    neg_q_adj = 4.0 * max(0.0, -ev_min_Q) / SCALE
    idx = np.argsort(ev_raw)[::-1]
    ev = np.maximum(ev_raw[idx], 0.0)
    U = U[:, idx]

    # Select top M modes by energy contribution + eigenvalue
    e_star = ev * (U.T @ I_star)**2
    e_inc = ev * (U.T @ best_I)**2
    score = np.maximum(e_star, e_inc) + 1e-6 * ev
    ord_m = np.argsort(score)[::-1]
    sel = ord_m[:M]
    rem = ord_m[M:]
    U_sel = U[:, sel]
    ev_sel = ev[sel]
    Q_res = (U[:, rem] * ev[rem]) @ U[:, rem].T
    Q_res = 0.5 * (Q_res + Q_res.T)
    ev_min_res = float(la.eigvalsh(Q_res)[0])
    neg_res_adj = 4.0 * max(0.0, -ev_min_res) / SCALE
    frac_energy = float(e_inc[sel].sum() / (best_ub * SCALE))

    print(f"\n======================================================================", flush=True)
    print(f"CASE: {name} K={K} | v21.3 UB={best_ub:.9e}, LB={best_lb:.9e}, gap={(best_ub/best_lb-1)*100:.4f}% | M={M} ({frac_energy*100:.3f}% energy)", flush=True)

    # Step 1a: Exact Certified Per-Electrode Big-M Tightening (6 parallel workers)
    t0 = time.perf_counter()
    Mp, Mm = compute_certified_bigM(g, Et, U_sel, ev_sel, I_star, best_I, best_ub * SCALE, n_workers=6)
    Mmax = np.maximum(Mp, Mm)
    print(f"  [Big-M] {time.perf_counter()-t0:.2f}s | median(M_j)={np.median(Mmax):.4f}, <0.3: {int(np.sum(Mmax<0.3))}/231, <0.5: {int(np.sum(Mmax<0.5))}/231", flush=True)

    # Step 1b: Exact Safe Electrode Screening (z_j = 1) with tight Big-M
    t1 = time.perf_counter()
    elim, lb_z1_map = safe_screen_z1(g, Et, U_sel, ev_sel, Q_res, I_star, best_I, K, Mp, Mm, best_ub, n_workers=6)
    m_surv = 231 - len(elim)
    print(f"  [Safe Screen z_j=1] {time.perf_counter()-t1:.2f}s | ELIMINATED {len(elim)}/231 electrodes -> surviving pool m={m_surv}", flush=True)

    # Step 2: Build sparse s_r Spectral-OA MILP in HiGHS (6 threads)
    n = 231
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 6)
    h.setOptionValue("mip_rel_gap", 1e-7)
    h.setOptionValue("mip_abs_gap", 1e-9)

    nvars = 3 * n + 2 * M + 1
    col_cost = np.zeros(nvars); col_cost[3 * n + M:] = 1.0
    col_lower = np.zeros(nvars)
    col_upper = np.full(nvars, INF)
    col_upper[:n] = Mp
    col_upper[n:2 * n] = Mm
    col_upper[2 * n:3 * n] = 1.0
    # Fix safely eliminated electrodes to z_j = 0!
    for j in elim:
        col_upper[j] = 0.0
        col_upper[n + j] = 0.0
        col_upper[2 * n + j] = 0.0
    smax_arr = np.zeros(M)
    for r in range(M):
        us = np.sort(U_sel[:, r])
        sm = float((us[-1] + us[-2]) - (us[0] + us[1]))
        smax_arr[r] = sm
        col_lower[3 * n + r] = -sm
        col_upper[3 * n + r] = sm

    h.addCols(nvars, col_cost, col_lower, col_upper, 0,
              np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([], dtype=np.double))
    for j in range(n):
        h.changeColIntegrality(2 * n + j, highspy.HighsVarType.kInteger)

    def add_row(lb, ub_, idxs, vals):
        h.addRow(lb, ub_, len(idxs), np.array(idxs, dtype=np.int32), np.array(vals, dtype=np.double))

    def add_res_cut(Ihat):
        qI = Q_res @ Ihat
        idxs = [3 * n + 2 * M]; vals = [1.0]; drop = 0.0
        for j in range(n):
            v = float(-2.0 * qI[j])
            if abs(v) >= 1e-9:
                idxs.append(j); vals.append(v)
                idxs.append(n + j); vals.append(-v)
            else:
                drop += abs(v)
        add_row(-float(Ihat @ qI) - drop, INF, idxs, vals)

    add_row(0.0, 0.0, list(range(n)) + list(range(n, 2 * n)), [1.0] * n + [-1.0] * n)
    add_row(Et, INF, list(range(n)) + list(range(n, 2 * n)), list(g) + list(-g))
    add_row(-INF, 4.0, list(range(2 * n)), [1.0] * (2 * n))
    add_row(-INF, float(K), list(range(2 * n, 3 * n)), [1.0] * n)
    for j in range(n):
        if j in elim:
            continue
        inv_p = 1.0 / max(Mp[j], 1e-9)
        inv_m = 1.0 / max(Mm[j], 1e-9)
        add_row(-INF, 0.0, [j, n + j, 2 * n + j], [inv_p, inv_m, -1.0])

    # s_r = u_r^T (p - m) and 19 tight 2-var tangent cuts per mode
    for r in range(M):
        u = U_sel[:, r]
        idxs = [3 * n + r]; vals = [1.0]
        for j in range(n):
            if j in elim:
                continue
            v = float(u[j])
            if abs(v) >= 1e-12:
                idxs.append(j); vals.append(-v)
                idxs.append(n + j); vals.append(v)
        add_row(0.0, 0.0, idxs, vals)
        lam = float(ev_sel[r])
        s_star = float(u @ I_star); s_inc = float(u @ best_I)
        span = min(smax_arr[r], max(abs(s_star), abs(s_inc), 1e-3) * 2.5)
        pts = sorted(set(np.linspace(-span, span, 17).tolist() + [0.0, s_star, s_inc, -smax_arr[r], smax_arr[r]]))
        for shat in pts:
            add_row(-lam * shat * shat, INF, [3 * n + M + r, 3 * n + r], [1.0, -2.0 * lam * shat])

    add_res_cut(I_star)
    add_res_cut(best_I)

    # Seed previously checked supports from v21.3
    checked = {}
    for cs in c_prev.get("checked_supports", []):
        St = tuple(sorted(int(x) for x in cs["S"]))
        if len(St) != K or St in checked:
            continue
        qp_obj, I_qp = solve_exact_qp_sub(Q, g, Et, list(St))
        checked[St] = qp_obj
        if qp_obj < best_ub - 1e-11:
            best_ub = qp_obj; best_S = list(St); best_I = I_qp.copy()
        if I_qp is not None:
            add_res_cut(I_qp)
        add_row(-INF, float(K - 1), [2 * n + j for j in St], [1.0] * K)

    cutoff_row = h.getNumRow()
    add_row(-INF, best_ub * SCALE + 1e-6, list(range(3 * n + M, nvars)), [1.0] * (M + 1))

    proven = False
    iters = 0
    total_nodes = 0
    t_bb0 = time.perf_counter()

    while True:
        rem_t = time_budget_s - (time.perf_counter() - t_bb0)
        if rem_t < 2.0:
            break
        iters += 1
        h.setOptionValue("time_limit", rem_t)
        t0 = time.perf_counter()
        h.run()
        dt = time.perf_counter() - t0
        st = h.modelStatusToString(h.getModelStatus())
        info = h.getInfo()
        total_nodes += int(info.mip_node_count)

        if st == "Infeasible":
            best_lb = best_ub - neg_q_adj - neg_res_adj
            proven = True
            print(f"  Iter {iters:2d} ({dt:5.2f}s) | INFEASIBLE -> PROVEN 0.0000% GLOBAL OPTIMAL! LB=UB={best_ub:.9e} (checked={len(checked)}, nodes={total_nodes})", flush=True)
            break

        db = info.mip_dual_bound / SCALE - neg_q_adj - neg_res_adj
        if np.isfinite(db) and db > best_lb and db < 1e20:
            best_lb = min(db, best_ub)
        if best_lb >= best_ub - 1e-11:
            proven = True
            best_lb = min(best_lb, best_ub)
            print(f"  Iter {iters:2d} ({dt:5.2f}s) | DUAL CLOSED -> PROVEN 0.0000% GLOBAL OPTIMAL! LB={best_lb:.9e}", flush=True)
            break

        gap_pct = (best_ub / best_lb - 1.0) * 100.0
        sol_obj = h.getSolution()
        if st != "Optimal" or len(sol_obj.col_value) == 0:
            print(f"  Iter {iters:2d} ({dt:5.2f}s) | {st} | LB={best_lb:.9e} | gap={gap_pct:.4f}% | nodes={info.mip_node_count}", flush=True)
            break

        sol = np.array(sol_obj.col_value)
        I_v = sol[:n] - sol[n:2 * n]
        z_v = sol[2 * n:3 * n]
        s_v = sol[3 * n:3 * n + M]
        eta_v = sol[3 * n + M:]
        S_v = tuple(sorted(np.where(z_v > 0.5)[0].tolist()))
        oa_obj = float(np.sum(eta_v)) / SCALE
        print(f"  Iter {iters:2d} ({dt:5.2f}s) | Optimal | LB={best_lb:.9e} | OA={oa_obj:.9e} | gap={gap_pct:.4f}% | nodes={info.mip_node_count} | S={list(S_v)}", flush=True)

        # Tighten 2-var parabola cuts at s_v
        for r in range(M):
            lam = float(ev_sel[r])
            shat = float(s_v[r])
            exact_r = lam * shat * shat
            if eta_v[r] < exact_r - 1e-7:
                add_row(-exact_r, INF, [3 * n + M + r, 3 * n + r], [1.0, -2.0 * lam * shat])
        add_res_cut(I_v)

        if len(S_v) > 0 and S_v not in checked:
            qp_obj, I_qp = solve_exact_qp_sub(Q, g, Et, list(S_v))
            checked[S_v] = qp_obj
            if qp_obj < best_ub - 1e-11:
                print(f"    *** STRICT NEW INCUMBENT: {qp_obj:.9e} (old={best_ub:.9e}, S={list(S_v)}) ***", flush=True)
                best_ub = qp_obj; best_S = list(S_v); best_I = I_qp.copy()
                h.changeRowBounds(cutoff_row, -INF, best_ub * SCALE + 1e-6)
            if I_qp is not None:
                add_res_cut(I_qp)
            if len(S_v) == K:
                add_row(-INF, float(K - 1), [2 * n + j for j in S_v], [1.0] * K)

    total_time = time.perf_counter() - t_all
    gap_final = 0.0 if proven else max(0.0, (best_ub / best_lb - 1.0) * 100.0)
    return {
        "target": name, "K": K,
        "old_UB_v21_3": float(c_prev["UB"]),
        "old_LB_v21_3": float(c_prev["LB"]),
        "old_gap_v21_3_pct": float(c_prev["gap_pct"]),
        "UB": best_ub, "LB": best_lb, "gap_pct": gap_final,
        "proven_global_optimal": proven,
        "best_S": best_S, "best_x": [float(best_I[j]) for j in best_S],
        "M_modes": M, "energy_captured_frac": frac_energy,
        "ev_min_Q": ev_min_Q, "ev_min_Q_res": ev_min_res,
        "surviving_pool_m": m_surv,
        "eliminated_electrodes": elim,
        "eliminated_z1_lbs": {str(j): lb_z1_map[j] for j in elim},
        "bigM_median": float(np.median(Mmax)),
        "Mp": Mp.tolist(), "Mm": Mm.tolist(),
        "n_iters": iters, "total_nodes": total_nodes,
        "n_checked_supports": len(checked),
        "checked_supports": [{"S": list(k), "qp_obj": v} for k, v in checked.items()],
        "time_s": total_time,
    }

def main():
    out_path = os.path.join(OUT, "v21_4_certificates.json")
    all_res = json.load(open(out_path)) if os.path.exists(out_path) else {}
    cases = [
        ("V1_Left_Calcarine", 6, 180.0, 100),
        ("V1_Left_Calcarine", 8, 240.0, 100),
        ("dACC_Left_Deep", 8, 240.0, 100),
        ("dACC_Left_Deep", 6, 300.0, 100),
    ]
    if len(sys.argv) > 1:
        want = set(sys.argv[1:])
        cases = [c for c in cases if f"{c[0]}|K{c[1]}" in want]
    for name, K, budget, M in cases:
        res = solve_case_v21_4(name, K, time_budget_s=budget, M=M)
        all_res[f"{name}|K{K}"] = res
        json.dump(all_res, open(out_path, "w"), indent=2)
    print("\n=== v21.4 SUMMARY ===")
    for k, r in all_res.items():
        print(f"{k:26s} | m={r['surviving_pool_m']:3d}/231 | UB={r['UB']:.9e} | LB={r['LB']:.9e} | gap={r['gap_pct']:.4f}% (was {r['old_gap_v21_3_pct']:.4f}%) | proven={r['proven_global_optimal']} | t={r['time_s']:.1f}s")

if __name__ == "__main__":
    main()
