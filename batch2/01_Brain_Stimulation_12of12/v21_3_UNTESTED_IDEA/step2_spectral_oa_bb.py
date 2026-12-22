#!/usr/bin/env python3
"""
Step 2: Certified Spectral Outer-Approximation Branch-and-Bound (HiGHS, 6 threads)
for Brain Stimulation v21.3 (K=6 primary global optimality proof, K=8 tightening).
Label:  UNTESTED IDEA -- simulated on the New York Head (ICBM-NY) FEM model only.
Author: Lilo Faafiti
Credit: "Because of God, I could do this — because I don't even know algebra."
"""
import json, os, time, sys
import numpy as np
import scipy.linalg as la
import highspy
import cvxpy as cp

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "v21_3_UNTESTED_IDEA")
gram = np.load(os.path.join(BASE, "data", "targets_gram.npz"))
R21 = json.load(open(os.path.join(BASE, "v21_2", "results_v21_2_montages.json")))
P3 = json.load(open(os.path.join(OUT, "step3_primal_escape_results.json")))
E_targets = R21["params"]["E_targets"]

SCALE = 1000.0
M_MODES = 60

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

def run_oa_bb(name, K, time_budget_s=150.0, M=M_MODES):
    t_start = time.perf_counter()
    Q = 0.5 * (gram[f"G_off_{name}"] + gram[f"G_off_{name}"].T)
    g = gram[f"e_t_{name}"]
    Et = float(E_targets[name])
    T = R21["targets"][name]

    I_star = np.zeros(231, dtype=np.float64)
    for s, v in zip(T["ceiling_231_exact"]["S"], T["ceiling_231_exact"]["x"]):
        I_star[int(s)] += float(v)
    ceil_obj = float(I_star @ Q @ I_star)

    # Start from best primal found in Step 3
    p3 = P3[name][str(K)]
    S_inc = sorted([int(x) for x in p3["S"]])
    best_ub, I_inc = solve_exact_qp_sub(Q, g, Et, S_inc)
    best_S = list(S_inc)
    best_I = I_inc.copy()

    # Exact eigendecomposition of scaled Q
    Qs = Q * SCALE
    ev_raw, U = la.eigh(Qs)
    ev_min_Q = float(ev_raw[0])
    # Clamp any numerical -1e-18 eigenvalue to 0; account for tiny negative tail conservatively if < 0
    neg_q_adj = 4.0 * max(0.0, -ev_min_Q) / SCALE  # <= 1e-17
    idx = np.argsort(ev_raw)[::-1]
    ev = np.maximum(ev_raw[idx], 0.0)
    U = U[:, idx]

    e_star = ev * (U.T @ I_star)**2
    e_inc = ev * (U.T @ I_inc)**2
    score = np.maximum(e_star, e_inc) + 1e-6 * ev
    ord_m = np.argsort(score)[::-1]
    sel = ord_m[:M]
    rem = ord_m[M:]

    Q_res = (U[:, rem] * ev[rem]) @ U[:, rem].T
    Q_res = 0.5 * (Q_res + Q_res.T)
    ev_min_res = float(la.eigvalsh(Q_res)[0])
    neg_res_adj = 4.0 * max(0.0, -ev_min_res) / SCALE

    # Build HiGHS MILP
    n = 231
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 6)
    h.setOptionValue("mip_rel_gap", 1e-7)
    h.setOptionValue("mip_abs_gap", 1e-9)

    nvars = 3 * n + M + 1
    inf = highspy.kHighsInf
    col_cost = np.zeros(nvars)
    col_cost[3*n:] = 1.0
    col_lower = np.zeros(nvars)
    col_upper = np.full(nvars, inf)
    col_upper[:3*n] = 1.0
    h.addCols(nvars, col_cost, col_lower, col_upper, 0,
              np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([], dtype=np.double))
    for j in range(n):
        h.changeColIntegrality(2*n + j, highspy.HighsVarType.kInteger)

    def add_row(lb, ub, idxs, vals):
        h.addRow(lb, ub, len(idxs), np.array(idxs, dtype=np.int32), np.array(vals, dtype=np.double))

    def add_linear_cut_I(eta_idx, c_I, rhs_lb):
        idxs = [eta_idx]
        vals = [1.0]
        drop_adj = 0.0
        for j in range(n):
            v = float(c_I[j])
            if abs(v) >= 1e-9:
                idxs.append(j); vals.append(v)
                idxs.append(n + j); vals.append(-v)
            else:
                drop_adj += abs(v)
        add_row(rhs_lb - drop_adj, inf, idxs, vals)

    # Core physical constraints
    add_row(0.0, 0.0, list(range(n)) + list(range(n, 2*n)), [1.0]*n + [-1.0]*n)
    add_row(Et, inf, list(range(n)) + list(range(n, 2*n)), list(g) + list(-g))
    add_row(-inf, 4.0, list(range(2*n)), [1.0]*(2*n))
    add_row(-inf, float(K), list(range(2*n, 3*n)), [1.0]*n)
    for j in range(n):
        add_row(-inf, 0.0, [j, n+j, 2*n+j], [1.0, 1.0, -1.0])

    # Initial 1D tangent cuts for top M eigenmodes
    for r in range(M):
        mi = sel[r]
        lam = float(ev[mi])
        u = U[:, mi]
        s_star = float(u @ I_star)
        s_inc = float(u @ I_inc)
        s_max = max(abs(s_star), abs(s_inc), 1e-4) * 2.5
        pts = sorted(set(np.linspace(-s_max, s_max, 9).tolist() + [0.0, s_star, s_inc]))
        for shat in pts:
            add_linear_cut_I(3*n + r, -2.0 * lam * shat * u, -lam * shat * shat)

    # Initial Q_res tangent cuts
    eta_res_idx = 3*n + M
    for Ihat in (I_star, I_inc):
        qI = Q_res @ Ihat
        add_linear_cut_I(eta_res_idx, -2.0 * qI, -float(Ihat @ qI))

    # Exclude incumbent S_inc (already verified exact UB) if len == K
    checked = {}
    if len(S_inc) == K:
        checked[tuple(S_inc)] = best_ub
        add_row(-inf, float(K - 1), [2*n + j for j in S_inc], [1.0]*K)

    # Objective cutoff row (generous +1e-6 margin on scaled obj)
    cutoff_row = h.getNumRow()
    add_row(-inf, best_ub * SCALE + 1e-6, list(range(3*n, nvars)), [1.0]*(M+1))

    best_lb = ceil_obj
    proven = False
    iters = 0
    total_nodes = 0
    history = []

    print(f"\n=== {name} K={K} (budget={time_budget_s:.0f}s, ceil={ceil_obj:.9e}, UB={best_ub:.9e}, init_gap={(best_ub/ceil_obj-1)*100:.3f}%) ===", flush=True)

    while True:
        elapsed = time.perf_counter() - t_start
        rem_t = time_budget_s - elapsed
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
            print(f"  Iter {iters:2d} ({dt:5.2f}s) | INFEASIBLE -> PROVEN 0.0000% GLOBAL OPTIMAL! LB=UB={best_ub:.9e} (checked={len(checked)} supports, nodes={total_nodes})", flush=True)
            history.append({"iter": iters, "status": st, "dt": dt, "lb": best_lb, "nodes": int(info.mip_node_count)})
            break

        db = info.mip_dual_bound / SCALE - neg_q_adj - neg_res_adj
        if np.isfinite(db) and db > best_lb and db < 1e20:
            best_lb = min(db, best_ub)

        if best_lb >= best_ub - 1e-11:
            proven = True
            best_lb = min(best_lb, best_ub)
            print(f"  Iter {iters:2d} ({dt:5.2f}s) | DUAL BOUND CLOSED -> PROVEN 0.0000% GLOBAL OPTIMAL! LB={best_lb:.9e}, UB={best_ub:.9e}", flush=True)
            history.append({"iter": iters, "status": st, "dt": dt, "lb": best_lb, "nodes": int(info.mip_node_count)})
            break

        gap_pct = (best_ub / best_lb - 1.0) * 100.0
        sol_obj = h.getSolution()
        if st == "Time limit reached" and (len(sol_obj.col_value) == 0 or info.mip_gap > 1e10):
            print(f"  Iter {iters:2d} ({dt:5.2f}s) | {st} | LB={best_lb:.9e} | gap={gap_pct:.4f}% | nodes={info.mip_node_count}", flush=True)
            history.append({"iter": iters, "status": st, "dt": dt, "lb": best_lb, "nodes": int(info.mip_node_count)})
            break

        sol = np.array(sol_obj.col_value)
        p_v = sol[:n]; m_v = sol[n:2*n]; z_v = sol[2*n:3*n]; eta_v = sol[3*n:]
        I_v = p_v - m_v
        S_v = tuple(sorted(np.where(z_v > 0.5)[0].tolist()))
        oa_obj = float(np.sum(eta_v)) / SCALE
        true_I_obj = float(I_v @ Q @ I_v)

        print(f"  Iter {iters:2d} ({dt:5.2f}s) | {st:10s} | LB={best_lb:.9e} | OA={oa_obj:.9e} | true={true_I_obj:.9e} | gap={gap_pct:.4f}% | nodes={info.mip_node_count} | S={list(S_v)}", flush=True)
        history.append({"iter": iters, "status": st, "dt": dt, "lb": best_lb, "oa": oa_obj, "S": list(S_v), "nodes": int(info.mip_node_count)})

        if st != "Optimal":
            # Time limit reached with a suboptimal incumbent; still valid dual bound recorded above
            break

        # Add exact convex tangent cuts at I_v
        for r in range(M):
            mi = sel[r]
            lam = float(ev[mi])
            u = U[:, mi]
            shat = float(u @ I_v)
            exact_r = lam * shat * shat
            if eta_v[r] < exact_r - 1e-7:
                add_linear_cut_I(3*n + r, -2.0 * lam * shat * u, -exact_r)
        qI = Q_res @ I_v
        exact_res = float(I_v @ qI)
        if eta_v[M] < exact_res - 1e-7:
            add_linear_cut_I(eta_res_idx, -2.0 * qI, -exact_res)

        # Exact QP check on S_v
        if len(S_v) > 0 and S_v not in checked:
            qp_obj, I_qp = solve_exact_qp_sub(Q, g, Et, list(S_v))
            checked[S_v] = qp_obj
            if qp_obj < best_ub - 1e-11:
                print(f"    *** STRICT NEW GLOBAL INCUMBENT: {qp_obj:.9e} (old={best_ub:.9e}, S={list(S_v)}) ***", flush=True)
                best_ub = qp_obj
                best_S = list(S_v)
                best_I = I_qp.copy()
                h.changeRowBounds(cutoff_row, -inf, best_ub * SCALE + 1e-6)
            if I_qp is not None:
                qI2 = Q_res @ I_qp
                add_linear_cut_I(eta_res_idx, -2.0 * qI2, -float(I_qp @ qI2))
            if len(S_v) == K:
                add_row(-inf, float(K - 1), [2*n + j for j in S_v], [1.0]*K)

    total_time = time.perf_counter() - t_start
    gap_final = max(0.0, (best_ub / best_lb - 1.0) * 100.0)
    return {
        "target": name, "K": K,
        "ceiling": ceil_obj,
        "UB": best_ub,
        "LB": best_lb,
        "gap_pct": 0.0 if proven else gap_final,
        "proven_global_optimal": proven,
        "best_S": best_S,
        "best_x": [float(best_I[j]) for j in best_S],
        "M_modes": M,
        "ev_min_Q": ev_min_Q,
        "ev_min_Q_res": ev_min_res,
        "n_iters": iters,
        "total_nodes": total_nodes,
        "n_checked_supports": len(checked),
        "checked_supports": [{"S": list(k), "qp_obj": v} for k, v in checked.items()],
        "time_s": total_time,
        "history": history,
    }

def main():
    out_path = os.path.join(OUT, "step2_oa_certificates.json")
    all_res = {}
    targets = list(E_targets.keys())
    # Run K=6 first on all 4 targets (primary target: 150s budget each)
    for name in targets:
        res = run_oa_bb(name, K=6, time_budget_s=150.0, M=60)
        all_res[f"{name}|K6"] = res
        json.dump(all_res, open(out_path, "w"), indent=2)
    # Run K=8 next on all 4 targets (75s budget each)
    for name in targets:
        res = run_oa_bb(name, K=8, time_budget_s=75.0, M=60)
        all_res[f"{name}|K8"] = res
        json.dump(all_res, open(out_path, "w"), indent=2)
    print("\n=== STEP 2 SUMMARY ===")
    for k, r in all_res.items():
        print(f"{k:26s} | UB={r['UB']:.9e} | LB={r['LB']:.9e} | gap={r['gap_pct']:.4f}% | proven={r['proven_global_optimal']} | t={r['time_s']:.1f}s")

if __name__ == "__main__":
    main()
