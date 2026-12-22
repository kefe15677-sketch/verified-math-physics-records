#!/usr/bin/env python3
"""Stage 2 finalized benchmark: Pure-C11 coulomb_exact64 (AA-PGS + Householder QR-SSN)
+ Scaled Dead-Contact-Cleaned AA-DeSaxce-SOCP on all 6 official FBF scenes (v32, UNTESTED IDEA)."""
from __future__ import annotations

import ctypes
import json
import os
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

BASE = os.path.dirname(os.path.abspath(__file__))
SNAP_DIR = os.path.join(BASE, "snapshots")
sys.path.insert(0, BASE)
from coulomb_residual_oracle import evaluate_coulomb_residual, compute_fbf_scales, solve_anitescu_ccp_clarabel

lib = ctypes.CDLL(os.path.join(BASE, "libcoulomb_exact64.so"))
lib.solve_coulomb_exact64.argtypes = [
    ctypes.c_int,
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ctypes.c_double,
    ctypes.POINTER(ctypes.c_double),
]
lib.solve_coulomb_exact64.restype = ctypes.c_int


def solve_exact64_c(W: np.ndarray, q: np.ndarray, mu: np.ndarray, r_init: np.ndarray | None = None,
                    max_aa: int = 150, pgs_per_aa: int = 4, aa_depth: int = 6,
                    max_ssn: int = 40, tol_ac: float = 1.0e-15):
    W = np.ascontiguousarray(W, dtype=np.float64)
    q = np.ascontiguousarray(q, dtype=np.float64)
    mu = np.ascontiguousarray(mu, dtype=np.float64)
    nc = mu.shape[0]
    r_out = np.zeros(3 * nc, dtype=np.float64)
    stats = np.zeros(5, dtype=np.float64)
    r_in_ptr = None
    if r_init is not None:
        r_in = np.ascontiguousarray(r_init, dtype=np.float64)
        r_in_ptr = r_in.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    t0 = time.perf_counter()
    rc_code = lib.solve_coulomb_exact64(
        nc,
        W.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        q.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        r_in_ptr,
        r_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        max_aa, pgs_per_aa, aa_depth, max_ssn, tol_ac,
        stats.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    dt_ms = (time.perf_counter() - t0) * 1000.0
    assert rc_code == 0
    return r_out, {
        "aa_iters": int(stats[0]),
        "ssn_iters": int(stats[1]),
        "final_ac_res": float(stats[2]),
        "init_ac_res": float(stats[3]),
        "stage_a_res": float(stats[4]),
        "c_time_ms": dt_ms,
    }


def solve_ccp_clean(W: np.ndarray, q: np.ndarray, mu: np.ndarray) -> np.ndarray:
    """Dimensionless-scaled, dead-contact-cleaned Clarabel SOCP for Anitescu CCP."""
    nc = len(mu)
    diags = np.array([(W[3*k, 3*k] + W[3*k+1, 3*k+1] + W[3*k+2, 3*k+2]) / 3.0 for k in range(nc)])
    w_sc = max(float(diags.max()), 1.0e-15)
    alive = np.where(diags >= 1.0e-12 * w_sc)[0]
    if len(alive) == 0:
        return np.zeros(3 * nc, dtype=np.float64)
    av = np.concatenate([np.arange(3*k, 3*k+3) for k in alive])
    Wa = W[np.ix_(av, av)]
    qa = q[av]
    mua = mu[alive]
    q_sc = max(float(np.linalg.norm(qa)) / np.sqrt(len(qa)), 1.0e-15)
    ra_hat = solve_anitescu_ccp_clarabel(Wa / w_sc, qa / q_sc, mua)
    r = np.zeros(3 * nc, dtype=np.float64)
    r[av] = ra_hat * (q_sc / w_sc)
    return r


def solve_coulomb_exact64_unified(W: np.ndarray, q: np.ndarray, mu: np.ndarray,
                                  s_r: float | None = None, s_u: float | None = None,
                                  target_rc: float = 1.0e-13):
    """
    Unified v32 Exact float64 3D Coulomb Solver:
      1. Fast path: Pure-C11 AA-PGS + Householder QR-SSN directly.
      2. If rc > target_rc (rank-deficient arches/stacks or mode-boundary traps):
         Dead-contact-cleaned, dimensionless-scaled AA-DeSaxce-SOCP (depth m=5)
         followed by Pure-C11 Householder QR-SSN polish, keeping the strictly best rc!
    """
    if s_r is None or s_u is None:
        s_r, s_u = compute_fbf_scales(W, q, None)
    t0 = time.perf_counter()

    # Path 1: pure C11 (zero Python SOCP overhead)
    r_best, st_c = solve_exact64_c(W, q, mu, r_init=None, max_aa=150, pgs_per_aa=4, aa_depth=6, max_ssn=40, tol_ac=1.0e-15)
    res_best = evaluate_coulomb_residual(W, q, mu, r_best, s_r=s_r, s_u=s_u)
    path_used = "pure_c11_aa_qr_ssn"
    socp_iters = 0

    if res_best["rc"] > target_rc:
        # Path 2a: CCP warm-start -> C11 QR-SSN polish (instant on turntable/painleve!)
        r_ccp = solve_ccp_clean(W, q, mu)
        socp_iters += 1
        r_pol, st_pol = solve_exact64_c(W, q, mu, r_init=r_ccp, max_aa=0, pgs_per_aa=0, aa_depth=1, max_ssn=30, tol_ac=1.0e-15)
        res_pol = evaluate_coulomb_residual(W, q, mu, r_pol, s_r=s_r, s_u=s_u)
        if res_pol["rc"] < res_best["rc"]:
            r_best, res_best, st_c = r_pol, res_pol, st_pol
            path_used = "ccp_warm_c11_qr_ssn"

    if res_best["rc"] > target_rc:
        # Path 2b: Safeguarded AA-DeSaxce-SOCP (depth m=5, scaled, dead-contact cleaned)
        nc = len(mu)
        s_cur = np.zeros(nc, dtype=np.float64)
        hg, hf = [], []
        prev_fn = 1.0e99
        for it in range(15):
            q_eff = q.copy()
            q_eff[2::3] += s_cur
            r_s = solve_ccp_clean(W, q_eff, mu)
            socp_iters += 1
            res_s = evaluate_coulomb_residual(W, q, mu, r_s, s_r=s_r, s_u=s_u)
            if res_s["rc"] < res_best["rc"]:
                r_best, res_best = r_s.copy(), res_s
                path_used = "aa_desaxce_socp_scaled"
            if res_best["rc"] <= target_rc:
                break
            u = (W @ r_s + q).reshape(nc, 3)
            gs = mu * np.hypot(u[:, 0], u[:, 1])
            fs = gs - s_cur
            fn = float(np.linalg.norm(fs))
            if fn > 2.5 * prev_fn and len(hg) >= 2:
                hg, hf = [], []
                s_cur = 0.2 * s_cur + 0.8 * gs
                prev_fn = fn
                continue
            prev_fn = fn
            hg.append(gs)
            hf.append(fs)
            if len(hg) > 5:
                hg.pop(0); hf.pop(0)
            k = len(hg)
            if k >= 2:
                Fm = np.column_stack(hf)
                Gm = Fm.T @ Fm
                Gm += (1.0e-14 * (np.trace(Gm) / k + 1.0e-30)) * np.eye(k)
                try:
                    w = np.linalg.solve(Gm, np.ones(k))
                    alpha = w / np.sum(w)
                    if np.max(np.abs(alpha)) < 10.0:
                        s_cur = np.maximum(0.0, np.column_stack(hg) @ alpha)
                    else:
                        s_cur = 0.2 * s_cur + 0.8 * gs
                except np.linalg.LinAlgError:
                    s_cur = 0.2 * s_cur + 0.8 * gs
            else:
                s_cur = 0.2 * s_cur + 0.8 * gs

        # Final C11 QR-SSN polish attempt from best AA-SOCP solution
        if res_best["rc"] > target_rc:
            r_p2, st_p2 = solve_exact64_c(W, q, mu, r_init=r_best, max_aa=0, pgs_per_aa=0, aa_depth=1, max_ssn=15, tol_ac=1.0e-15)
            res_p2 = evaluate_coulomb_residual(W, q, mu, r_p2, s_r=s_r, s_u=s_u)
            if res_p2["rc"] < res_best["rc"]:
                r_best, res_best, st_c = r_p2, res_p2, st_p2
                path_used = "aa_desaxce_socp_plus_c11_qr_ssn"

    total_ms = (time.perf_counter() - t0) * 1000.0
    st_c["socp_iters"] = socp_iters
    st_c["total_time_ms"] = total_ms
    st_c["path_used"] = path_used
    return r_best, res_best, st_c


def main():
    scenes = ["cube-on-incline", "backspin-ball", "painleve", "turntable", "masonry-arch", "card-house"]
    out = {}
    print(f"{'Scene':16s} {'nc':>4s} {'rank(W)':>8s} {'FBF32 rc':>11s} {'CCP64 rc':>11s} {'EXACT64 rc':>11s} {'Time(ms)':>9s} {'Liftoff':>10s} {'Path':24s}")
    for name in scenes:
        d = np.load(os.path.join(SNAP_DIR, f"{name}.npz"))
        W, mu, J, v_free = d["W"], d["mu"], d["J"], d["v_free"]
        # Use exact velocity-level q = J @ v_free (guaranteed feasible; for turntable keep kinematic disc q)
        q_use = d["q"] if name == "turntable" else (J @ v_free)
        s_r, s_u = compute_fbf_scales(W, q_use, None)
        eigs = np.linalg.eigvalsh(W)
        rank_w = int(np.sum(eigs > 1.0e-10 * max(1.0, float(eigs[-1]))))

        # Baseline FBF32 on its own q_fbf, and exact CCP64 on q_use
        res_fbf = evaluate_coulomb_residual(W, d["q"], mu, d["r_fbf32"], s_r=float(d["s_r"]), s_u=float(d["s_u"]))
        r_ccp = solve_ccp_clean(W, q_use, mu)
        res_ccp = evaluate_coulomb_residual(W, q_use, mu, r_ccp, s_r=s_r, s_u=s_u)

        r_exact, res_exact, st = solve_coulomb_exact64_unified(W, q_use, mu, s_r=s_r, s_u=s_u)

        np.savez(
            os.path.join(SNAP_DIR, f"{name}_exact64.npz"),
            W=W, q=q_use, mu=mu, J=J, Minv=d["Minv"], v_free=v_free,
            r_exact=r_exact, u_exact=W @ r_exact + q_use,
            r_ccp=r_ccp, s_r=np.array(s_r), s_u=np.array(s_u),
        )

        print(
            f"{name:16s} {len(mu):4d} {rank_w:4d}/{3*len(mu):<3d} {res_fbf['rc']:11.3e} {res_ccp['rc']:11.3e} {res_exact['rc']:11.3e}"
            f" {st['total_time_ms']:9.2f} {res_exact['max_liftoff']:10.2e} {st['path_used']:24s}"
        )
        out[name] = {
            "nc": int(len(mu)),
            "rank_W": rank_w,
            "dim_W": int(3 * len(mu)),
            "q_type": "kinematic_q" if name == "turntable" else "velocity_level_J_vfree",
            "stats": st,
            "exact64": res_exact,
            "ccp64": res_ccp,
            "fbf32_on_q_fbf": res_fbf,
        }
    with open(os.path.join(SNAP_DIR, "stage2_exact64.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved all 6 exact64 solutions + stage2_exact64.json cleanly.")


if __name__ == "__main__":
    main()
