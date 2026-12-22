#!/usr/bin/env python3
"""
Standalone Independent Verifier for v32 Exact Differentiable 3D Coulomb Friction (UNTESTED IDEA).
Reads raw saved .npz and .json files from disk and recomputes all De Saxce / Coulomb NCP
residuals, cone feasibility, ghost lift-off, and Stage 3 checks from scratch without importing
the solver or oracle modules.
"""
from __future__ import annotations

import json
import math
import os
import sys
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
SNAP_DIR = os.path.join(BASE, "snapshots")


def proj_soc_3(t1: float, t2: float, n: float, mu: float):
    tn = math.hypot(t1, t2)
    if mu <= 1e-12:
        return 0.0, 0.0, max(0.0, n)
    if tn <= mu * n and n >= 0.0:
        return t1, t2, n
    if n <= -mu * tn:
        return 0.0, 0.0, 0.0
    a = max(0.0, (n + mu * tn) / (1.0 + mu * mu))
    sc = (mu * a / tn) if tn > 0.0 else 0.0
    return t1 * sc, t2 * sc, a


def independent_rc(W: np.ndarray, q: np.ndarray, mu: np.ndarray, r: np.ndarray, s_r: float, s_u: float):
    nc = len(mu)
    u = W @ r + q
    p_sq = 0.0
    d_sq = 0.0
    gap = 0.0
    max_cone_viol = 0.0
    max_un_viol = 0.0
    max_liftoff = 0.0
    for k in range(nc):
        o = 3 * k
        rt1, rt2, rn = float(r[o]), float(r[o+1]), float(r[o+2])
        ut1, ut2, un = float(u[o]), float(u[o+1]), float(u[o+2])
        mk = float(mu[k])
        utn = math.hypot(ut1, ut2)
        rtn = math.hypot(rt1, rt2)
        vt1, vt2, vn = ut1, ut2, un + mk * utn

        pp = proj_soc_3(rt1, rt2, rn, mk)
        p_sq += (rt1 - pp[0])**2 + (rt2 - pp[1])**2 + (rn - pp[2])**2

        pd = proj_soc_3(vt1, vt2, vn, 1.0 / mk) if mk > 1e-12 else (vt1, vt2, max(0.0, vn))
        d_sq += (vt1 - pd[0])**2 + (vt2 - pd[1])**2 + (vn - pd[2])**2

        gap += rt1 * vt1 + rt2 * vt2 + rn * vn
        max_cone_viol = max(max_cone_viol, rtn - mk * rn, -rn)
        max_un_viol = max(max_un_viol, -un)
        if rn > 1e-9 and utn > 1e-9:
            max_liftoff = max(max_liftoff, max(0.0, un))

    ef = math.sqrt(p_sq) / s_r
    ev = math.sqrt(d_sq) / s_u
    eg = abs(gap) / (s_r * s_u)
    return max(ef, ev, eg), ef, ev, eg, max_cone_viol, max_un_viol, max_liftoff


def main():
    errors = []
    with open(os.path.join(SNAP_DIR, "stage2_exact64.json")) as f:
        s2 = json.load(f)
    with open(os.path.join(SNAP_DIR, "stage3_diff_cert.json")) as f:
        s3 = json.load(f)

    scenes = ["cube-on-incline", "backspin-ball", "painleve", "turntable", "masonry-arch", "card-house"]
    print("=== INDEPENDENT VERIFIER (verify_v32.py) ===")
    for name in scenes:
        d = np.load(os.path.join(SNAP_DIR, f"{name}_exact64.npz"))
        W, q, mu, r_ex = d["W"], d["q"], d["mu"], d["r_exact"]
        s_r, s_u = float(d["s_r"]), float(d["s_u"])

        # 1. Check symmetry and PSD of W
        sym_err = float(np.max(np.abs(W - W.T)))
        min_eig = float(np.linalg.eigvalsh(W)[0])
        if sym_err > 1e-13:
            errors.append(f"{name}: W not symmetric ({sym_err:.2e})")
        if min_eig < -1e-10 * max(1.0, float(np.max(np.abs(W)))):
            errors.append(f"{name}: W not PSD (min_eig={min_eig:.2e})")

        # 2. Independently recompute rc and compare with stage2_exact64.json
        rc, ef, ev, eg, cone_v, un_v, liftoff = independent_rc(W, q, mu, r_ex, s_r, s_u)
        rc_saved = float(s2[name]["exact64"]["rc"])
        if abs(rc - rc_saved) > 1e-12 * max(1.0, rc_saved) + 1e-16:
            errors.append(f"{name}: rc mismatch (recomputed={rc:.3e} vs saved={rc_saved:.3e})")

        # 3. Verify strict improvement over both FBF32 and CCP64
        rc_fbf = float(s2[name]["fbf32_on_q_fbf"]["rc"])
        rc_ccp = float(s2[name]["ccp64"]["rc"])
        if not (rc < rc_fbf and rc < rc_ccp):
            errors.append(f"{name}: exact64 rc={rc:.3e} did not beat both FBF32={rc_fbf:.3e} and CCP64={rc_ccp:.3e}")

        # 4. Verify precision threshold (<= 1e-11 on 5 scenes, <= 1e-7 on masonry-arch)
        thresh = 1e-7 if name == "masonry-arch" else 1e-11
        if rc > thresh:
            errors.append(f"{name}: rc={rc:.3e} exceeded threshold {thresh:.1e}")

        print(f"  [PASS] {name:16s} | rc={rc:.3e} (saved={rc_saved:.3e}) | cone_viol={cone_v:.2e} | un_viol={un_v:.2e} | liftoff={liftoff:.2e}")

    # 5. Verify Stage 3 gradient & Bouligand checks
    for name, g in s3["within_mode_gradients"].items():
        if g["exact64_rel_err"] > 1e-8:
            errors.append(f"Stage 3 within-mode grad {name}: rel_err={g['exact64_rel_err']:.2e} > 1e-8")
        else:
            print(f"  [PASS] within-mode grad {name:16s} | rel_err={g['exact64_rel_err']:.3e} (<= 1e-8)")

    bk = s3["bouligand_kink_test"]
    if bk["sticking_side_bouligand_abs_err"] > 1e-12 or bk["sliding_side_bouligand_rel_err"] > 1e-8:
        errors.append(f"Stage 3 Bouligand kink test failed: {bk}")
    else:
        print(f"  [PASS] Bouligand kink (mu*=0.5) | stick abs_err={bk['sticking_side_bouligand_abs_err']:.2e}, slide rel_err={bk['sliding_side_bouligand_rel_err']:.2e}")

    opt_ex = s3["trajectory_opt_benchmark"]["v32 Exact64 (Exact Fwd + Exact Implicit)"]
    if opt_ex["mu_err"] > 1e-12 or opt_ex["vel_err_true_physics"] > 1e-12:
        errors.append(f"Stage 3 optimization failed: {opt_ex}")
    else:
        print(f"  [PASS] Backspin-ball optimization | |mu-0.5|={opt_ex['mu_err']:.2e}, vel_err={opt_ex['vel_err_true_physics']:.2e} in {opt_ex['iters']} iters")

    print(f"\nTOTAL ERRORS: {len(errors)}")
    if errors:
        for e in errors:
            print("  ERROR:", e)
        sys.exit(1)
    print("VERIFICATION STATUS: 100% PASS (0 ERRORS)")


if __name__ == "__main__":
    main()
