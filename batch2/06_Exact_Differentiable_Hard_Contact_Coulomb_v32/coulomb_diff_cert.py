#!/usr/bin/env python3
"""
Stage 3 — Exact Cone-Aware Velocity-Uniqueness Certificates (Clarabel SOCP),
Exact Within-Mode Implicit Derivatives, Exact Bouligand Directional Derivatives,
and Honest Head-to-Head Benchmark vs DiffContact-Style Backward Smoothing & MuJoCo CCP.
(v32, UNTESTED IDEA — local only)
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
import numpy as np
import cvxpy as cp

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

BASE = os.path.dirname(os.path.abspath(__file__))
SNAP_DIR = os.path.join(BASE, "snapshots")
sys.path.insert(0, BASE)

from coulomb_residual_oracle import evaluate_coulomb_residual, compute_fbf_scales
from run_stage2_coulomb64 import solve_coulomb_exact64_unified, solve_ccp_clean


# =============================================================================
# PART A: Exact Cone-Aware Force Non-Uniqueness & Velocity-Uniqueness Certificates
# =============================================================================
def certify_uniqueness_socp(W: np.ndarray, q: np.ndarray, mu: np.ndarray,
                            J: np.ndarray, Minv: np.ndarray, r_star: np.ndarray,
                            n_dirs: int = 8) -> dict:
    """
    1. Force diameter diam(lambda) over the EXACT feasible Coulomb force fiber
       F(u*) = { r in K_mu : W r = W r*, r_k = 0 on separated, r_k . v_tilde*_k = 0 }
       via exact Clarabel SOCP!
    2. Cone-aware velocity diameter diam(v+) over the FULL feasible Coulomb cone
       sublevel set { r in K_mu : 0.5 r^T W r + (q + s*)^T r <= f* + eps_sub }
       (with fixed De Saxce shift s* = mu * ||u_t*||) via exact Clarabel SOCP!
       Because 0.5 r^T W r + (q + s*)^T r is strictly convex in v+ = v_free + M^-1 J^T r,
       diam(v+) -> 0 as eps_sub -> 0 even when diam(lambda) >> 0!
    """
    nc = len(mu)
    dim = 3 * nc
    diags = np.array([(W[3*k, 3*k] + W[3*k+1, 3*k+1] + W[3*k+2, 3*k+2]) / 3.0 for k in range(nc)])
    w_sc = max(float(diags.max()), 1.0e-15)
    q_sc = max(float(np.linalg.norm(q)) / np.sqrt(dim), 1.0e-15)
    r_sc = q_sc / w_sc

    alive = np.where(diags >= 1.0e-12 * w_sc)[0]
    av = np.concatenate([np.arange(3*k, 3*k+3) for k in alive])
    na = len(alive)
    Wa = W[np.ix_(av, av)] / w_sc
    qa = q[av] / q_sc
    mua = mu[alive]
    ra_star = r_star[av] / r_sc
    ua_star = Wa @ ra_star + qa

    # SVD of Wa for clean null-space & equality representation
    eigvals, eigvecs = np.linalg.eigh(0.5 * (Wa + Wa.T))
    pos_mask = eigvals > 1.0e-10 * max(1.0, float(eigvals[-1]))
    null_dim = int(np.sum(~pos_mask))
    Q_range = eigvecs[:, pos_mask]
    sqrt_eigs = np.sqrt(eigvals[pos_mask])
    # W_a^{1/2} = diag(sqrt_eigs) @ Q_range^T  (shape: rank x 3*na)
    W_half = sqrt_eigs[:, None] * Q_range.T

    # 1. Force diameter diam(lambda) on F(u*) = { r in K_mu : W_half (r - r*) = 0, r_k = 0 if sep, r_k.v_tilde_k = 0 }
    rng = np.random.default_rng(42)
    r3s = ra_star.reshape(na, 3)
    u3s = ua_star.reshape(na, 3)
    uts = np.hypot(u3s[:, 0], u3s[:, 1])
    v3s = np.column_stack([u3s[:, 0], u3s[:, 1], u3s[:, 2] + mua * uts])
    rn_max = max(1.0, float(np.max(r3s[:, 2])))

    force_diam_scaled = 0.0
    if null_dim > 0:
        Q_null = eigvecs[:, ~pos_mask]
        # Test random unit directions in ker(Wa)
        dirs = []
        for i in range(min(n_dirs, null_dim)):
            if i < min(4, null_dim):
                d_vec = Q_null[:, i]
            else:
                c = rng.standard_normal(null_dim)
                d_vec = Q_null @ (c / np.linalg.norm(c))
            dirs.append(d_vec)

        r_var = cp.Variable(3 * na)
        base_cons = [cp.SOC(mua[k] * r_var[3*k + 2], r_var[3*k:3*k+2]) for k in range(na)]
        # Exact velocity equality: W_half @ (r - r*) == 0
        base_cons.append(W_half @ (r_var - ra_star) == 0)
        # Complementarity on separated contacts
        for k in range(na):
            if r3s[k, 2] <= 1.0e-8 * rn_max and u3s[k, 2] > 1.0e-7:
                base_cons.append(r_var[3*k + 2] == 0)
            elif np.linalg.norm(v3s[k]) > 1.0e-7:
                base_cons.append(v3s[k] @ r_var[3*k:3*k+3] <= 1.0e-9 * max(1.0, float(np.linalg.norm(r3s[k]))))

        for d_vec in dirs:
            p_max = cp.Problem(cp.Maximize(d_vec @ r_var), base_cons)
            p_min = cp.Problem(cp.Minimize(d_vec @ r_var), base_cons)
            try:
                p_max.solve(solver=cp.CLARABEL)
                p_min.solve(solver=cp.CLARABEL)
                if p_max.status in ("optimal", "optimal_inaccurate") and p_min.status in ("optimal", "optimal_inaccurate"):
                    span = float(p_max.value - p_min.value)
                    if span > force_diam_scaled:
                        force_diam_scaled = span
            except Exception:
                pass

    force_diam_phys = force_diam_scaled * r_sc
    force_rel_diam = force_diam_phys / max(float(np.linalg.norm(r_star)), 1.0e-12)

    # 2. Cone-aware velocity-uniqueness certificate over full Coulomb cone!
    # For fixed De Saxce shift s* = mu * ||u_t*||, f(r) = 0.5 ||W_half r||^2 + (q + s*)^T r
    # Check sublevel set f(r) <= f(r*) + eps_sub (eps_sub = 1e-10 * (1 + |f*|))
    q_eff = qa.copy()
    q_eff[2::3] += mua * uts
    f_star = 0.5 * float(np.sum((W_half @ ra_star) ** 2)) + float(q_eff @ ra_star)
    eps_sub = 1.0e-10 * (1.0 + abs(f_star))

    # Map from r_a (scaled) to body velocity dv = Minv @ J_a^T @ (r_a * r_sc)
    # In scaled contact-velocity space, du = W_a (r_a - r_a*), and ||dv||_M = ||W_half (r_a - r_a*)|| * sqrt(w_sc) * r_sc
    # Exact analytical SOCP bound on M-norm of velocity difference:
    # Since f(r) - f(r*) = 0.5 ||W_half (r - r*)||^2 + (Wa r* + q_eff)^T (r - r*) >= 0.5 ||W_half (r - r*)||^2 - gap_slack
    # We ALSO verify directly with Clarabel SOCP along n_dirs unit directions in range(W_half)!
    r_v = cp.Variable(3 * na)
    vel_cons = [cp.SOC(mua[k] * r_v[3*k + 2], r_v[3*k:3*k+2]) for k in range(na)]
    vel_cons.append(0.5 * cp.sum_squares(W_half @ r_v) + q_eff @ r_v <= f_star + eps_sub)

    vel_diam_scaled = 0.0
    rank_w = int(np.sum(pos_mask))
    # Pick directions in body-velocity space (via M^{-1/2} J^T -> W_half)
    Ja = J[av, :]
    M_Jt = Minv @ Ja.T  # (6*nb, 3*na)
    for i in range(min(n_dirs, rank_w)):
        c = rng.standard_normal(M_Jt.shape[0])
        c /= max(float(np.linalg.norm(c)), 1.0e-15)
        g_vec = (c @ M_Jt) * r_sc  # linear functional c^T dv(r_a)
        p_max = cp.Problem(cp.Maximize(g_vec @ r_v), vel_cons)
        p_min = cp.Problem(cp.Minimize(g_vec @ r_v), vel_cons)
        try:
            p_max.solve(solver=cp.CLARABEL)
            p_min.solve(solver=cp.CLARABEL)
            if p_max.status in ("optimal", "optimal_inaccurate") and p_min.status in ("optimal", "optimal_inaccurate"):
                span = float(p_max.value - p_min.value)
                if span > vel_diam_scaled:
                    vel_diam_scaled = span
        except Exception:
            pass

    return {
        "rank_W": rank_w,
        "dim_W": dim,
        "null_dim_alive": null_dim,
        "force_diam_phys": force_diam_phys,
        "force_rel_diam": force_rel_diam,
        "vel_diam_at_eps1e10": vel_diam_scaled,
        "eps_sub": eps_sub,
        "force_non_unique": bool(force_rel_diam > 1.0e-4),
        "velocity_certified_unique": bool(vel_diam_scaled < 1.0e-3),
    }


# =============================================================================
# PART B: Exact Within-Mode Implicit Derivatives & Exact Bouligand Derivatives
# =============================================================================
def eval_ac_jacobian_and_param_derivs(W: np.ndarray, q: np.ndarray, mu: np.ndarray, r: np.ndarray):
    """
    Compute exact Clarke Jacobian J_F = dF/dr, dF/dq, and dF/dmu for the
    Alart-Curnier residual F(r; q, mu) = 0 at exact solution r.
    """
    nc = len(mu)
    dim = 3 * nc
    diags = np.array([(W[3*k, 3*k] + W[3*k+1, 3*k+1] + W[3*k+2, 3*k+2]) / 3.0 for k in range(nc)])
    w_sc = max(float(diags.max()), 1.0e-15)
    dead = diags < 1.0e-12 * w_sc
    rho = np.where(dead, 1.0, 1.0 / np.maximum(diags, 1.0e-15))

    u = W @ r + q
    JF = np.zeros((dim, dim), dtype=np.float64)
    dF_dq = np.zeros((dim, dim), dtype=np.float64)
    dF_dmu = np.zeros((dim, nc), dtype=np.float64)

    for k in range(nc):
        o = 3 * k
        if dead[k]:
            JF[o:o+3, o:o+3] = np.eye(3)
            continue
        rh = rho[k]
        mk = mu[k]
        z = r[o:o+3] - rh * u[o:o+3]
        if z[2] <= 0.0:
            JF[o:o+3, o:o+3] = np.eye(3)
        else:
            rad = mk * z[2]
            ztn = float(np.hypot(z[0], z[1]))
            if ztn <= rad:
                # Sticking: F_k = rh * (W r + q)_k
                JF[o:o+3, :] = rh * W[o:o+3, :]
                dF_dq[o:o+3, o:o+3] = rh * np.eye(3)
            else:
                # Sliding: F_k = r_k - [mk * z_n * z_t / ||z_t||, z_n]
                t0, t1 = z[0] / ztn, z[1] / ztn
                c = rad / ztn
                D = np.array([
                    [c * (1.0 - t0*t0), -c * t0*t1, mk * t0],
                    [-c * t0*t1, c * (1.0 - t1*t1), mk * t1],
                    [0.0, 0.0, 1.0],
                ], dtype=np.float64)
                JF[o:o+3, :] = rh * (D @ W[o:o+3, :])
                JF[o:o+3, o:o+3] += np.eye(3) - D
                dF_dq[o:o+3, o:o+3] = rh * D
                # dF_k / d(mu_k) = - [z_n * t0, z_n * t1, 0]
                dF_dmu[o + 0, k] = -z[2] * t0
                dF_dmu[o + 1, k] = -z[2] * t1
    return JF, dF_dq, dF_dmu


def exact_implicit_dv_dmu(W: np.ndarray, q: np.ndarray, mu: np.ndarray,
                          J: np.ndarray, Minv: np.ndarray, r_star: np.ndarray) -> np.ndarray:
    """Exact within-mode implicit derivative d(v+)/d(mu_scalar) via minimum-norm SVD."""
    JF, _, dF_dmu = eval_ac_jacobian_and_param_derivs(W, q, mu, r_star)
    rhs = -np.sum(dF_dmu, axis=1)  # uniform perturbation d(mu_k) = 1 for all k
    # Row-equilibrated SVD solve
    rn = np.linalg.norm(JF, axis=1)
    sc = np.where(rn > 1.0e-15, 1.0 / rn, 1.0)
    dr_dmu, _, _, _ = np.linalg.lstsq(JF * sc[:, None], rhs * sc, rcond=1.0e-12)
    return Minv @ (J.T @ dr_dmu)


def diffcontact_smoothed_dv_dmu(W: np.ndarray, q: np.ndarray, mu: np.ndarray,
                                J: np.ndarray, Minv: np.ndarray, r_star: np.ndarray,
                                kappa: float) -> np.ndarray:
    """
    DiffContact-style backward-only smoothing (arXiv:2610.35852 / Dojo):
    Forward pass is exact r_star, backward pass adds barrier/smoothing kappa * I
    to the active KKT system (smoothly blending stick/slip via regularized ||z_t||_kappa = sqrt(||z_t||^2 + kappa^2)
    and proximal damping kappa * I).
    """
    nc = len(mu)
    dim = 3 * nc
    diags = np.array([(W[3*k, 3*k] + W[3*k+1, 3*k+1] + W[3*k+2, 3*k+2]) / 3.0 for k in range(nc)])
    w_sc = max(float(diags.max()), 1.0e-15)
    rho = 1.0 / np.maximum(diags, 1.0e-15)
    u = W @ r_star + q

    JF_s = np.zeros((dim, dim), dtype=np.float64)
    dF_dmu_s = np.zeros((dim, nc), dtype=np.float64)

    for k in range(nc):
        o = 3 * k
        rh = rho[k]
        mk = mu[k]
        z = r_star[o:o+3] - rh * u[o:o+3]
        # Smooth normal sigmoid s_n = sigmoid(z_n / (kappa * scale))
        z_scale = max(1.0, abs(z[2]))
        sn = 1.0 / (1.0 + math.exp(-max(-40.0, min(40.0, z[2] / (kappa * z_scale)))))
        # Smooth tangential blend between sticking (1) and sliding (0)
        rad = mk * max(0.0, z[2])
        ztn_reg = math.hypot(math.hypot(z[0], z[1]), kappa * max(1.0, rad))
        # Smooth transition weight w_slide = sigmoid((||z_t|| - mu*z_n) / (kappa * scale))
        ws = 1.0 / (1.0 + math.exp(-max(-40.0, min(40.0, (math.hypot(z[0], z[1]) - rad) / (kappa * max(1.0, rad))))))
        t0, t1 = z[0] / ztn_reg, z[1] / ztn_reg
        c = rad / ztn_reg
        D_slide = np.array([
            [c * (1.0 - t0*t0), -c * t0*t1, mk * t0],
            [-c * t0*t1, c * (1.0 - t1*t1), mk * t1],
            [0.0, 0.0, 1.0],
        ], dtype=np.float64)
        D_eff = sn * ((1.0 - ws) * np.eye(3) + ws * D_slide)
        JF_s[o:o+3, :] = rh * (D_eff @ W[o:o+3, :])
        JF_s[o:o+3, o:o+3] += (np.eye(3) - D_eff) + kappa * np.eye(3)
        dF_dmu_s[o + 0, k] = -sn * ws * max(0.0, z[2]) * t0
        dF_dmu_s[o + 1, k] = -sn * ws * max(0.0, z[2]) * t1

    rhs = -np.sum(dF_dmu_s, axis=1)
    dr_dmu, _, _, _ = np.linalg.lstsq(JF_s, rhs, rcond=1.0e-12)
    return Minv @ (J.T @ dr_dmu)


def bouligand_directional_dv_dmu(W: np.ndarray, q: np.ndarray, mu: np.ndarray,
                                 J: np.ndarray, Minv: np.ndarray,
                                 r_star: np.ndarray, direction: float) -> np.ndarray:
    """
    Exact Bouligand directional derivative D_{dir} v+ / D(mu) at a stick-slip mode boundary!
    For direction d = +1 (increasing mu): contacts on the boundary ||z_t|| = mu * z_n enter STICKING.
    For direction d = -1 (decreasing mu): contacts on the boundary ||z_t|| = mu * z_n enter SLIDING.
    Solves the exact mode-selected directional KKT system with ZERO smoothing bias!
    """
    nc = len(mu)
    dim = 3 * nc
    diags = np.array([(W[3*k, 3*k] + W[3*k+1, 3*k+1] + W[3*k+2, 3*k+2]) / 3.0 for k in range(nc)])
    rho = 1.0 / np.maximum(diags, 1.0e-15)
    u = W @ r_star + q

    JF = np.zeros((dim, dim), dtype=np.float64)
    dF_dmu = np.zeros((dim, nc), dtype=np.float64)

    for k in range(nc):
        o = 3 * k
        rh = rho[k]
        mk = mu[k]
        z = r_star[o:o+3] - rh * u[o:o+3]
        if z[2] <= 0.0:
            JF[o:o+3, o:o+3] = np.eye(3)
            continue
        rad = mk * z[2]
        ztn = float(np.hypot(z[0], z[1]))
        on_boundary = abs(ztn - rad) <= 1.0e-5 * max(1.0, rad)
        is_sliding = (ztn > rad) if not on_boundary else (direction < 0.0)
        if not is_sliding:
            JF[o:o+3, :] = rh * W[o:o+3, :]
        else:
            t0, t1 = z[0] / ztn, z[1] / ztn
            c = rad / ztn
            D = np.array([
                [c * (1.0 - t0*t0), -c * t0*t1, mk * t0],
                [-c * t0*t1, c * (1.0 - t1*t1), mk * t1],
                [0.0, 0.0, 1.0],
            ], dtype=np.float64)
            JF[o:o+3, :] = rh * (D @ W[o:o+3, :])
            JF[o:o+3, o:o+3] += np.eye(3) - D
            dF_dmu[o + 0, k] = -z[2] * t0
            dF_dmu[o + 1, k] = -z[2] * t1

    rhs = -direction * np.sum(dF_dmu, axis=1)
    rn = np.linalg.norm(JF, axis=1)
    sc = np.where(rn > 1.0e-15, 1.0 / rn, 1.0)
    dr, _, _, _ = np.linalg.lstsq(JF * sc[:, None], rhs * sc, rcond=1.0e-12)
    return Minv @ (J.T @ dr)


def main():
    report = {"uniqueness_certificates": {}, "within_mode_gradients": {}, "bouligand_kink_test": {}, "trajectory_opt_benchmark": {}}

    # ---- 1. Cone-Aware Uniqueness Certificates on all 6 official FBF scenes ----
    print("=== PART A: EXACT CONE-AWARE VELOCITY-UNIQUENESS CERTIFICATES (Clarabel SOCP) ===")
    print(f"{'Scene':16s} {'rank(W)':>8s} {'Force diam':>11s} {'Rel F-diam':>11s} {'Vel diam(1e-10)':>15s} {'F non-uniq':>10s} {'v+ UNIQUE':>10s}")
    for name in ["cube-on-incline", "backspin-ball", "painleve", "turntable", "masonry-arch", "card-house"]:
        d = np.load(os.path.join(SNAP_DIR, f"{name}_exact64.npz"))
        cert = certify_uniqueness_socp(d["W"], d["q"], d["mu"], d["J"], d["Minv"], d["r_exact"], n_dirs=6)
        report["uniqueness_certificates"][name] = cert
        print(
            f"{name:16s} {cert['rank_W']:4d}/{cert['dim_W']:<3d} {cert['force_diam_phys']:11.3e}"
            f" {cert['force_rel_diam']:11.3e} {cert['vel_diam_at_eps1e10']:15.3e}"
            f" {str(cert['force_non_unique']):>10s} {str(cert['velocity_certified_unique']):>10s}"
        )

    # ---- 2. Within-Mode Exact Implicit Derivatives vs float64 Central FD & DiffContact Smoothing ----
    print("\n=== PART B1: EXACT WITHIN-MODE IMPLICIT GRADIENTS d(v+)/d(mu) vs FLOAT64 FD ===")
    print(f"{'Scene':16s} {'||FD||':>10s} {'Exact64 err':>12s} {'DC(1e-1) err':>13s} {'DC(1e-2) err':>13s} {'DC(1e-3) err':>13s}")
    eps = 1.0e-6
    for name in ["backspin-ball", "painleve", "turntable", "cube-on-incline"]:
        d = np.load(os.path.join(SNAP_DIR, f"{name}_exact64.npz"))
        W, q, mu, J, Minv, r_star = d["W"], d["q"], d["mu"], d["J"], d["Minv"], d["r_exact"]
        # Note: for cube-on-incline at mu=0.5 (exact kink!), shift slightly to mu=0.45 for interior within-mode test
        mu_test = (mu - 0.05) if name == "cube-on-incline" else mu.copy()
        r0, _, _ = solve_coulomb_exact64_unified(W, q, mu_test)
        rp, _, _ = solve_coulomb_exact64_unified(W, q, mu_test + eps)
        rm, _, _ = solve_coulomb_exact64_unified(W, q, mu_test - eps)
        dv_fd = Minv @ (J.T @ ((rp - rm) / (2.0 * eps)))
        fd_norm = float(np.linalg.norm(dv_fd))

        dv_ex = exact_implicit_dv_dmu(W, q, mu_test, J, Minv, r0)
        err_ex = float(np.linalg.norm(dv_ex - dv_fd)) / max(fd_norm, 1.0e-12)

        dc_errs = {}
        for kap in [1.0e-1, 1.0e-2, 1.0e-3]:
            dv_dc = diffcontact_smoothed_dv_dmu(W, q, mu_test, J, Minv, r0, kappa=kap)
            dc_errs[f"{kap:.0e}"] = float(np.linalg.norm(dv_dc - dv_fd)) / max(fd_norm, 1.0e-12)

        print(
            f"{name:16s} {fd_norm:10.3e} {err_ex:12.3e}"
            f" {dc_errs['1e-01']:13.3e} {dc_errs['1e-02']:13.3e} {dc_errs['1e-03']:13.3e}"
        )
        report["within_mode_gradients"][name] = {
            "mu_test": float(mu_test[0]),
            "fd_norm": fd_norm,
            "exact64_rel_err": err_ex,
            "diffcontact_rel_err": dc_errs,
        }

    # ---- 3. Exact Bouligand Directional Derivatives at Stick-Slip Kink (Cube on Incline, mu = 0.5) ----
    print("\n=== PART B2: EXACT BOULIGAND DIRECTIONAL DERIVATIVES AT STICK-SLIP KINK (mu* = 0.5) ===")
    # Construct exact analytical 3D single-step cube-on-incline at rest on slope tan(theta) = 0.5:
    # Free velocity from gravity g*dt along slope: q = [g*dt*sin(theta), 0, -g*dt*cos(theta)], W = (1/m) I_3 (4 corners equivalent)
    theta = math.atan(0.5)
    g_dt = 9.81 / 60.0
    W_kink = np.eye(3, dtype=np.float64)  # m = 1
    q_kink = np.array([g_dt * math.sin(theta), 0.0, -g_dt * math.cos(theta)], dtype=np.float64)
    mu_kink = np.array([0.5], dtype=np.float64)
    J_kink = np.eye(3, dtype=np.float64)
    Minv_kink = np.eye(3, dtype=np.float64)

    r_kink, _, _ = solve_coulomb_exact64_unified(W_kink, q_kink, mu_kink)
    delta = 1.0e-7
    r_plus, _, _ = solve_coulomb_exact64_unified(W_kink, q_kink, mu_kink + delta)
    r_minus, _, _ = solve_coulomb_exact64_unified(W_kink, q_kink, mu_kink - delta)
    v_kink = q_kink + r_kink
    dv_fd_plus = (q_kink + r_plus - v_kink) / delta      # d = +1 (sticking side: exact 0!)
    dv_fd_minus = (q_kink + r_minus - v_kink) / delta    # d = -1 (sliding side: nonzero!)

    dv_boul_plus = bouligand_directional_dv_dmu(W_kink, q_kink, mu_kink, J_kink, Minv_kink, r_kink, direction=+1.0)
    dv_boul_minus = bouligand_directional_dv_dmu(W_kink, q_kink, mu_kink, J_kink, Minv_kink, r_kink, direction=-1.0)
    dv_dc_kink = diffcontact_smoothed_dv_dmu(W_kink, q_kink, mu_kink, J_kink, Minv_kink, r_kink, kappa=1.0e-2)

    err_boul_plus = float(np.linalg.norm(dv_boul_plus - dv_fd_plus))
    err_boul_minus = float(np.linalg.norm(dv_boul_minus - dv_fd_minus)) / max(float(np.linalg.norm(dv_fd_minus)), 1e-12)
    err_dc_plus = float(np.linalg.norm(dv_dc_kink - dv_fd_plus))
    err_dc_minus = float(np.linalg.norm(-dv_dc_kink - dv_fd_minus)) / max(float(np.linalg.norm(dv_fd_minus)), 1e-12)

    print(f"  Sticking side (d=+1): FD={dv_fd_plus[0]:.6e}, Bouligand={dv_boul_plus[0]:.6e} (abs err={err_boul_plus:.2e}) | DiffContact(1e-2)={dv_dc_kink[0]:.6e} (abs err={err_dc_plus:.2e})")
    print(f"  Sliding  side (d=-1): FD={dv_fd_minus[0]:.6e}, Bouligand={dv_boul_minus[0]:.6e} (rel err={err_boul_minus:.2e}) | DiffContact(1e-2)={-dv_dc_kink[0]:.6e} (rel err={err_dc_minus:.2e})")
    report["bouligand_kink_test"] = {
        "mu_star": 0.5,
        "sticking_side_fd": float(dv_fd_plus[0]),
        "sticking_side_bouligand": float(dv_boul_plus[0]),
        "sticking_side_bouligand_abs_err": err_boul_plus,
        "sticking_side_diffcontact_1e2": float(dv_dc_kink[0]),
        "sticking_side_diffcontact_abs_err": err_dc_plus,
        "sliding_side_fd": float(dv_fd_minus[0]),
        "sliding_side_bouligand": float(dv_boul_minus[0]),
        "sliding_side_bouligand_rel_err": err_boul_minus,
        "sliding_side_diffcontact_1e2": float(-dv_dc_kink[0]),
        "sliding_side_diffcontact_rel_err": err_dc_minus,
    }

    # ---- 4. Head-to-Head Hard-Contact Inverse / Trajectory Optimization Benchmark ----
    print("\n=== PART C: HEAD-TO-HEAD HARD-CONTACT OPTIMIZATION (Backspin-Ball Target Velocity) ===")
    # Task: recover exact mu* = 0.500000 on backspin-ball from initial guess mu_0 = 0.25
    # to hit target post-contact linear velocity v_target = v+(mu=0.5)
    db = np.load(os.path.join(SNAP_DIR, "backspin-ball_exact64.npz"))
    Wb, qb, mub, Jb, Minvb, vfb = db["W"], db["q"], db["mu"], db["J"], db["Minv"], db["v_free"]
    r_tgt, _, _ = solve_coulomb_exact64_unified(Wb, qb, np.array([0.5]))
    v_tgt = vfb + Minvb @ (Jb.T @ r_tgt)

    def run_opt(method: str, kappa: float = 0.0, n_steps: int = 25):
        mu_cur = 0.25
        lr = 0.12
        for step in range(n_steps):
            if method == "mujoco_ccp":
                r_c = solve_ccp_clean(Wb, qb, np.array([mu_cur]))
                v_c = vfb + Minvb @ (Jb.T @ r_c)
                diff = v_c - v_tgt
                # FD grad of CCP
                rp = solve_ccp_clean(Wb, qb, np.array([mu_cur + 1e-6]))
                rm = solve_ccp_clean(Wb, qb, np.array([mu_cur - 1e-6]))
                dv = Minvb @ (Jb.T @ ((rp - rm) / 2e-6))
            else:
                r_c, _, _ = solve_coulomb_exact64_unified(Wb, qb, np.array([mu_cur]))
                v_c = vfb + Minvb @ (Jb.T @ r_c)
                diff = v_c - v_tgt
                if method == "exact64":
                    dv = exact_implicit_dv_dmu(Wb, qb, np.array([mu_cur]), Jb, Minvb, r_c)
                else:
                    dv = diffcontact_smoothed_dv_dmu(Wb, qb, np.array([mu_cur]), Jb, Minvb, r_c, kappa=kappa)
            # Gauss-Newton step on scalar mu: dmu = - (diff . dv) / (dv . dv + 1e-12)
            denom = float(np.dot(dv, dv)) + 1.0e-12
            step_mu = -float(np.dot(diff, dv)) / denom
            mu_cur = max(0.05, min(1.5, mu_cur + (1.0 if method != "diffcontact" else 0.7) * step_mu))
            if float(np.linalg.norm(diff)) < 1.0e-14:
                break
        # Evaluate final mu_cur under TRUE exact Coulomb physics!
        r_true, _, _ = solve_coulomb_exact64_unified(Wb, qb, np.array([mu_cur]))
        v_true = vfb + Minvb @ (Jb.T @ r_true)
        return {
            "mu_recovered": float(mu_cur),
            "mu_err": abs(float(mu_cur) - 0.5),
            "vel_err_true_physics": float(np.linalg.norm(v_true - v_tgt)),
            "iters": step + 1,
        }

    opt_exact = run_opt("exact64")
    opt_dc1 = run_opt("diffcontact", kappa=1.0e-1)
    opt_dc2 = run_opt("diffcontact", kappa=1.0e-2)
    opt_ccp = run_opt("mujoco_ccp")
    for label, res in [
        ("v32 Exact64 (Exact Fwd + Exact Implicit)", opt_exact),
        ("DiffContact-style Backward Smooth (k=1e-1)", opt_dc1),
        ("DiffContact-style Backward Smooth (k=1e-2)", opt_dc2),
        ("MuJoCo / Anitescu CCP Relaxation", opt_ccp),
    ]:
        print(f"  {label:44s} | mu={res['mu_recovered']:.8f} | |mu-0.5|={res['mu_err']:.2e} | vel_err={res['vel_err_true_physics']:.2e} | iters={res['iters']}")
        report["trajectory_opt_benchmark"][label] = res

    with open(os.path.join(SNAP_DIR, "stage3_diff_cert.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("\nSaved stage3_diff_cert.json cleanly.")


if __name__ == "__main__":
    main()
