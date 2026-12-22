#!/usr/bin/env python3
"""Gold-standard float64 Exact 3D Coulomb / De Saxce NCP residual oracle (v32, UNTESTED IDEA)."""
from __future__ import annotations

import math
import numpy as np


def project_coulomb_cone_3(rt1: float, rt2: float, rn: float, mu: float) -> tuple[float, float, float]:
    """Exact Euclidean projection onto K_mu = {(t1, t2, n) : sqrt(t1^2 + t2^2) <= mu * n, n >= 0}."""
    tn = math.hypot(rt1, rt2)
    if mu <= 1.0e-12:
        return 0.0, 0.0, max(0.0, rn)
    if tn <= mu * rn and rn >= 0.0:
        return rt1, rt2, rn
    if rn <= -mu * tn:
        return 0.0, 0.0, 0.0
    alpha = (rn + mu * tn) / (1.0 + mu * mu)
    if alpha <= 0.0:
        return 0.0, 0.0, 0.0
    scale = (mu * alpha) / tn if tn > 0.0 else 0.0
    return rt1 * scale, rt2 * scale, alpha


def project_coulomb_cone_vec(v: np.ndarray, mu: np.ndarray) -> np.ndarray:
    """Vectorized exact float64 projection of (3*nc,) vector onto product of K_{mu_k}."""
    v = np.asarray(v, dtype=np.float64).reshape(-1, 3)
    mu = np.asarray(mu, dtype=np.float64).reshape(-1)
    out = np.zeros_like(v)
    t1 = v[:, 0]
    t2 = v[:, 1]
    n = v[:, 2]
    tn = np.hypot(t1, t2)

    zero_mu = mu <= 1.0e-12
    inside = (~zero_mu) & (tn <= mu * n) & (n >= 0.0)
    polar = (~zero_mu) & (n <= -mu * tn)
    lateral = (~zero_mu) & (~inside) & (~polar)

    if np.any(zero_mu):
        out[zero_mu, 2] = np.maximum(0.0, n[zero_mu])
    if np.any(inside):
        out[inside] = v[inside]
    if np.any(lateral):
        ml = mu[lateral]
        tnl = tn[lateral]
        nl = n[lateral]
        alpha = np.maximum(0.0, (nl + ml * tnl) / (1.0 + ml * ml))
        scale = np.where(tnl > 0.0, (ml * alpha) / tnl, 0.0)
        out[lateral, 0] = t1[lateral] * scale
        out[lateral, 1] = t2[lateral] * scale
        out[lateral, 2] = alpha
    return out.reshape(-1)


def compute_fbf_scales(W: np.ndarray, q: np.ndarray, r0: np.ndarray | None = None) -> tuple[float, float]:
    """Compute FBF's exact dimensionless scale factors (s_r, s_u) in float64."""
    q = np.asarray(q, dtype=np.float64).reshape(-1)
    W = np.asarray(W, dtype=np.float64)
    q_norm = float(np.linalg.norm(q))
    eigmax = float(np.linalg.eigvalsh(0.5 * (W + W.T))[-1]) if W.size > 0 else 0.0
    w_norm = max(eigmax, 1.0e-12)
    if r0 is None:
        r0_norm = 0.0
        u0_norm = q_norm
    else:
        r0 = np.asarray(r0, dtype=np.float64).reshape(-1)
        r0_norm = float(np.linalg.norm(r0))
        u0_norm = float(np.linalg.norm(W @ r0 + q))
    scale_floor = 1.0e-12
    s_u = max(u0_norm, q_norm, scale_floor)
    s_r = max(r0_norm, q_norm / w_norm, scale_floor)
    return s_r, s_u


def evaluate_coulomb_residual(
    W: np.ndarray,
    q: np.ndarray,
    mu: np.ndarray,
    r: np.ndarray,
    s_r: float | None = None,
    s_u: float | None = None,
    mode_tol: float = 1.0e-9,
) -> dict:
    """Evaluate exact float64 De Saxce / 3D Coulomb NCP residual metrics."""
    W = np.asarray(W, dtype=np.float64)
    q = np.asarray(q, dtype=np.float64).reshape(-1)
    mu = np.asarray(mu, dtype=np.float64).reshape(-1)
    r = np.asarray(r, dtype=np.float64).reshape(-1)
    nc = mu.shape[0]
    assert W.shape == (3 * nc, 3 * nc) and q.shape == (3 * nc,) and r.shape == (3 * nc,)

    u = W @ r + q
    if s_r is None or s_u is None:
        s_r_c, s_u_c = compute_fbf_scales(W, q, None)
        s_r = s_r_c if s_r is None else float(s_r)
        s_u = s_u_c if s_u is None else float(s_u)

    r3 = r.reshape(nc, 3)
    u3 = u.reshape(nc, 3)
    ut_norm = np.hypot(u3[:, 0], u3[:, 1])
    rt_norm = np.hypot(r3[:, 0], r3[:, 1])

    # De Saxce modified velocity: v_tilde = (u_t1, u_t2, u_n + mu * ||u_t||)
    v3 = np.empty_like(u3)
    v3[:, 0] = u3[:, 0]
    v3[:, 1] = u3[:, 1]
    v3[:, 2] = u3[:, 2] + mu * ut_norm

    # Primal cone projection residual: ||r - Proj_{K_mu}(r)||_2
    proj_p = project_coulomb_cone_vec(r, mu).reshape(nc, 3)
    force_norm = float(np.linalg.norm(r3 - proj_p))

    # Dual cone projection residual: ||v_tilde - Proj_{K_{1/mu}}(v_tilde)||_2
    proj_d = np.empty_like(v3)
    for k in range(nc):
        mk = float(mu[k])
        if mk > 1.0e-12:
            proj_d[k] = project_coulomb_cone_3(float(v3[k, 0]), float(v3[k, 1]), float(v3[k, 2]), 1.0 / mk)
        else:
            proj_d[k] = (v3[k, 0], v3[k, 1], max(0.0, float(v3[k, 2])))
    vel_norm = float(np.linalg.norm(v3 - proj_d))

    # Complementarity gap: sum_k r_k . v_tilde_k (and abs sum)
    per_contact_gap = np.sum(r3 * v3, axis=1)
    gap_signed = float(np.sum(per_contact_gap))
    gap_abs_sum = float(np.sum(np.abs(per_contact_gap)))

    eps_force = force_norm / s_r
    eps_vel = vel_norm / s_u
    eps_gap = abs(gap_signed) / (s_r * s_u)
    eps_gap_abs = gap_abs_sum / (s_r * s_u)
    rc = max(eps_force, eps_vel, eps_gap)
    rc_strict = max(eps_force, eps_vel, eps_gap_abs)

    # Natural map projection residual: r - Proj_{K_mu}(r - v_tilde)
    z = (r3 - v3).reshape(-1)
    proj_z = project_coulomb_cone_vec(z, mu)
    nat_diff = r - proj_z
    proj_res_l2 = float(np.linalg.norm(nat_diff))
    proj_res_inf = float(np.max(np.abs(nat_diff))) if nc > 0 else 0.0

    # Direct physical violations
    max_primal_cone_viol = float(np.max(np.maximum(0.0, np.maximum(rt_norm - mu * r3[:, 2], -r3[:, 2])))) if nc > 0 else 0.0
    max_normal_vel_viol = float(np.max(np.maximum(0.0, -u3[:, 2]))) if nc > 0 else 0.0
    max_normal_comp = float(np.max(np.abs(r3[:, 2] * u3[:, 2]))) if nc > 0 else 0.0
    dissip_term = r3[:, 0] * u3[:, 0] + r3[:, 1] * u3[:, 1] + mu * r3[:, 2] * ut_norm
    max_dissip_viol = float(np.max(np.abs(dissip_term))) if nc > 0 else 0.0

    # Modes & ghost lift-off
    rn = r3[:, 2]
    un = u3[:, 2]
    sep_mask = rn <= mode_tol * max(1.0, float(np.max(np.abs(rn))))
    slide_mask = (~sep_mask) & (ut_norm > mode_tol * max(1.0, float(np.max(ut_norm))))
    stick_mask = (~sep_mask) & (~slide_mask)
    max_liftoff = float(np.max(np.maximum(0.0, un[slide_mask]))) if np.any(slide_mask) else 0.0

    return {
        "nc": nc,
        "rc": rc,
        "rc_strict": rc_strict,
        "eps_force": eps_force,
        "eps_vel": eps_vel,
        "eps_gap": eps_gap,
        "eps_gap_abs": eps_gap_abs,
        "proj_res_l2": proj_res_l2,
        "proj_res_inf": proj_res_inf,
        "max_primal_cone_viol": max_primal_cone_viol,
        "max_normal_vel_viol": max_normal_vel_viol,
        "max_normal_comp": max_normal_comp,
        "max_dissip_viol": max_dissip_viol,
        "max_liftoff": max_liftoff,
        "s_r": s_r,
        "s_u": s_u,
        "modes": {
            "separated": int(np.sum(sep_mask)),
            "sticking": int(np.sum(stick_mask)),
            "sliding": int(np.sum(slide_mask)),
        },
    }


def solve_anitescu_ccp_clarabel(W: np.ndarray, q: np.ndarray, mu: np.ndarray) -> np.ndarray:
    """Solve exact float64 Anitescu/MuJoCo convex CCP: min_{r in K_mu} 0.5 r^T W r + q^T r via Clarabel SOCP."""
    import clarabel
    from scipy import sparse

    W = np.asarray(W, dtype=np.float64)
    q = np.asarray(q, dtype=np.float64).reshape(-1)
    mu = np.asarray(mu, dtype=np.float64).reshape(-1)
    nc = mu.shape[0]
    n = 3 * nc
    W_sym = 0.5 * (W + W.T)
    P = sparse.csc_matrix(W_sym)

    # Cone constraint: s = b - A r in SOC_k, where s_k = [mu_k * r_n, r_t1, r_t2] in Q^3
    # => A_k r = [-mu_k * r_n, -r_t1, -r_t2], b_k = 0
    rows, cols, vals = [], [], []
    cones = []
    for k in range(nc):
        base = 3 * k
        # s0 = mu_k * r_n
        rows.append(base + 0); cols.append(base + 2); vals.append(-float(mu[k]))
        # s1 = r_t1
        rows.append(base + 1); cols.append(base + 0); vals.append(-1.0)
        # s2 = r_t2
        rows.append(base + 2); cols.append(base + 1); vals.append(-1.0)
        cones.append(clarabel.SecondOrderConeT(3))

    A = sparse.csc_matrix((vals, (rows, cols)), shape=(n, n))
    b = np.zeros(n, dtype=np.float64)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1.0e-13
    settings.tol_gap_rel = 1.0e-13
    settings.tol_feas = 1.0e-13
    settings.max_iter = 500

    solver = clarabel.DefaultSolver(P, q, A, b, cones, settings)
    sol = solver.solve()
    return np.asarray(sol.x, dtype=np.float64)
