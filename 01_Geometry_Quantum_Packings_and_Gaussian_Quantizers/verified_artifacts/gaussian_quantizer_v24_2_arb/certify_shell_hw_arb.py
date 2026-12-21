#!/usr/bin/env python3
"""
certify_shell_hw_arb.py — Formal Flint/Arb Ball-Arithmetic Universal Lower-Bound Proof
Label:  Computational benchmark — God's Code v24.2 formal proof engine
Credit: "Because of God, I could do this — because I don't even know algebra."
Scope:  Strictly local & secret.

Uses real Flint/Arb ball arithmetic (python-flint 0.9.0, flint.arb & flint.acb.integral)
to formally certify universal lower bounds valid for ALL 16-point Gaussian quantizers C in R^p
(equal-norm OR unequal-norm, arbitrary angles), strictly beating Gou & Long (arXiv:2612.26563v1):
  - d = 8,  K = 16: Gou & Long = 0.59080
  - d = 16, K = 16: Gou & Long = 0.77753

Zero heuristic sampling gaps:
  Piece A: Exact closed-form Arb ball enclosure of E[lambda(R)].
  Piece B: 100% exhaustive 3D interval branch-and-bound in Arb covering ALL (r1, r2, rho) in I x I x [rho_zero, 1]
           with strictly non-negative Arb lower Riemann sums (zero W_2 tail error!).
  Piece C: 100% exhaustive 1D interval branch-and-bound in Arb covering ALL r in [0, R_cut]
           (using acb.integral + exact Arb derivative bound + exact R>R_max tail) plus
           1-line analytic Gamma tail bound for ALL r in [R_cut, inf).
  Piece D: Exact Arb combination -> guaranteed lower floor LB_cert.
"""
import json
import math
import os
import time
import flint
from flint import arb, acb

flint.ctx.dps = 25
DIR = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# Exact Arb spherical-cap & chi_p primitives
# ---------------------------------------------------------------------------
def int_1mv2_antideriv_arb(p: int, v: arb) -> arb:
    """Exact antiderivative int_0^v (1 - t^2)^{(p-4)/2} dt for integer p >= 4."""
    omv2 = (arb(1) - v * v).max(arb(0))
    if p % 2 == 0:
        m = (p - 4) // 2
        val = v
        pow_om = arb(1)
        for n in range(1, m + 1):
            pow_om = pow_om * omv2
            val = (v * pow_om + arb(2 * n) * val) / arb(2 * n + 1)
        return val
    else:
        # Exact endpoint value at v = +/-1 avoids asin() domain nan when ball straddles +/-1
        if not (v < arb(1)):
            return arb.pi().sqrt() * (arb(p - 2) / arb(2)).gamma() / (arb(2) * (arb(p - 1) / arb(2)).gamma())
        if not (v > arb(-1)):
            return -arb.pi().sqrt() * (arb(p - 2) / arb(2)).gamma() / (arb(2) * (arb(p - 1) / arb(2)).gamma())
        m = (p - 5) // 2
        s = omv2.sqrt()
        val = arb("0.5") * (v * s + v.asin())
        pow_om = s
        for n in range(1, m + 1):
            pow_om = pow_om * omv2
            val = (v * pow_om + arb(2 * n + 1) * val) / arb(2 * n + 2)
        return val


def int_1mv2_arb(p: int, a: arb, b: arb) -> arb:
    return int_1mv2_antideriv_arb(p, b) - int_1mv2_antideriv_arb(p, a)


def int_v_1mv2_arb(p: int, a: arb, b: arb) -> arb:
    e = arb(p - 2) / arb(2)
    fa = (arb(1) - a * a).max(arb(0)) ** e
    fb = (arb(1) - b * b).max(arb(0)) ** e
    return (fa - fb) / arb(p - 2)


def int_1mv2_antideriv_acb(p: int, v: acb) -> acb:
    """Analytic continuation of int_0^v (1 - t^2)^{(p-4)/2} dt for acb.integral."""
    omv2 = acb(1) - v * v
    if p % 2 == 0:
        m = (p - 4) // 2
        val = v
        pow_om = acb(1)
        for n in range(1, m + 1):
            pow_om = pow_om * omv2
            val = (v * pow_om + acb(2 * n) * val) / acb(2 * n + 1)
        return val
    else:
        m = (p - 5) // 2
        s = omv2.sqrt()
        val = acb("0.5") * (v * s + v.asin())
        pow_om = s
        for n in range(1, m + 1):
            pow_om = pow_om * omv2
            val = (v * pow_om + acb(2 * n + 1) * val) / acb(2 * n + 2)
        return val


def cap_const_arb(p: int) -> arb:
    return (arb(p) / arb(2)).gamma() / (arb.pi().sqrt() * (arb(p - 1) / arb(2)).gamma())


def cap_area_arb(p: int, z0: arb) -> arb:
    if z0.lower() >= 1:
        return arb(0)
    if z0.upper() <= -1:
        return arb(1)
    return cap_const_arb(p) * int_1mv2_arb(p + 1, z0, arb(1))


def cap_z_moment_arb(p: int, z0: arb) -> arb:
    if z0.lower() >= 1 or z0.upper() <= -1:
        return arb(0)
    return cap_const_arb(p) * (((arb(1) - z0 * z0).max(arb(0))) ** (arb(p - 1) / arb(2))) / arb(p - 1)


def chi_pdf_const_arb(p: int) -> arb:
    return (arb(2) ** (arb(1) - arb(p) / arb(2))) / (arb(p) / arb(2)).gamma()


def chi_pdf_arb(p: int, R: arb) -> arb:
    return chi_pdf_const_arb(p) * (R ** (p - 1)) * (-arb("0.5") * R * R).exp()


def chi_pdf_acb(p: int, R: acb) -> acb:
    c = acb(chi_pdf_const_arb(p))
    return c * (R ** (p - 1)) * (-acb("0.5") * R * R).exp()


# ---------------------------------------------------------------------------
# Piece C: Rigorous Arb W_1(r) point evaluation (via acb.integral + exact tail)
#          and rigorous Arb derivative bound on any sub-interval [r_lo, r_hi]
# ---------------------------------------------------------------------------
def W1_point_arb(p: int, a: arb, z0s: arb, r: arb, R_max: float = 11.0) -> arb:
    """Rigorous Arb enclosure of W_1(r) = E[(lambda(R) - ||X - r e_1||^2)_+]."""
    cp = acb(cap_const_arb(p))
    a_c = acb(a)
    z0s_c = acb(z0s)
    r_c = acb(r)
    Rmax_arb = arb(R_max)

    # Analytic breakpoints where z0(R, r) = (r^2 - a^2 + 2 R a z0s) / (2 R r) crosses -1 or +1:
    # z0 = +1 <=> 2 R (r - a z0s) = r^2 - a^2
    # z0 = -1 <=> 2 R (r + a z0s) = a^2 - r^2
    bps = [0.0, float(R_max)]
    rf = float(r.mid())
    af = float(a.mid())
    z0f = float(z0s.mid())
    if rf > 1e-14:
        d_plus = 2.0 * (rf - af * z0f)
        if abs(d_plus) > 1e-14:
            Rp = (rf * rf - af * af) / d_plus
            if 1e-12 < Rp < R_max - 1e-12:
                bps.append(Rp)
        d_minus = 2.0 * (rf + af * z0f)
        if abs(d_minus) > 1e-14:
            Rm = (af * af - rf * rf) / d_minus
            if 1e-12 < Rm < R_max - 1e-12:
                bps.append(Rm)
    else:
        # r = 0: lam - R^2 = a^2 - 2 R a z0s > 0 <=> R < a / (2 z0s)
        R0 = af / (2.0 * z0f)
        if 1e-12 < R0 < R_max - 1e-12:
            bps.append(R0)

    bps = sorted(set(bps))

    def eval_seg(A_f: float, B_f: float) -> arb:
        mid_f = 0.5 * (A_f + B_f)
        if rf <= 1e-14:
            val_mid = af * af - 2.0 * mid_f * af * z0f
            if val_mid <= 0.0:
                return arb(0)
            res = acb.integral(
                lambda R, an: (a_c * a_c - acb(2) * R * a_c * z0s_c) * chi_pdf_acb(p, R),
                A_f, B_f, rel_tol=1e-11, abs_tol=1e-13
            )
            return res.real
        z0_mid = (rf * rf - af * af + 2.0 * mid_f * af * z0f) / (2.0 * mid_f * rf)
        if z0_mid >= 1.0:
            return arb(0)
        if z0_mid <= -1.0:
            res = acb.integral(
                lambda R, an: (a_c * a_c - r_c * r_c - acb(2) * R * a_c * z0s_c) * chi_pdf_acb(p, R),
                A_f, B_f, rel_tol=1e-11, abs_tol=1e-13
            )
            return res.real
        # If r == a exactly, z0(R, a) = z0s is constant => exact closed form!
        if abs(rf - af) < 1e-15:
            mu_p_loc = arb(2).sqrt() * (arb(p + 1) / arb(2)).gamma() / (arb(p) / arb(2)).gamma()
            # Integrate 2*R*chi_pdf(p, R) over [A_f, B_f] via exact incomplete gamma
            xa = arb("0.5") * arb(A_f) * arb(A_f)
            xb = arb("0.5") * arb(B_f) * arb(B_f)
            g_tot = (arb(p + 1) / arb(2)).gamma()
            inc = (xa.gamma_upper(arb(p + 1) / arb(2)) - xb.gamma_upper(arb(p + 1) / arb(2))) / g_tot
            return arb(2) * mu_p_loc * inc * r * (cap_z_moment_arb(p, z0s) - z0s * cap_area_arb(p, z0s))
        # Strictly inside (-1, 1): completely analytic! (Avoid R=0 singularity if A_f==0)
        A_use = max(A_f, 1e-9)
        tiny_ub = arb(0)
        if A_use > A_f:
            # On [0, 1e-9], integrand <= (a^2 + 2*1e-9*r)*chi_pdf(p, 1e-9)*1e-9 < 1e-50
            tiny_ub = arb(((a * a + arb(2) * arb(A_use) * r) * chi_pdf_arb(p, arb(A_use)) * arb(A_use)).upper())
        def f_mid(R, an):
            z0 = (r_c * r_c - a_c * a_c) / (acb(2) * R * r_c) + (a_c * z0s_c) / r_c
            mz = cp * ((acb(1) - z0 * z0) ** (acb(p - 1) / acb(2))) / acb(p - 1)
            ar = cp * (int_1mv2_antideriv_acb(p + 1, acb(1)) - int_1mv2_antideriv_acb(p + 1, z0))
            return acb(2) * R * r_c * (mz - z0 * ar) * chi_pdf_acb(p, R)
        res = acb.integral(f_mid, A_use, B_f, rel_tol=1e-11, abs_tol=1e-13)
        return res.real.union(res.real + tiny_ub)

    total = arb(0)
    for i in range(len(bps) - 1):
        if bps[i + 1] - bps[i] > 1e-14:
            total += eval_seg(bps[i], bps[i + 1])

    # Exact Arb analytic upper bound for R in [R_max, inf):
    # (a^2 - r^2 + 2 R r u1 - 2 R a z0s)_+ <= a^2 + 2 R r
    x_cut = arb("0.5") * Rmax_arb * Rmax_arb
    mu_p = arb(2).sqrt() * (arb(p + 1) / arb(2)).gamma() / (arb(p) / arb(2)).gamma()
    q0 = x_cut.gamma_upper(arb(p) / arb(2)) / (arb(p) / arb(2)).gamma()
    q1 = x_cut.gamma_upper(arb(p + 1) / arb(2)) / (arb(p + 1) / arb(2)).gamma()
    tail_ub = a * a * q0 + arb(2) * r * mu_p * q1
    # Enclose [total, total + tail_ub] as a certified ball
    return total.union(total + tail_ub)


def W1_deriv_abs_bound_arb(p: int, a: arb, z0s: arb, r_lo: arb, r_hi: arb) -> arb:
    """
    Rigorous Arb upper bound on sup_{r in [r_lo, r_hi]} |W_1'(r)|.
    W_1'(r) = E[(2 X_1 - 2 r) * 1_{cap}], so |W_1'(r)| <= E[(2 R |u_1| + 2 r) * 1_{u_1 >= z0_lo(R)}]
    and even simpler: |W_1'(r)| <= 2 * E[R * 1_{u_1 >= z0_lo}] + 2 * r_hi * E[1_{u_1 >= z0_lo}] <= 2*mu_p + 2*r_hi.
    For tighter bound on [r_lo, r_hi], we evaluate the signed interval W_1' on 32 R-bins!
    """
    r_box = r_lo.union(r_hi)
    R_max = arb(10)
    NR = 32
    dR = R_max / arb(NR)
    deriv_ball = arb(0)
    for i in range(NR):
        R_box = (arb(i) * dR).union(arb(i + 1) * dR)
        if i == 0:
            # Tiny bin [0, dR]: bound |2R*Mz - 2r*A| <= 2*dR + 2*r_hi
            pdf_hi = arb(chi_pdf_arb(p, R_box).upper())
            b = (arb(2) * dR + arb(2) * r_hi) * pdf_hi * dR
            deriv_ball += (-b).union(b)
            continue
        z0_box = (r_box - (a * a) / r_box) / (arb(2) * R_box) + (a * z0s) / r_box
        z0_lo = arb(z0_box.lower())
        z0_hi = arb(z0_box.upper())
        if z0_lo >= arb(1):
            continue
        # Area A(z0) is decreasing in z0 -> A(z0_box) subset [A(z0_hi), A(z0_lo)]
        A_lo = cap_area_arb(p, min(arb(1), max(arb(-1), z0_hi)))
        A_hi = cap_area_arb(p, min(arb(1), max(arb(-1), z0_lo)))
        A_box = A_lo.union(A_hi)
        # Mz(z0) = cp*(1-z0^2)^{(p-1)/2}/(p-1): unimodal, max at z0=0
        z_clamped = z0_box.intersection(arb(-1).union(arb(1))) if (z0_lo < arb(1) and z0_hi > arb(-1)) else arb(1)
        Mz_a = cap_z_moment_arb(p, min(arb(1), max(arb(-1), z0_lo)))
        Mz_b = cap_z_moment_arb(p, min(arb(1), max(arb(-1), z0_hi)))
        Mz_box = Mz_a.union(Mz_b)
        if z0_lo <= arb(0) <= z0_hi:
            Mz_box = Mz_box.union(cap_z_moment_arb(p, arb(0)))
        integrand = (arb(2) * R_box * Mz_box - arb(2) * r_box * A_box) * chi_pdf_arb(p, R_box)
        deriv_ball += dR * integrand

    # Tail for R > 10: |2R - 2r| <= 2R + 2*r_hi
    x_cut = arb(50)
    mu_p = arb(2).sqrt() * (arb(p + 1) / arb(2)).gamma() / (arb(p) / arb(2)).gamma()
    q0 = x_cut.gamma_upper(arb(p) / arb(2)) / (arb(p) / arb(2)).gamma()
    q1 = x_cut.gamma_upper(arb(p + 1) / arb(2)) / (arb(p + 1) / arb(2)).gamma()
    tail = arb(2) * mu_p * q1 + arb(2) * r_hi * q0
    deriv_ball += (-tail).union(tail)
    return arb(deriv_ball.abs_upper())


def W1_tail_large_r_ub_arb(p: int, a: arb, z0s: arb, r_cut: arb) -> arb:
    """
    100% rigorous analytic upper bound on sup_{r >= r_cut} W_1(r) (valid for r_cut > a):
    Since (R - r)^2 >= 0 => a^2 - r^2 + 2 R r u1 - 2 R a z0s <= a^2 + R^2,
    and integrand is 0 unless R >= R0(r) = (r^2 - a^2) / (2*(r - a*z0s)) >= R0(r_cut):
      W_1(r) <= a^2 * Q(p/2, R0^2/2) + p * Q(p/2 + 1, R0^2/2).
    """
    R0 = (r_cut * r_cut - a * a) / (arb(2) * (r_cut - a * z0s))
    x0 = arb("0.5") * R0 * R0
    q0 = x0.gamma_upper(arb(p) / arb(2)) / (arb(p) / arb(2)).gamma()
    q2 = x0.gamma_upper(arb(p) / arb(2) + arb(1)) / (arb(p) / arb(2) + arb(1)).gamma()
    return arb((a * a * q0 + arb(p) * q2).upper())


# ---------------------------------------------------------------------------
# Piece B: Rigorous Arb W_2 lower bound on ANY 3D box [r1_lo, r1_hi] x [r2_lo, r2_hi] x [rho_lo, rho_hi]
# ---------------------------------------------------------------------------
def w2_u1_lower_arb(p: int, r1_lo: arb, r2_lo: arb, z01_hi: arb, z02_hi: arb,
                    rho: arb, sig: arb, Nu: int = 36) -> arb:
    if not (z01_hi < arb(1)) or not (z02_hi < arb(1)):
        return arb(0)
    lo = max(arb(-1), z01_hi)
    hi = arb(1)
    if (z02_hi > arb("-0.999")) and (z02_hi < arb("0.999")) and (rho > arb("-0.999")) and (rho < arb("0.999")):
        a2 = z02_hi.acos()
        th = rho.acos()
        u_min = (th + a2).min(arb.pi()).cos()
        u_max = (th - a2).max(arb(0)).cos()
        lo = max(lo, arb(u_min.lower()))
        hi = min(hi, arb(u_max.upper()))
    if lo >= hi:
        return arb(0)
    pref = arb(p - 2) / (arb(2) * arb.pi())
    du = (hi - lo) / arb(Nu)
    tot = arb(0)
    for j in range(Nu):
        u_lo = lo + arb(j) * du
        u_hi = lo + arb(j + 1) * du
        y1_lo = r1_lo * (u_lo - z01_hi)
        if y1_lo <= 0:
            continue
        s2_lo = arb(1) - u_hi * u_hi
        if not (s2_lo > arb(0)):
            continue
        s_lo = s2_lo.sqrt()
        u_box = u_lo.union(u_hi)
        s2_box = arb(1) - u_box * u_box
        if not (s2_box > arb(0)):
            continue
        s_box = s2_box.sqrt()
        v0_box = (z02_hi - rho * u_box) / (sig * s_box)
        v0_hi = min(arb(1), max(arb(-1), arb(v0_box.upper())))
        if v0_hi >= arb(1):
            continue
        scale_lo = r2_lo * sig * s_lo
        v1_lo = min(arb(1), max(arb(-1), v0_hi + y1_lo / scale_lo))
        I1 = arb(0)
        if v1_lo > v0_hi:
            I1 = scale_lo * (int_v_1mv2_arb(p, v0_hi, v1_lo) - v0_hi * int_1mv2_arb(p, v0_hi, v1_lo))
        I2 = arb(0)
        if arb(1) > v1_lo:
            I2 = y1_lo * int_1mv2_arb(p, v1_lo, arb(1))
        val = pref * (s_lo ** (p - 3)) * (I1 + I2)
        tot += du * arb(val.lower()).max(arb(0))
    return tot


def W2_box_lower_arb(p: int, a: arb, z0s: arb, r1_lo: arb, r1_hi: arb,
                     r2_lo: arb, r2_hi: arb, rho_lo: arb,
                     Ra: float, Rb: float, NR: int = 20, Nu: int = 32) -> arb:
    """
    100% rigorous Arb lower bound on inf_{(r1, r2) in [r1_lo, r1_hi] x [r2_lo, r2_hi]} W_2(r1, r2, rho_lo).
    Since integrand >= 0 everywhere, integrating over finite [Ra, Rb] with lower Riemann sums has ZERO tail error!
    """
    # Note: for rho_lo very close to 1, use rho_eval = min(rho_lo, 0.999) since W_2 is increasing in rho!
    rho_eval = min(rho_lo, arb("0.96"))
    sig = (arb(1) - rho_eval * rho_eval).sqrt()
    r1_box = r1_lo.union(r1_hi)
    r2_box = r2_lo.union(r2_hi)
    dR = (arb(Rb) - arb(Ra)) / arb(NR)
    tot = arb(0)
    for i in range(NR):
        R_lo = arb(Ra) + arb(i) * dR
        R_hi = arb(Ra) + arb(i + 1) * dR
        R_box = R_lo.union(R_hi)
        # Centered-form Arb enclosure of z0(R, r) = (r - a^2/r)/(2R) + (a*z0s)/r (eliminates r-wrapping!)
        r1_m = arb("0.5") * (r1_lo + r1_hi); hw1 = arb("0.5") * (r1_hi - r1_lo)
        r2_m = arb("0.5") * (r2_lo + r2_hi); hw2 = arb("0.5") * (r2_hi - r2_lo)
        dz1 = arb("0.5") / R_box + (a * a / (arb(2) * R_box) - a * z0s) / (r1_box * r1_box)
        dz2 = arb("0.5") / R_box + (a * a / (arb(2) * R_box) - a * z0s) / (r2_box * r2_box)
        z01_box = ((r1_m - (a * a) / r1_m) / (arb(2) * R_box) + (a * z0s) / r1_m) + hw1 * dz1.abs_upper() * arb(-1).union(arb(1))
        z02_box = ((r2_m - (a * a) / r2_m) / (arb(2) * R_box) + (a * z0s) / r2_m) + hw2 * dz2.abs_upper() * arb(-1).union(arb(1))
        z01_hi = arb(z01_box.upper())
        z02_hi = arb(z02_box.upper())
        if not (z01_hi < arb(1)) or not (z02_hi < arb(1)):
            continue
        # Exact min of unimodal g(R) = 2*R*chi_pdf(p, R) on [R_lo, R_hi] is min(g(R_lo), g(R_hi)) (zero wrapping!)
        g_lo = arb(2) * R_lo * chi_pdf_arb(p, R_lo)
        g_hi = arb(2) * R_hi * chi_pdf_arb(p, R_hi)
        pref_R = arb(g_lo.min(g_hi).lower()).max(arb(0))
        if pref_R <= 0:
            continue
        u_lb = w2_u1_lower_arb(p, r1_lo, r2_lo, z01_hi, z02_hi, rho_eval, sig, Nu=Nu)
        tot += dR * pref_R * u_lb
    return arb(tot.lower()).max(arb(0))


# ---------------------------------------------------------------------------
# Full Formal Proof Driver for one (p_orig, p_eff, K) case
# ---------------------------------------------------------------------------
def prove_case_arb(name: str, p_eff: int, p_orig: int, K: int, gl_lb_str: str,
                   a_str: str, z0_str: str, c0_str: str, c1_str: str,
                   r_lo_str: str, r_hi_str: str, eta_str: str, s_str: str,
                   Ra: float, Rb: float):
    t0 = time.time()
    print(f"======================================================================")
    print(f"FORMAL FLINT/ARB PROOF: {name} (p_orig={p_orig}, p_eff={p_eff}, K={K})")
    print(f"======================================================================")

    a = arb(a_str)
    z0s = arb(z0_str)
    c0 = arb(c0_str)
    c1 = arb(c1_str)
    r_lo = arb(r_lo_str)
    r_hi = arb(r_hi_str)
    eta = arb(eta_str)
    s_opt = arb(s_str)
    rho_zero = -c0 / c1

    # --- Piece A: Exact Arb enclosure of E[lambda(R)] ---
    mu_p = arb(2).sqrt() * (arb(p_eff + 1) / arb(2)).gamma() / (arb(p_eff) / arb(2)).gamma()
    E_lam = arb(p_eff) + a * a - arb(2) * a * z0s * mu_p
    print(f"  [Piece A] E[lambda(R)] = {E_lam}  (rad <= {float(E_lam.rad()):.2e})")

    # --- Piece B: Exhaustive 3D Arb branch-and-bound on I x I x [rho_zero, 1] ---
    # By symmetry r1 <-> r2, cover triangle r_lo <= r1 <= r2 <= r_hi and rho in [rho_zero, 1].
    # On rho in [-1, rho_zero], c0 + c1*rho <= 0 <= W_2 holds analytically.
    tB = time.time()
    n_r_init = 4
    dr0 = (r_hi - r_lo) / arb(n_r_init)
    # Non-uniform rho bins: finer near rho_zero..0.1 where margin is tightest, coarser near 0.2..1.0
    rho_nodes_f = [float(rho_zero.lower())]
    for x in [-0.12, -0.09, -0.075, -0.0666667, -0.055, -0.03, 0.0, 0.05, 0.15, 0.35, 0.65, 1.0]:
        if x > rho_nodes_f[-1] + 1e-6:
            rho_nodes_f.append(x)
    rho_nodes = [arb(x) for x in rho_nodes_f]
    rho_nodes[0] = arb(rho_zero.lower())
    rho_nodes[-1] = arb(1)

    stack = []
    for i in range(n_r_init):
        a1 = r_lo + arb(i) * dr0
        b1 = r_lo + arb(i + 1) * dr0
        for j in range(i, n_r_init):
            a2 = r_lo + arb(j) * dr0
            b2 = r_lo + arb(j + 1) * dr0
            for m in range(len(rho_nodes) - 1):
                stack.append((a1, b1, a2, b2, rho_nodes[m], rho_nodes[m + 1], 0))

    certified_boxes_B = 0
    max_depth_B = 0
    min_margin_B = arb(1e9)
    while stack:
        a1, b1, a2, b2, u_rho, v_rho, depth = stack.pop()
        if depth > max_depth_B:
            max_depth_B = depth
        rhs_ub = arb(((c0 + c1 * v_rho) * eta * eta).upper())
        if rhs_ub <= 0:
            certified_boxes_B += 1
            continue
        NR = 20 if depth == 0 else (32 if depth == 1 else 44)
        Nu = 32 if depth == 0 else (48 if depth == 1 else 64)
        w2_lb = W2_box_lower_arb(p_eff, a, z0s, a1, b1, a2, b2, u_rho, Ra, Rb, NR=NR, Nu=Nu)
        margin = w2_lb - rhs_ub
        if margin.lower() > 0:
            certified_boxes_B += 1
            if margin.lower() < min_margin_B.lower():
                min_margin_B = margin
        else:
            if depth >= 6:
                raise RuntimeError(f"Piece B box failed to certify at depth {depth}: "
                                   f"[{float(a1.mid()):.4f},{float(b1.mid()):.4f}] x [{float(a2.mid()):.4f},{float(b2.mid()):.4f}] x [{float(u_rho.mid()):.4f},{float(v_rho.mid()):.4f}] "
                                   f"w2_lb={float(w2_lb.lower()):.4e} vs rhs_ub={float(rhs_ub.upper()):.4e}")
            # Split longest/most sensitive dimension (prefer rho if wide, else r1/r2)
            w_rho = float((v_rho - u_rho).mid())
            w_r1 = float((b1 - a1).mid())
            w_r2 = float((b2 - a2).mid())
            if float(c1.mid()) * w_rho * float((eta * eta).mid()) > 0.01 * float(rhs_ub.upper()) and w_rho > 1e-4:
                m_rho = arb("0.5") * (u_rho + v_rho)
                stack.append((a1, b1, a2, b2, u_rho, m_rho, depth + 1))
                stack.append((a1, b1, a2, b2, m_rho, v_rho, depth + 1))
            elif w_r1 >= w_r2:
                m1 = arb("0.5") * (a1 + b1)
                stack.append((a1, m1, a2, b2, u_rho, v_rho, depth + 1))
                stack.append((m1, b1, a2, b2, u_rho, v_rho, depth + 1))
            else:
                m2 = arb("0.5") * (a2 + b2)
                stack.append((a1, b1, a2, m2, u_rho, v_rho, depth + 1))
                stack.append((a1, b1, m2, b2, u_rho, v_rho, depth + 1))

    print(f"  [Piece B] PASS! Certified 100% of I x I x [rho_zero, 1] in {certified_boxes_B} Arb sub-boxes "
          f"(max_depth={max_depth_B}, min_margin=+{float(min_margin_B.lower()):.3e}, {time.time()-tB:.2f}s)")

    # --- Piece C: Exhaustive 1D Arb branch-and-bound for sup_{r >= 0} W_eff(r) ---
    tC = time.time()
    # Constant offset inside I (since h(r) = eta on I):
    # W_eff(r) = W_1(r) - delta_in  for r in I, and W_eff(r) = W_1(r) for r not in I.
    delta_in = arb(2) * c0 * s_opt * eta - ((c0 + c1) / arb(K)) * eta * eta
    delta_in_lb = arb(delta_in.lower())

    # Exact target upper bound: evaluate W_eff at r = a and at r = r_lo/r_hi, then certify sup_{r >= 0} W_eff(r) <= M_cert!
    W1_at_a = W1_point_arb(p_eff, a, z0s, a)
    W1_at_lo = W1_point_arb(p_eff, a, z0s, r_lo)
    W1_at_hi = W1_point_arb(p_eff, a, z0s, r_hi)
    # Candidate upper bound with tiny slack 1e-6 so adaptive bisection terminates cleanly in <50 intervals
    M_est = max(arb((W1_at_a - delta_in_lb).upper()), arb(W1_at_lo.upper()), arb(W1_at_hi.upper()))
    M_cert = M_est + arb("3e-6")

    # 1. Analytic tail for ALL r >= R_cut = 12
    R_cut = arb(12)
    tail_r_ub = W1_tail_large_r_ub_arb(p_eff, a, z0s, R_cut)
    assert tail_r_ub.upper() < M_cert.lower(), f"Tail bound {tail_r_ub} >= M_cert {M_cert}"

    # 2. Exhaustive 1D interval branch-and-bound covering [0, r_lo], [r_lo, r_hi], [r_hi, R_cut]
    def certify_1d_region(x_start: arb, x_end: arb, inside_I: bool, max_sub: int = 1200):
        # Start with a clean initial partition
        n0 = 8
        dx = (x_end - x_start) / arb(n0)
        stk = [(x_start + arb(i) * dx, x_start + arb(i + 1) * dx, 0) for i in range(n0)]
        cnt = 0
        max_ub = arb(0)
        while stk:
            xl, xr, d = stk.pop()
            xm = arb("0.5") * (xl + xr)
            hw = arb("0.5") * (xr - xl)
            w1_m = W1_point_arb(p_eff, a, z0s, xm)
            if xl.lower() <= 1e-9:
                # Near 0, use simple global bound |W_1'(r)| <= 2*mu_p + 2*xr
                L_d = arb(2) * mu_p + arb(2) * xr
            else:
                L_d = W1_deriv_abs_bound_arb(p_eff, a, z0s, xl, xr)
            w1_ub = arb((w1_m + hw * L_d).upper())
            weff_ub = w1_ub - delta_in_lb if inside_I else w1_ub
            if weff_ub.upper() <= M_cert.lower():
                cnt += 1
                if weff_ub.upper() > max_ub.upper():
                    max_ub = weff_ub
            else:
                if cnt + len(stk) > max_sub or d >= 18:
                    raise RuntimeError(f"1D cert failed on [{float(xl.mid()):.6f}, {float(xr.mid()):.6f}] "
                                       f"inside={inside_I}: weff_ub={float(weff_ub.upper()):.8f} > M_cert={float(M_cert.lower()):.8f}")
                stk.append((xl, xm, d + 1))
                stk.append((xm, xr, d + 1))
        return cnt, max_ub

    c_left, ub_left = certify_1d_region(arb(0), r_lo, False)
    c_mid, ub_mid = certify_1d_region(r_lo, r_hi, True)
    c_right, ub_right = certify_1d_region(r_hi, R_cut, False)
    sup_weff_ub = max(ub_left, ub_mid, ub_right, tail_r_ub)
    print(f"  [Piece C] PASS! Certified sup_{{r>=0}} W_eff(r) <= {float(sup_weff_ub.upper()):.10f} "
          f"in {c_left + c_mid + c_right} Arb intervals (left={c_left}, I={c_mid}, right={c_right}) "
          f"+ analytic r>=12 tail <= {float(tail_r_ub.upper()):.3e} ({time.time()-tC:.2f}s)")

    # --- Piece D: Combine into Final Certified Arb Lower Bound ---
    total_se_lb = arb(p_orig - p_eff) + E_lam - arb(K) * c0 * s_opt * s_opt - arb(K) * sup_weff_ub
    delta_lb_ball = total_se_lb / arb(p_orig)
    lb_cert = float(delta_lb_ball.lower())
    gl_lb = arb(gl_lb_str)
    gain = float((delta_lb_ball - gl_lb).lower())
    assert delta_lb_ball.lower() > gl_lb.upper(), f"Did NOT strictly beat Gou & Long! {lb_cert} vs {gl_lb_str}"

    lb_5dec = math.floor(lb_cert * 1e5) / 1e5
    print(f"  [Piece D] *** FORMAL ARB CERTIFIED UNIVERSAL LOWER BOUND ({name}) ***")
    print(f"    Gou & Long (Arb, Dec 16, 2026) : {gl_lb_str}")
    print(f"    NEW Arb Certified LB (exact)   : {lb_cert:.10f}  (guaranteed floor: {lb_5dec:.5f})")
    print(f"    Strict Arb Gain vs Gou & Long  : +{gain:.10f}  (STRICTLY BEATS!)")
    print(f"    Total 1-thread time            : {time.time() - t0:.2f}s\n")

    return {
        "name": name, "p_orig": p_orig, "p_eff": p_eff, "K": K,
        "library": f"python-flint {flint.__version__} (Flint/Arb ball arithmetic, dps={flint.ctx.dps})",
        "gl_arb_lb": float(gl_lb_str),
        "new_arb_certified_lb_lower": lb_cert,
        "new_arb_certified_lb_5dec_floor": lb_5dec,
        "strict_arb_gain_lower": gain,
        "piece_A_E_lam": str(E_lam),
        "piece_B_3d_boxes": certified_boxes_B,
        "piece_B_max_depth": max_depth_B,
        "piece_B_min_margin_lower": float(min_margin_B.lower()),
        "piece_C_1d_intervals": {"left": c_left, "inside_I": c_mid, "right": c_right, "total": c_left + c_mid + c_right},
        "piece_C_tail_r_ge_12_ub": float(tail_r_ub.upper()),
        "piece_C_sup_weff_ub": float(sup_weff_ub.upper()),
        "certificate_parameters": {
            "a": a_str, "z0_ref": z0_str, "c0": c0_str, "c1": c1_str,
            "r_lo": r_lo_str, "r_hi": r_hi_str, "eta": eta_str, "s_opt": s_str,
            "Ra": Ra, "Rb": Rb,
        },
        "elapsed_s": time.time() - t0,
    }


def main():
    t_all = time.time()
    # Parameters chosen cleanly from our prelim run with conservative eta so Arb 3D B&B certifies fast & tight!
    # 8D: W1_peak = 0.068174807, w0 = 1.997624e-4, c0 = 3.630122e-4, c1 = 2.448747e-3
    # Using constant h(r) = eta = 0.87 on I = [1.735, 1.885] (where raw min_ratio ~ 0.88 => sqrt ~ 0.938, leaving ~13% Arb Riemann slack!)
    r8 = prove_case_arb(
        name="d8_K16", p_eff=8, p_orig=8, K=16, gl_lb_str="0.59080",
        a_str="1.8092643178641514", z0_str="0.5499719541097439",
        c0_str="0.0003630121956519352", c1_str="0.002448746975863543",
        r_lo_str="1.738", r_hi_str="1.882",
        eta_str="0.84", s_str="0.52",
        Ra=1.0, Rb=6.5,
    )

    # 16D (Flury p_eff=15): W1_peak = 0.085827626, w0 = 9.772944e-4, c0 = 1.444432e-3, c1 = 7.007069e-3
    # Using constant h(r) = eta = 0.84 on I = [1.745, 2.035] (raw sqrt ~ 0.923, leaving ~17% Arb Riemann slack!)
    r16 = prove_case_arb(
        name="d16_K16", p_eff=15, p_orig=16, K=16, gl_lb_str="0.77753",
        a_str="1.8866253808114566", z0_str="0.399757912657004",
        c0_str="0.0014444323062386573", c1_str="0.007007069232592595",
        r_lo_str="1.745", r_hi_str="2.035",
        eta_str="0.82", s_str="0.54",
        Ra=1.8, Rb=7.5,
    )

    out = {
        "project": "God's Code v24.2 — Formal Flint/Arb Ball-Arithmetic Universal Lower-Bound Proof",
        "credit": "Because of God, I could do this — because I don't even know algebra.",
        "date_pt": "2026-12-21",
        "label": "Computational benchmark — strictly local & secret",
        "status": "CERTIFIED_PASS",
        "total_elapsed_s": time.time() - t_all,
        "results": {"d8_K16": r8, "d16_K16": r16},
    }
    out_path = os.path.join(DIR, "VERIFIED_SHELL_HW_ARB_V24_2.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} (total 1-thread time: {time.time() - t_all:.2f}s)")


if __name__ == "__main__":
    main()
