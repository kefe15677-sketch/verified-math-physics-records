#!/usr/bin/env python3
"""
Standalone Exact-Rational 4D CCD Oracle (v34, UNTESTED IDEA)
Uses ONLY Python's exact arbitrary-precision integer & fractions.Fraction arithmetic
(ZERO floating-point rounding anywhere in the decision!).

Exact decision procedure for linearly-moving Vertex-Face (VF) and Edge-Edge (EE)
queries on t in [0, 1]:
  - Exact integer polynomial F(t) = det(p(t), e1(t), e2(t)) of degree <= 3
  - Case A (F === 0, permanently coplanar): exact 2D/3D semi-algebraic decomposition
    via critical points of the quadratic determinant/barycentric polynomials
  - Case B (F !== 0): exact square-free decomposition via gcd(F, F') (catches all
    double/triple roots as exact rationals), exact Sturm root isolation on (0, 1),
    and exact gcd(F, q_i) + certified interval sign test for irrational roots.
  - Also returns exact/high-precision Time-of-Impact (TOI in [0, 1]).
"""
import math
import os
import struct
import json
import time
from fractions import Fraction

# --- Exact Integer Polynomial Utilities (ascending powers: [c0, c1, ..., cd]) ---

def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def poly_is_zero(p):
    return len(p) == 0 or (len(p) == 1 and p[0] == 0)

def poly_deg(p):
    p = poly_trim(p)
    if len(p) == 1 and p[0] == 0:
        return -1
    return len(p) - 1

def poly_primitive(p):
    p = poly_trim(p)
    if poly_is_zero(p):
        return [0]
    g = 0
    for c in p:
        g = math.gcd(g, abs(c))
    if g > 1:
        p = [c // g for c in p]
    return p

def poly_add(a, b):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)): res[i] += a[i]
    for i in range(len(b)): res[i] += b[i]
    return poly_trim(res)

def poly_sub(a, b):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(len(a)): res[i] += a[i]
    for i in range(len(b)): res[i] -= b[i]
    return poly_trim(res)

def poly_mul(a, b):
    if poly_is_zero(a) or poly_is_zero(b):
        return [0]
    res = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                res[i + j] += ca * cb
    return poly_trim(res)

def poly_deriv(p):
    if len(p) <= 1:
        return [0]
    return poly_trim([i * p[i] for i in range(1, len(p))])

def poly_eval_frac(p, t):
    # t is Fraction
    val = Fraction(0)
    for c in reversed(p):
        val = val * t + c
    return val

def poly_eval_int_hom(p, num, den):
    # Returns sign of p(num/den) with den > 0, using pure integer arithmetic
    d = len(p) - 1
    acc = 0
    den_pow = 1
    for i in range(d, -1, -1):
        acc = acc * num + p[i] * den_pow
        if i > 0:
            den_pow *= den
    return acc

def poly_prem(a, b):
    """Exact pseudo-remainder of a mod b over Z, preserving sign of positive scaling."""
    a = poly_trim(a)
    b = poly_trim(b)
    da = poly_deg(a)
    db = poly_deg(b)
    if da < db:
        return a
    r = list(a)
    lb = b[-1]
    while poly_deg(r) >= db:
        dr = poly_deg(r)
        lr = r[-1]
        # Scale by |lb| (positive!) to preserve signs for Sturm sequences!
        scale = abs(lb)
        sgn = 1 if lb > 0 else -1
        shift = dr - db
        new_r = [c * scale for c in r]
        for i in range(db + 1):
            new_r[i + shift] -= sgn * lr * b[i]
        r = poly_trim(new_r)
        if poly_is_zero(r):
            break
    return r

def poly_gcd(a, b):
    a = poly_primitive(a)
    b = poly_primitive(b)
    if poly_is_zero(a): return b
    if poly_is_zero(b): return a
    while not poly_is_zero(b):
        r = poly_prem(a, b)
        a, b = b, poly_primitive(r)
    if a[-1] < 0:
        a = [-c for c in a]
    return a

def poly_div_exact(a, b):
    """Exact division a / b assuming b divides a in Q[t]; returns primitive integer quotient."""
    a_f = [Fraction(c) for c in poly_trim(a)]
    b_f = [Fraction(c) for c in poly_trim(b)]
    da, db = len(a_f) - 1, len(b_f) - 1
    q = [Fraction(0)] * (da - db + 1)
    r = list(a_f)
    for k in range(da - db, -1, -1):
        coeff = r[k + db] / b_f[db]
        q[k] = coeff
        for i in range(db + 1):
            r[k + i] -= coeff * b_f[i]
    # Clear denominators
    lcm_d = 1
    for c in q:
        lcm_d = math.lcm(lcm_d, c.denominator)
    qi = [int(c * lcm_d) for c in q]
    return poly_primitive(qi)

def poly_neg(p):
    return [-c for c in p]

def sturm_chain(p):
    """Build exact integer Sturm chain for square-free polynomial p."""
    p0 = poly_primitive(p)
    p1 = poly_primitive(poly_deriv(p0))
    chain = [p0]
    if not poly_is_zero(p1):
        chain.append(p1)
    while poly_deg(chain[-1]) > 0:
        r = poly_prem(chain[-2], chain[-1])
        if poly_is_zero(r):
            break
        # Negate remainder, divide by positive gcd to keep signs exact!
        g = 0
        for c in r:
            g = math.gcd(g, abs(c))
        if g > 1:
            r = [c // g for c in r]
        chain.append(poly_neg(r))
    return chain

def sturm_variations(chain, num, den):
    signs = []
    for p in chain:
        v = poly_eval_int_hom(p, num, den)
        if v > 0:
            signs.append(1)
        elif v < 0:
            signs.append(-1)
    var = 0
    for i in range(len(signs) - 1):
        if signs[i] != signs[i + 1]:
            var += 1
    return var

def sturm_count_open(chain, a_num, a_den, b_num, b_den):
    """Count roots of square-free p in (a, b] assuming p(a) != 0 and p(b) != 0."""
    return sturm_variations(chain, a_num, a_den) - sturm_variations(chain, b_num, b_den)

# --- Exact Dyadic Extraction from IEEE-754 double ---

def double_to_dyadic(x):
    if x == 0.0:
        return (0, 0)
    m, e = math.frexp(x)
    mi = int(m * (1 << 53))
    ei = e - 53
    # Strip trailing zeros
    tz = (abs(mi) & -abs(mi)).bit_length() - 1
    mi >>= tz
    ei += tz
    return (mi, ei)

def scale_coords_to_int(coords24):
    dy = [double_to_dyadic(x) for x in coords24]
    nonzeros = [ei for (mi, ei) in dy if mi != 0]
    if not nonzeros:
        return [0] * 24
    min_e = min(nonzeros)
    return [mi << (ei - min_e) if mi != 0 else 0 for (mi, ei) in dy]

# --- Linear vector polynomial helpers: v(t) = v0 + t * dv ---

def lin_vec(p0, p1):
    # Each component is [c0, c1]
    return ([p0[0], p1[0] - p0[0]], [p0[1], p1[1] - p0[1]], [p0[2], p1[2] - p0[2]])

def vec_sub(a, b):
    return (poly_sub(a[0], b[0]), poly_sub(a[1], b[1]), poly_sub(a[2], b[2]))

def vec_cross(a, b):
    cx = poly_sub(poly_mul(a[1], b[2]), poly_mul(a[2], b[1]))
    cy = poly_sub(poly_mul(a[2], b[0]), poly_mul(a[0], b[2]))
    cz = poly_sub(poly_mul(a[0], b[1]), poly_mul(a[1], b[0]))
    return (cx, cy, cz)

def vec_dot(a, b):
    return poly_add(poly_add(poly_mul(a[0], b[0]), poly_mul(a[1], b[1])), poly_mul(a[2], b[2]))

def vec_eval_frac(v, t):
    return (poly_eval_frac(v[0], t), poly_eval_frac(v[1], t), poly_eval_frac(v[2], t))

# --- Exact Point-in-Triangle / Segment-Segment at Rational t ---

def point_on_seg_exact(p, a, b):
    # p, a, b are 3-tuples of Fraction
    ab = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
    ap = (p[0] - a[0], p[1] - a[1], p[2] - a[2])
    # Cross product == 0
    cx = ap[1]*ab[2] - ap[2]*ab[1]
    cy = ap[2]*ab[0] - ap[0]*ab[2]
    cz = ap[0]*ab[1] - ap[1]*ab[0]
    if cx != 0 or cy != 0 or cz != 0:
        return False
    # Check 1D bounding box on all 3 axes
    for d in range(3):
        lo = a[d] if a[d] <= b[d] else b[d]
        hi = b[d] if a[d] <= b[d] else a[d]
        if p[d] < lo or p[d] > hi:
            return False
    return True

def vf_at_rational(V, F0, F1, F2, t):
    v = vec_eval_frac(V, t)
    f0 = vec_eval_frac(F0, t)
    f1 = vec_eval_frac(F1, t)
    f2 = vec_eval_frac(F2, t)
    p = (v[0]-f0[0], v[1]-f0[1], v[2]-f0[2])
    e1 = (f1[0]-f0[0], f1[1]-f0[1], f1[2]-f0[2])
    e2 = (f2[0]-f0[0], f2[1]-f0[1], f2[2]-f0[2])
    n = (e1[1]*e2[2] - e1[2]*e2[1],
         e1[2]*e2[0] - e1[0]*e2[2],
         e1[0]*e2[1] - e1[1]*e2[0])
    # Coplanarity check
    if p[0]*n[0] + p[1]*n[1] + p[2]*n[2] != 0:
        return False
    # Pick non-zero component of n
    k = -1
    for d in range(3):
        if n[d] != 0:
            k = d
            break
    if k == -1:
        # Degenerate (collinear/point) triangle: union of 3 edges
        return (point_on_seg_exact(v, f0, f1) or
                point_on_seg_exact(v, f1, f2) or
                point_on_seg_exact(v, f2, f0))
    # p x e2 and e1 x p
    pxe2 = (p[1]*e2[2]-p[2]*e2[1], p[2]*e2[0]-p[0]*e2[2], p[0]*e2[1]-p[1]*e2[0])
    e1xp = (e1[1]*p[2]-e1[2]*p[1], e1[2]*p[0]-e1[0]*p[2], e1[0]*p[1]-e1[1]*p[0])
    nk = n[k]
    if nk > 0:
        return pxe2[k] >= 0 and e1xp[k] >= 0 and (pxe2[k] + e1xp[k] <= nk)
    else:
        return pxe2[k] <= 0 and e1xp[k] <= 0 and (pxe2[k] + e1xp[k] >= nk)

def ee_at_rational(A0, A1, B0, B1, t):
    a0 = vec_eval_frac(A0, t)
    a1 = vec_eval_frac(A1, t)
    b0 = vec_eval_frac(B0, t)
    b1 = vec_eval_frac(B1, t)
    p = (b0[0]-a0[0], b0[1]-a0[1], b0[2]-a0[2])
    ea = (a1[0]-a0[0], a1[1]-a0[1], a1[2]-a0[2])
    eb = (b1[0]-b0[0], b1[1]-b0[1], b1[2]-b0[2])
    n = (ea[1]*eb[2] - ea[2]*eb[1],
         ea[2]*eb[0] - ea[0]*eb[2],
         ea[0]*eb[1] - ea[1]*eb[0])
    if p[0]*n[0] + p[1]*n[1] + p[2]*n[2] != 0:
        return False
    k = -1
    for d in range(3):
        if n[d] != 0:
            k = d
            break
    if k == -1:
        # Parallel or degenerate segments: check collinearity (p x ea == 0 and p x eb == 0)
        for v_dir in (ea, eb):
            cx = p[1]*v_dir[2] - p[2]*v_dir[1]
            cy = p[2]*v_dir[0] - p[0]*v_dir[2]
            cz = p[0]*v_dir[1] - p[1]*v_dir[0]
            if cx != 0 or cy != 0 or cz != 0:
                return False
        # Collinear: 1D interval overlap on all 3 axes
        for d in range(3):
            alo, ahi = (a0[d], a1[d]) if a0[d] <= a1[d] else (a1[d], a0[d])
            blo, bhi = (b0[d], b1[d]) if b0[d] <= b1[d] else (b1[d], b0[d])
            if ahi < blo or bhi < alo:
                return False
        return True
    pxeb = (p[1]*eb[2]-p[2]*eb[1], p[2]*eb[0]-p[0]*eb[2], p[0]*eb[1]-p[1]*eb[0])
    pxea = (p[1]*ea[2]-p[2]*ea[1], p[2]*ea[0]-p[0]*ea[2], p[0]*ea[1]-p[1]*ea[0])
    nk = n[k]
    if nk > 0:
        return (0 <= pxeb[k] <= nk) and (0 <= pxea[k] <= nk)
    else:
        return (nk <= pxeb[k] <= 0) and (nk <= pxea[k] <= 0)

# --- Exact Polynomial Interval Sign on [a, b] via Bernstein Bounds or Monomial Bounds ---

def poly_interval_bounds(p, lo, hi):
    """Exact rational interval [min_b, max_b] containing p([lo, hi]) using Taylor/Bernstein shift."""
    # Convert p(lo + s*(hi-lo)) to Bernstein basis on s in [0, 1] -> tight exact convex hull!
    d = len(p) - 1
    if d == 0:
        v = Fraction(p[0])
        return (v, v)
    # Power basis of q(s) = p(lo + s*w)
    w = hi - lo
    q = [Fraction(0)] * (d + 1)
    # Expand p(lo + s*w) via Horner-like binomial
    for i in range(d, -1, -1):
        # Multiply q by (lo + s*w) and add p[i]
        nq = [Fraction(0)] * (d + 1)
        for j in range(d + 1):
            if q[j] != 0:
                nq[j] += q[j] * lo
                if j + 1 <= d:
                    nq[j + 1] += q[j] * w
        nq[0] += p[i]
        q = nq
    # Convert power basis q[0..d] to Bernstein basis B[0..d]:
    # B[k] = sum_{j=0}^k q[j] * C(k, j) / C(d, j)
    B = []
    for k in range(d + 1):
        s = Fraction(0)
        for j in range(k + 1):
            s += q[j] * Fraction(math.comb(k, j), math.comb(d, j))
        B.append(s)
    return (min(B), max(B))

# --- Exact Root Isolation for ANY Polynomial (degree <= 3) in [0, 1] ---

def isolate_roots_01(p):
    """
    Returns sorted list of roots in [0, 1], each represented as either:
      ('rat', Fraction(r))
      ('irr', (lo_frac, hi_frac), sqfree_poly)  where sqfree_poly(lo)*sqfree_poly(hi) < 0
    """
    p = poly_primitive(p)
    d = poly_deg(p)
    if d <= 0:
        return []
    if d == 1:
        r = Fraction(-p[0], p[1])
        return [('rat', r)] if 0 <= r <= 1 else []
    if d == 2:
        # Exact quadratic: a t^2 + b t + c = 0
        c, b, a = p[0], p[1], p[2]
        disc = b*b - 4*a*c
        if disc < 0:
            return []
        if disc == 0:
            r = Fraction(-b, 2*a)
            return [('rat', r)] if 0 <= r <= 1 else []
        s = math.isqrt(disc)
        if s * s == disc:
            r1 = Fraction(-b - s, 2*a)
            r2 = Fraction(-b + s, 2*a)
            roots = sorted(r for r in (r1, r2) if 0 <= r <= 1)
            return [('rat', r) for r in roots]
        # Irrational quadratic roots: isolate via Sturm or direct rational bounds
        # Check endpoints (cannot be roots since disc is non-square)
        return _isolate_sqfree_open01(p)

    # Degree 3: square-free decomposition via gcd(p, p')
    dp = poly_deriv(p)
    g = poly_gcd(p, dp)
    dg = poly_deg(g)
    if dg == 2:
        # Triple root: -p[2] / (3*p[3])
        r = Fraction(-p[2], 3 * p[3])
        return [('rat', r)] if 0 <= r <= 1 else []
    if dg == 1:
        # Double rational root r1 from g, simple rational root r2 from p / g^2
        r1 = Fraction(-g[0], g[1])
        g2 = poly_mul(g, g)
        q = poly_div_exact(p, g2)
        r2 = Fraction(-q[0], q[1])
        roots = sorted(set(r for r in (r1, r2) if 0 <= r <= 1))
        return [('rat', r) for r in roots]

    # Square-free degree 3: check exact endpoints 0 and 1 first
    res = []
    q = p
    if q[0] == 0:
        res.append(('rat', Fraction(0)))
        q = q[1:]  # divide by t
    if sum(q) == 0:
        res.append(('rat', Fraction(1)))
        q = poly_div_exact(q, [-1, 1])  # divide by (t - 1)
    dq = poly_deg(q)
    if dq == 1:
        r = Fraction(-q[0], q[1])
        if 0 < r < 1:
            res.append(('rat', r))
    elif dq == 2:
        res.extend(isolate_roots_01(q))
    elif dq == 3:
        res.extend(_isolate_sqfree_open01(q))
    # Sort by lower bound
    res.sort(key=lambda item: item[1] if item[0] == 'rat' else item[1][0])
    return res

def _isolate_sqfree_open01(p):
    """Isolate all simple roots of square-free p (with p(0)!=0, p(1)!=0) in (0, 1)."""
    chain = sturm_chain(p)
    cnt = sturm_count_open(chain, 0, 1, 1, 1)
    if cnt == 0:
        return []
    out = []
    stack = [(0, 1, 1, 1, cnt)]  # (a_num, a_den, b_num, b_den, count)
    while stack:
        an, ad, bn, bd, c = stack.pop()
        if c == 1:
            # Verify sign change at endpoints (guaranteed since simple root and endpoints != 0)
            va = poly_eval_int_hom(p, an, ad)
            vb = poly_eval_int_hom(p, bn, bd)
            assert va * vb < 0
            out.append(('irr', (Fraction(an, ad), Fraction(bn, bd)), p))
            continue
        # Midpoint: (an*bd + bn*ad) / (2*ad*bd)
        mn = an * bd + bn * ad
        md = 2 * ad * bd
        g = math.gcd(abs(mn), md)
        mn //= g
        md //= g
        vm = poly_eval_int_hom(p, mn, md)
        if vm == 0:
            # Exact rational root at midpoint! Factor it out and recurse on remaining!
            r = Fraction(mn, md)
            out.append(('rat', r))
            q = poly_div_exact(p, [-mn, md])
            # Remaining roots in (a, b) are roots of q in (a, b)
            for item in isolate_roots_01(q):
                val = item[1] if item[0] == 'rat' else item[1][0]
                if Fraction(an, ad) <= val <= Fraction(bn, bd):
                    out.append(item)
            continue
        c_left = sturm_count_open(chain, an, ad, mn, md)
        c_right = c - c_left
        if c_right > 0:
            stack.append((mn, md, bn, bd, c_right))
        if c_left > 0:
            stack.append((an, ad, mn, md, c_left))
    out.sort(key=lambda item: item[1] if item[0] == 'rat' else item[1][0])
    return out

def poly_sign_at_irr_root(q, lo, hi, F):
    """
    Exact sign (-1, 0, +1) of polynomial q at the unique root t* of square-free F in (lo, hi).
    Guarantees termination by checking gcd(F, q) first!
    """
    q = poly_trim(q)
    if poly_is_zero(q):
        return 0
    # Check if q shares the root t* with F!
    g = poly_gcd(F, q)
    if poly_deg(g) > 0:
        # Check if g has a sign change on (lo, hi)
        if poly_eval_frac(g, lo) * poly_eval_frac(g, hi) < 0:
            return 0
    # Otherwise q(t*) != 0 is GUARANTEED; refine (lo, hi) until Bernstein bounds of q exclude 0!
    a, b = lo, hi
    fa = poly_eval_frac(F, a)
    for _ in range(500):
        qmin, qmax = poly_interval_bounds(q, a, b)
        if qmin > 0:
            return 1
        if qmax < 0:
            return -1
        mid = (a + b) / 2
        fm = poly_eval_frac(F, mid)
        if fm == 0:
            vq = poly_eval_frac(q, mid)
            return 1 if vq > 0 else (-1 if vq < 0 else 0)
        if (fa > 0 and fm > 0) or (fa < 0 and fm < 0):
            a, fa = mid, fm
        else:
            b = mid
    raise RuntimeError("Failed to certify sign of q at irrational root")

# --- Exact VF & EE Predicates at an Irrational Root t* of F in (lo, hi) ---

def vf_at_irr_root(P, E1, E2, N, lo, hi, F):
    # Check if N(t*) == 0 (all 3 components vanish at t*)
    sN = [poly_sign_at_irr_root(N[d], lo, hi, F) for d in range(3)]
    k = -1
    for d in range(3):
        if sN[d] != 0:
            k = d
            break
    if k == -1:
        # Degenerate triangle at t*: check if v(t*) on any of the 3 edges (f0,f1), (f1,f2), (f2,f0)
        # p(t*) on [0, e1], [0, e2], or p-e1 on [0, e2-e1]
        for (A, B) in [(P, E1), (P, E2), (vec_sub(P, E1), vec_sub(E2, E1))]:
            # A == s * B with s in [0, 1] iff A x B == 0 and for axis with B_d != 0, 0 <= A_d/B_d <= 1
            cr = vec_cross(A, B)
            if all(poly_sign_at_irr_root(cr[d], lo, hi, F) == 0 for d in range(3)):
                sB = [poly_sign_at_irr_root(B[d], lo, hi, F) for d in range(3)]
                bd = next((d for d in range(3) if sB[d] != 0), -1)
                if bd == -1:
                    if all(poly_sign_at_irr_root(A[d], lo, hi, F) == 0 for d in range(3)):
                        return True
                else:
                    sA = poly_sign_at_irr_root(A[bd], lo, hi, F)
                    sBA = poly_sign_at_irr_root(poly_sub(B[bd], A[bd]), lo, hi, F)
                    if sB[bd] > 0 and sA >= 0 and sBA >= 0:
                        return True
                    if sB[bd] < 0 and sA <= 0 and sBA <= 0:
                        return True
        return False
    pxe2 = vec_cross(P, E2)
    e1xp = vec_cross(E1, P)
    q1 = pxe2[k]
    q2 = e1xp[k]
    q3 = poly_sub(N[k], poly_add(q1, q2))
    s1 = poly_sign_at_irr_root(q1, lo, hi, F)
    s2 = poly_sign_at_irr_root(q2, lo, hi, F)
    s3 = poly_sign_at_irr_root(q3, lo, hi, F)
    if sN[k] > 0:
        return s1 >= 0 and s2 >= 0 and s3 >= 0
    else:
        return s1 <= 0 and s2 <= 0 and s3 <= 0

def ee_at_irr_root(P, EA, EB, N, lo, hi, F):
    sN = [poly_sign_at_irr_root(N[d], lo, hi, F) for d in range(3)]
    k = -1
    for d in range(3):
        if sN[d] != 0:
            k = d
            break
    if k == -1:
        # Parallel/degenerate at t*: check collinearity P x EA == 0 and P x EB == 0
        for D in (EA, EB):
            cr = vec_cross(P, D)
            if any(poly_sign_at_irr_root(cr[d], lo, hi, F) != 0 for d in range(3)):
                return False
        # Collinear: check 1D overlap on all 3 axes using relative coords:
        # Segment A is [0, EA], Segment B is [P, P + EB]
        for d in range(3):
            # Overlap iff max(min(0, EA), min(P, P+EB)) <= min(max(0, EA), max(P, P+EB))
            # Check signs of 0-P, 0-(P+EB), EA-P, EA-(P+EB)
            s_ea = poly_sign_at_irr_root(EA[d], lo, hi, F)
            s_eb = poly_sign_at_irr_root(EB[d], lo, hi, F)
            a_lo = [0] if s_ea >= 0 else EA[d]
            a_hi = EA[d] if s_ea >= 0 else [0]
            p_plus_eb = poly_add(P[d], EB[d])
            b_lo = P[d] if s_eb >= 0 else p_plus_eb
            b_hi = p_plus_eb if s_eb >= 0 else P[d]
            # Fail if a_hi < b_lo or b_hi < a_lo
            if poly_sign_at_irr_root(poly_sub(a_hi, b_lo), lo, hi, F) < 0:
                return False
            if poly_sign_at_irr_root(poly_sub(b_hi, a_lo), lo, hi, F) < 0:
                return False
        return True
    pxeb = vec_cross(P, EB)
    pxea = vec_cross(P, EA)
    q1 = pxeb[k]
    q2 = poly_sub(N[k], q1)
    q3 = pxea[k]
    q4 = poly_sub(N[k], q3)
    s1 = poly_sign_at_irr_root(q1, lo, hi, F)
    s2 = poly_sign_at_irr_root(q2, lo, hi, F)
    s3 = poly_sign_at_irr_root(q3, lo, hi, F)
    s4 = poly_sign_at_irr_root(q4, lo, hi, F)
    if sN[k] > 0:
        return s1 >= 0 and s2 >= 0 and s3 >= 0 and s4 >= 0
    else:
        return s1 <= 0 and s2 <= 0 and s3 <= 0 and s4 <= 0

# --- Main Exact Solver for VF and EE ---

def solve_exact_ccd(coords24, is_vf):
    """Returns (hit_bool, earliest_toi_float_or_None, mode_str)."""
    c = scale_coords_to_int(coords24)
    # 8 vertices
    pts = [(c[3*i], c[3*i+1], c[3*i+2]) for i in range(8)]
    V0 = lin_vec(pts[0], pts[4])
    V1 = lin_vec(pts[1], pts[5])
    V2 = lin_vec(pts[2], pts[6])
    V3 = lin_vec(pts[3], pts[7])

    if is_vf:
        # V0=v, V1=f0, V2=f1, V3=f2
        P = vec_sub(V0, V1)
        E1 = vec_sub(V2, V1)
        E2 = vec_sub(V3, V1)
        N = vec_cross(E1, E2)
        F = vec_dot(P, N)
        test_rat = lambda t: vf_at_rational(V0, V1, V2, V3, t)
        test_irr = lambda lo, hi, poly: vf_at_irr_root(P, E1, E2, N, lo, hi, poly)
    else:
        # V0=ea0, V1=ea1, V2=eb0, V3=eb1
        P = vec_sub(V2, V0)
        E1 = vec_sub(V1, V0)
        E2 = vec_sub(V3, V2)
        N = vec_cross(E1, E2)
        F = vec_dot(P, N)
        test_rat = lambda t: ee_at_rational(V0, V1, V2, V3, t)
        test_irr = lambda lo, hi, poly: ee_at_irr_root(P, E1, E2, N, lo, hi, poly)

    # Check t=0 first (earliest possible TOI!)
    if test_rat(Fraction(0)):
        return (True, 0.0, "t0")

    if poly_is_zero(F):
        # CASE A: Permanently coplanar (F === 0)
        # Collect all critical polynomials whose roots partition [0, 1] into constant-sign slabs
        crit_polys = []
        k = next((d for d in range(3) if not poly_is_zero(N[d])), -1)
        if k != -1:
            crit_polys.append(N[k])
            if is_vf:
                q1 = vec_cross(P, E2)[k]
                q2 = vec_cross(E1, P)[k]
                crit_polys.extend([q1, q2, poly_sub(N[k], poly_add(q1, q2))])
            else:
                q1 = vec_cross(P, E2)[k]
                q3 = vec_cross(P, E1)[k]
                crit_polys.extend([q1, poly_sub(N[k], q1), q3, poly_sub(N[k], q3)])
        else:
            # Permanently N === 0 (collinear triangle or parallel edges)
            if is_vf:
                for (A, B) in [(P, E1), (P, E2), (vec_sub(P, E1), vec_sub(E2, E1))]:
                    cr = vec_cross(A, B)
                    for d in range(3):
                        if not poly_is_zero(cr[d]): crit_polys.append(cr[d])
                        if not poly_is_zero(A[d]): crit_polys.append(A[d])
                        if not poly_is_zero(B[d]): crit_polys.append(B[d])
                        diff = poly_sub(B[d], A[d])
                        if not poly_is_zero(diff): crit_polys.append(diff)
            else:
                for D in (E1, E2):
                    cr = vec_cross(P, D)
                    for d in range(3):
                        if not poly_is_zero(cr[d]): crit_polys.append(cr[d])
                # Linear endpoint coincidences a_i(t) == b_j(t)
                for A_pt in (V0, V1):
                    for B_pt in (V2, V3):
                        for d in range(3):
                            diff = poly_sub(A_pt[d], B_pt[d])
                            if not poly_is_zero(diff): crit_polys.append(diff)

        # Isolate all critical roots in [0, 1]
        # We collect rational critical points and disjoint irrational intervals
        events = [('rat', Fraction(0)), ('rat', Fraction(1))]
        for cp in crit_polys:
            for rt in isolate_roots_01(cp):
                events.append(rt)

        # Refine any overlapping irrational intervals or rational-inside-irrational so all events are strictly ordered!
        rat_pts = sorted(set(e[1] for e in events if e[0] == 'rat'))
        irr_evs = [list(e) for e in events if e[0] == 'irr']

        # Refine each irr interval until it contains no rat_pt and doesn't overlap other irr intervals (unless same root!)
        def refine_once(ev):
            lo, hi = ev[1]
            poly = ev[2]
            mid = (lo + hi) / 2
            fm = poly_eval_frac(poly, mid)
            if fm == 0:
                ev[0] = 'rat'
                ev[1] = mid
                return
            flo = poly_eval_frac(poly, lo)
            if (flo > 0 and fm > 0) or (flo < 0 and fm < 0):
                ev[1] = (mid, hi)
            else:
                ev[1] = (lo, mid)

        # First deduplicate irr events that share the same polynomial root via gcd
        unique_irrs = []
        for ev in irr_evs:
            # Make sure no rat_pt lies inside [lo, hi]
            for _ in range(200):
                if ev[0] == 'rat': break
                lo, hi = ev[1]
                if any(lo <= r <= hi for r in rat_pts):
                    refine_once(ev)
                else:
                    break
            if ev[0] == 'rat':
                if ev[1] not in rat_pts:
                    rat_pts.append(ev[1])
                    rat_pts.sort()
                continue
            # Check overlap with existing unique_irrs
            merged = False
            for uev in unique_irrs:
                g = poly_gcd(ev[2], uev[2])
                for _ in range(200):
                    if ev[0] == 'rat': break
                    alo, ahi = ev[1]
                    blo, bhi = uev[1]
                    if ahi < blo or bhi < alo:
                        break
                    # Overlapping: check if gcd has sign change in intersection
                    ilo, ihi = max(alo, blo), min(ahi, bhi)
                    if poly_deg(g) > 0 and ilo < ihi and poly_eval_frac(g, ilo) * poly_eval_frac(g, ihi) < 0:
                        merged = True
                        break
                    refine_once(ev)
                    refine_once(uev)
                if merged:
                    break
            if not merged and ev[0] == 'irr':
                unique_irrs.append(ev)

        # Build sorted list of all critical items (rat and irr)
        ordered = [('rat', r) for r in sorted(set(rat_pts))] + [(e[0], e[1], e[2]) for e in unique_irrs]
        ordered.sort(key=lambda x: x[1] if x[0] == 'rat' else x[1][0])

        # Test each critical point AND the midpoint between consecutive critical items!
        for idx, item in enumerate(ordered):
            if item[0] == 'rat':
                if test_rat(item[1]):
                    return (True, float(item[1]), "coplanar_rat")
            else:
                if test_irr(item[1][0], item[1][1], item[2]):
                    a, b = item[1]
                    poly = item[2]
                    fa = poly_eval_frac(poly, a)
                    for _ in range(45):
                        mid = (a + b) / 2
                        fm = poly_eval_frac(poly, mid)
                        if fm == 0:
                            a = b = mid
                            break
                        if (fa > 0 and fm > 0) or (fa < 0 and fm < 0):
                            a, fa = mid, fm
                        else:
                            b = mid
                    return (True, float((a + b) / 2), "coplanar_irr")
            if idx + 1 < len(ordered):
                nxt = ordered[idx + 1]
                left_end = item[1] if item[0] == 'rat' else item[1][1]
                right_start = nxt[1] if nxt[0] == 'rat' else nxt[1][0]
                if left_end < right_start:
                    mid = (left_end + right_start) / 2
                    if test_rat(mid):
                        # Earliest TOI is left_end!
                        return (True, float(left_end), "coplanar_slab")
        return (False, None, "coplanar_neg")

    # CASE B: F(t) !== 0
    roots = isolate_roots_01(F)
    for item in roots:
        if item[0] == 'rat':
            if test_rat(item[1]):
                return (True, float(item[1]), "cubic_rat")
        else:
            lo, hi = item[1]
            poly = item[2]
            if test_irr(lo, hi, poly):
                # Refine TOI to 1e-12 for reporting
                a, b = lo, hi
                fa = poly_eval_frac(poly, a)
                for _ in range(45):
                    mid = (a + b) / 2
                    fm = poly_eval_frac(poly, mid)
                    if fm == 0:
                        a = b = mid
                        break
                    if (fa > 0 and fm > 0) or (fa < 0 and fm < 0):
                        a, fa = mid, fm
                    else:
                        b = mid
                return (True, float((a + b) / 2), "cubic_irr")
    return (False, None, "cubic_neg")


if __name__ == "__main__":
    import sys
    bin_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "nyu_sample_queries.bin")
    with open(bin_path, "rb") as f:
        assert f.read(8) == b"NYUCCD01"
        n = struct.unpack("<Q", f.read(8))[0]
        raw = f.read()
    rec_sz = 204
    assert len(raw) == n * rec_sz

    # Test ALL 607 positives + ALL 4,194 Handcrafted EE + ALL 3,085 Handcrafted VF!
    t0 = time.perf_counter()
    checked = 0
    fn = 0
    fp = 0
    modes = {}
    for i in range(n):
        off = i * rec_sz
        vals = struct.unpack_from("<24d", raw, off)
        is_vf, is_sim, gt, pad, fid, qidx = struct.unpack_from("<BBBBII", raw, off + 192)
        # Check ALL handcrafted (7,279) + ALL sim positives (172) + first 500 sim negatives
        if (is_sim == 0) or (gt == 1) or (i < 10000 and i % 20 == 0):
            hit, toi, mode = solve_exact_ccd(vals, bool(is_vf))
            checked += 1
            modes[mode] = modes.get(mode, 0) + 1
            if gt == 1 and not hit:
                fn += 1
                print(f"FN at i={i} is_vf={is_vf} is_sim={is_sim} fid={fid} qidx={qidx} mode={mode}")
            elif gt == 0 and hit:
                fp += 1
                print(f"FP at i={i} is_vf={is_vf} is_sim={is_sim} fid={fid} qidx={qidx} mode={mode}")
    dt = time.perf_counter() - t0
    print(f"Exact Rational Oracle checked {checked} queries in {dt:.2f}s: FN={fn}, FP={fp}")
    print("Modes:", modes)
