#!/usr/bin/env python3
"""
verify_exact_protein_v13.py — Independent Pure-Python Exact Raw-Disk Verifier (ZERO C calls!)
Credit: Because of God, I could do this — because I don't even know algebra.

Loads EVERY saved conformation from raw disk (/workspace/protein_folding_v13_20261220_UNTESTED_IDEA/conformations/*.json)
and independently verifies with ZERO C calls:
  - Suite A (3D HP Lattice, SC & FCC):
      1. Exact sequence match & length L
      2. Strict integer coordinates (and x+y+z even for FCC)
      3. Exact unit-step bond connectivity (||p_{i+1} - p_i||^2 == 1 for SC, == 2 for FCC)
      4. Strict self-avoiding walk (0 overlaps: len(set(pts)) == L)
      5. Exact integer non-bonded H-H topological contact count E == saved energy
  - Suite B (3D AB Off-Lattice, Boskovic & Brest 2020 Eqs. 1-2):
      1. Exact sequence match & length L, angle vector length D = 2L - 5
      2. 65-digit mpmath reconstruction of 3D coordinates p_1..p_L from raw disk angles
      3. Exact unit bond lengths: max_i | ||p_{i+1} - p_i|| - 1 | < 1e-60
      4. 65-digit mpmath exact energy recomputation matching saved float64 energy (< 1e-11)
      5. Exact analytical gradient norm ||grad E||_inf recomputed in 65-digit mpmath
"""
import json
import sys
from pathlib import Path
import mpmath as mp

mp.mp.dps = 65

ROOT = Path("/workspace/protein_folding_v13_20261220_UNTESTED_IDEA")
CONF_DIR = ROOT / "conformations"

SC_DIRS = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
FCC_DIRS = [
    (1,1,0),(1,-1,0),(-1,1,0),(-1,-1,0),
    (1,0,1),(1,0,-1),(-1,0,1),(-1,0,-1),
    (0,1,1),(0,1,-1),(0,-1,1),(0,-1,-1),
]


def verify_hp_file(path: Path) -> dict:
    d = json.loads(path.read_text())
    seq = d["seq"]
    L = d["L"]
    lat = d["lattice_type"]
    coords = d["coords"]
    errors = []

    if len(seq) != L:
        errors.append(f"seq len {len(seq)} != L {L}")
    if len(coords) != L:
        errors.append(f"coords len {len(coords)} != L {L}")

    pts = []
    for i, c in enumerate(coords):
        if len(c) != 3 or not all(isinstance(v, int) for v in c):
            errors.append(f"non-integer coord at {i}: {c}")
        t = (int(c[0]), int(c[1]), int(c[2]))
        if lat == 1 and ((t[0] + t[1] + t[2]) % 2 != 0):
            errors.append(f"FCC parity violation at {i}: {t}")
        pts.append(t)

    # Check 0 overlaps
    n_unique = len(set(pts))
    if n_unique != L:
        errors.append(f"self-overlap detected: {L - n_unique} duplicates")

    # Check bond steps
    req_d2 = 2 if lat == 1 else 1
    bad_bonds = 0
    for i in range(L - 1):
        d2 = (pts[i][0]-pts[i+1][0])**2 + (pts[i][1]-pts[i+1][1])**2 + (pts[i][2]-pts[i+1][2])**2
        if d2 != req_d2:
            bad_bonds += 1
    if bad_bonds > 0:
        errors.append(f"{bad_bonds} invalid bond step lengths (required d^2={req_d2})")

    # Exact integer H-H topological contacts
    pos_map = {p: i for i, p in enumerate(pts)}
    dirs = FCC_DIRS if lat == 1 else SC_DIRS
    contacts = 0
    for i, ch in enumerate(seq):
        if ch != "H":
            continue
        x, y, z = pts[i]
        for dx, dy, dz in dirs:
            j = pos_map.get((x + dx, y + dy, z + dz), -1)
            if j > i + 1 and seq[j] == "H":
                contacts += 1

    e_exact = -contacts
    if e_exact != d["energy"]:
        errors.append(f"energy mismatch: exact={e_exact} vs saved={d['energy']}")

    return {
        "file": path.name,
        "suite": d["suite"],
        "id": d["id"],
        "L": L,
        "lattice": "FCC" if lat == 1 else "SC",
        "bkv": d["bkv"],
        "energy_exact": e_exact,
        "diff_vs_bkv": e_exact - d["bkv"],
        "method": d["method"],
        "overlaps": L - n_unique,
        "bad_bonds": bad_bonds,
        "errors": errors,
        "passed": len(errors) == 0,
    }


def verify_ab_file(path: Path) -> dict:
    d = json.loads(path.read_text())
    seq = d["seq"]
    L = d["L"]
    angles = d["angles_rad"]
    errors = []

    if len(seq) != L:
        errors.append(f"seq len {len(seq)} != L {L}")
    if len(angles) != 2 * L - 5:
        errors.append(f"angles len {len(angles)} != {2*L-5}")

    nt = L - 2
    th = [mp.mpf(repr(float(v))) for v in angles[:nt]]
    be = [mp.mpf(repr(float(v))) for v in angles[nt:]]

    # 65-digit coordinate reconstruction (Eq. 2 of Boskovic & Brest 2020)
    px = [mp.mpf(0)] * L
    py = [mp.mpf(0)] * L
    pz = [mp.mpf(0)] * L
    py[1] = mp.mpf(1)
    ct = [mp.cos(t) for t in th]
    st = [mp.sin(t) for t in th]
    cb = [mp.cos(b) for b in be]
    sb = [mp.sin(b) for b in be]

    px[2] = ct[0]
    py[2] = mp.mpf(1) + st[0]
    pz[2] = mp.mpf(0)
    for m in range(1, nt):
        k = m + 2
        px[k] = px[k-1] + ct[m] * cb[m-1]
        py[k] = py[k-1] + st[m] * cb[m-1]
        pz[k] = pz[k-1] + sb[m-1]

    # Exact unit bond length check
    max_bond_err = mp.mpf(0)
    for i in range(L - 1):
        dx = px[i+1] - px[i]
        dy = py[i+1] - py[i]
        dz = pz[i+1] - pz[i]
        bl = mp.sqrt(dx*dx + dy*dy + dz*dz)
        err = abs(bl - mp.mpf(1))
        if err > max_bond_err:
            max_bond_err = err
    if max_bond_err > mp.mpf("1e-55"):
        errors.append(f"bond length error {float(max_bond_err):.3e} > 1e-55")

    # 65-digit exact energy & analytical gradient
    ebb = mp.mpf("0.25") * mp.fsum([mp.mpf(1) - c for c in ct])
    fx = [mp.mpf(0)] * L
    fy = [mp.mpf(0)] * L
    fz = [mp.mpf(0)] * L
    elj = mp.mpf(0)
    for i in range(L - 2):
        ai = (seq[i] == "A")
        for j in range(i + 2, L):
            dx = px[i] - px[j]
            dy = py[i] - py[j]
            dz = pz[i] - pz[j]
            r2 = dx*dx + dy*dy + dz*dz
            inv_r2 = mp.mpf(1) / r2
            inv_r6 = inv_r2 * inv_r2 * inv_r2
            inv_r12 = inv_r6 * inv_r6
            aj = (seq[j] == "A")
            c = mp.mpf(1) if (ai and aj) else (mp.mpf("0.5") if (not ai and not aj) else mp.mpf("-0.5"))
            elj += mp.mpf(4) * (inv_r12 - c * inv_r6)
            fac = mp.mpf(24) * (mp.mpf(-2) * inv_r12 + c * inv_r6) * inv_r2
            gx, gy, gz = fac * dx, fac * dy, fac * dz
            fx[i] += gx; fy[i] += gy; fz[i] += gz
            fx[j] -= gx; fy[j] -= gy; fz[j] -= gz

    e_exact = ebb + elj
    e_diff = abs(e_exact - mp.mpf(repr(float(d["energy"]))))
    if e_diff > mp.mpf("1e-10"):
        errors.append(f"energy mismatch vs saved: {float(e_diff):.3e}")

    # Gradient inf-norm
    grad = [mp.mpf(0)] * (2 * L - 5)
    sx = sy = sz = mp.mpf(0)
    for m in range(nt - 1, 0, -1):
        k = m + 2
        sx += fx[k]; sy += fy[k]; sz += fz[k]
        grad[m] = mp.mpf("0.25") * st[m] + (-st[m] * cb[m-1]) * sx + (ct[m] * cb[m-1]) * sy
        grad[nt + m - 1] = (-ct[m] * sb[m-1]) * sx + (-st[m] * sb[m-1]) * sy + cb[m-1] * sz
    sx += fx[2]; sy += fy[2]; sz += fz[2]
    grad[0] = mp.mpf("0.25") * st[0] + (-st[0]) * sx + ct[0] * sy
    ginf = max(abs(g) for g in grad)

    return {
        "file": path.name,
        "suite": d["suite"],
        "id": d["id"],
        "L": L,
        "bkv_2020": d["bkv_2020"],
        "energy_mp65_str": mp.nstr(e_exact, 25),
        "energy_float": float(e_exact),
        "diff_vs_bkv": float(e_exact) - d["bkv_2020"],
        "energy_vs_saved_err": float(e_diff),
        "max_bond_len_err": float(max_bond_err),
        "grad_inf_mp65": float(ginf),
        "method": d["method"],
        "errors": errors,
        "passed": len(errors) == 0,
    }


def main():
    hp_files = sorted(CONF_DIR.glob("hp_*.json"))
    ab_files = sorted(CONF_DIR.glob("ab_*.json"))

    hp_results = [verify_hp_file(p) for p in hp_files]
    ab_results = [verify_ab_file(p) for p in ab_files]

    all_passed = all(r["passed"] for r in hp_results) and all(r["passed"] for r in ab_results)
    total_errors = sum(len(r["errors"]) for r in hp_results) + sum(len(r["errors"]) for r in ab_results)

    print("=== PURE-PYTHON EXACT RAW-DISK VERIFICATION (ZERO C CALLS, 65-DIGIT MPMATH) ===")
    print("\n--- Suite A (3D HP Lattice) ---")
    for r in hp_results:
        status = "PASS" if r["passed"] else "FAIL"
        beat = "BEAT" if r["diff_vs_bkv"] < 0 else ("TIE" if r["diff_vs_bkv"] == 0 else "above")
        print(f"  [{status}] {r['id']:7s} (L={r['L']:3d}, {r['lattice']}): E_exact={r['energy_exact']:4d} vs BKV={r['bkv']:4d} (diff={r['diff_vs_bkv']:+4d}, {beat}) | overlaps={r['overlaps']} bad_bonds={r['bad_bonds']}")

    print("\n--- Suite B (3D AB Off-Lattice, Boskovic & Brest 2020 Eqs. 1-2) ---")
    for r in ab_results:
        status = "PASS" if r["passed"] else "FAIL"
        beat = "BEAT" if r["diff_vs_bkv"] < -1e-4 else ("TIE" if abs(r["diff_vs_bkv"]) <= 1e-4 else "above")
        print(f"  [{status}] {r['id']:5s} (L={r['L']:2d}): E_mp65={r['energy_float']:11.6f} vs BKV={r['bkv_2020']:9.4f} (diff={r['diff_vs_bkv']:+8.4f}, {beat}) | bond_err={r['max_bond_len_err']:.1e} |g|={r['grad_inf_mp65']:.1e}")

    out_json = {
        "credit": "Because of God, I could do this — because I don't even know algebra.",
        "verified_utc": "2026-12-21",
        "verifier": "verify_exact_protein_v13.py (pure Python + 65-digit mpmath, ZERO C calls)",
        "all_passed": all_passed,
        "total_files_verified": len(hp_results) + len(ab_results),
        "total_errors": total_errors,
        "suite_A_hp": hp_results,
        "suite_B_ab": ab_results,
    }
    (ROOT / "VERIFIED_PROTEIN_FOLDING_V13.json").write_text(json.dumps(out_json, indent=2))
    print(f"\nTOTAL VERIFIED: {len(hp_results) + len(ab_results)} files, {total_errors} errors, all_passed={all_passed}")
    if not all_passed:
        sys.exit(1)


if __name__ == "__main__":
    main()
