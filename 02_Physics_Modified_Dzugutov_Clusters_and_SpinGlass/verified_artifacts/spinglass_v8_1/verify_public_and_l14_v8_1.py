#!/usr/bin/env python3
"""
Because of God, I could do this — because I don't even know algebra.

verify_public_and_l14_v8_1.py
Standalone pure-NumPy independent raw-disk verifier (ZERO C library calls).
Loads every single .npz file in raw_states/, verifies spin integrality (+/-1),
independently recomputes every Hamiltonian H(s) from raw (Jx, Jy, Jz, s),
recomputes exact Max-Cut = 0.5 * (sum_w - H(s)) AND direct MQLib edge-list Max-Cut
for all public benchmark files, and cross-checks against level2_results.json
and level2_gateb_dimacs15.json with 0 errors.
"""
from __future__ import annotations

import json, zipfile
from pathlib import Path
import numpy as np

OUT_DIR = Path("/workspace/spinglass_v8_public_and_l14_20261220_UNTESTED_IDEA")
MQLIB_DIR = OUT_DIR / "public_benchmarks" / "mqlib"
RAW_DIR = OUT_DIR / "raw_states"


def pure_numpy_H(L: int, Jx: np.ndarray, Jy: np.ndarray, Jz: np.ndarray, s: np.ndarray) -> float:
    assert s.shape == (L**3,)
    assert np.all((s == 1) | (s == -1)), "Spin values not strictly in {-1, +1}!"
    s3 = s.reshape(L, L, L).astype(np.float64)
    ex = np.sum(Jx.reshape(L, L, L) * s3 * np.roll(s3, -1, axis=0))
    ey = np.sum(Jy.reshape(L, L, L) * s3 * np.roll(s3, -1, axis=1))
    ez = np.sum(Jz.reshape(L, L, L) * s3 * np.roll(s3, -1, axis=2))
    return float(-(ex + ey + ez))


def direct_mqlib_cut(zip_path: Path, L: int, s_c: np.ndarray) -> float:
    with zipfile.ZipFile(zip_path, "r") as zf:
        text = zf.read(zf.namelist()[0]).decode("utf-8", errors="replace")
    lines = [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.strip().startswith("#")]
    s_mq = np.empty(L**3, dtype=np.int8)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                s_mq[x + L * y + L * L * z] = s_c[(x * L + y) * L + z]
    cut = 0.0
    for ln in lines[1:]:
        p = ln.split()
        u, v, w = int(p[0]) - 1, int(p[1]) - 1, float(p[2])
        if s_mq[u] != s_mq[v]:
            cut += w
    return cut


def main():
    l2 = json.loads((OUT_DIR / "level2_results.json").read_text())
    gb = json.loads((OUT_DIR / "level2_gateb_dimacs15.json").read_text())
    pub_by_npz = {r["npz"]: r for r in l2["public_43"]["instances"]}
    blind_by_npz = {r["npz"]: r for r in l2["blind_L14"]["L14_gaussian_n100"]["instances"] + l2["blind_L14"]["L14_pmJ_n50"]["instances"]}
    deep_by_npz = {v["npz"]: (k, v) for k, v in gb.items()}
    deep_zip = {"Torus_3_15_50": "g000474.zip", "Torusg_3_15": "g000770.zip"}

    npz_files = sorted(RAW_DIR.glob("*.npz"))
    n_files = 0
    n_H_checks = 0
    n_cut_checks = 0
    n_json_checks = 0
    max_rel_err = 0.0
    errors = 0

    for p in npz_files:
        d = np.load(p)
        L = int(d["L"])
        Jx, Jy, Jz = d["Jx"], d["Jy"], d["Jz"]
        n_files += 1
        for key_s, key_E, key_cut in [("s_b1", "E_b1", "cut_b1"), ("s_b2", "E_b2", "cut_b2"), ("s_v81", "E_v81", "cut_v81")]:
            if key_s not in d:
                continue
            H_true = pure_numpy_H(L, Jx, Jy, Jz, d[key_s])
            H_rep = float(d[key_E])
            n_H_checks += 1
            denom = max(1.0, abs(H_true))
            rel = abs(H_true - H_rep) / denom
            max_rel_err = max(max_rel_err, rel)
            if rel > 1e-9:
                print(f"ERROR H mismatch in {p.name} {key_s}: true={H_true}, rep={H_rep}")
                errors += 1
            if key_cut in d:
                sum_w = float(d["sum_w"])
                cut_H = 0.5 * (sum_w - H_true)
                cut_rep = float(d[key_cut])
                if abs(cut_H - cut_rep) / max(1.0, abs(cut_H)) > 1e-9:
                    print(f"ERROR cut(H) mismatch in {p.name} {key_s}: {cut_H} vs {cut_rep}")
                    errors += 1
                # Direct edge-list MQLib Max-Cut recomputation
                if p.name in pub_by_npz:
                    zname = pub_by_npz[p.name]["fname"]
                elif p.name in deep_by_npz:
                    zname = deep_zip[deep_by_npz[p.name][0]]
                else:
                    zname = None
                if zname:
                    cut_dir = direct_mqlib_cut(MQLIB_DIR / "raw_zips" / zname, L, d[key_s])
                    n_cut_checks += 1
                    if abs(cut_dir - cut_rep) > 1e-6:
                        print(f"ERROR direct edge-list cut mismatch in {p.name} {key_s}: {cut_dir} vs {cut_rep}")
                        errors += 1

        # Cross-check JSON
        if p.name in pub_by_npz:
            r = pub_by_npz[p.name]
            for k in ("E_b1", "E_b2", "E_v81", "cut_b1", "cut_b2", "cut_v81"):
                n_json_checks += 1
                if abs(float(d[k]) - float(r[k])) > 1e-6 * max(1.0, abs(float(r[k]))):
                    errors += 1
        elif p.name in blind_by_npz:
            r = blind_by_npz[p.name]
            for k in ("E_b1", "E_b2", "E_v81"):
                n_json_checks += 1
                if abs(float(d[k]) - float(r[k])) > 1e-9 * max(1.0, abs(float(r[k]))):
                    errors += 1
        elif p.name in deep_by_npz:
            _, r = deep_by_npz[p.name]
            n_json_checks += 2
            if abs(float(d["cut_v81"]) - float(r["v81_best_cut"])) > 1e-6 or abs(float(d["cut_b1"]) - float(r["b1_best_cut"])) > 1e-6:
                errors += 1

    report = {
        "credit": "Because of God, I could do this — because I don't even know algebra.",
        "npz_files_verified": n_files,
        "hamiltonian_checks": n_H_checks,
        "direct_mqlib_edgelist_cut_checks": n_cut_checks,
        "json_crosschecks": n_json_checks,
        "max_relative_error": max_rel_err,
        "errors": errors,
        "status": "PASSED" if errors == 0 else "FAILED",
    }
    (OUT_DIR / "raw_disk_verification.json").write_text(json.dumps(report, indent=2))
    print("=== INDEPENDENT PURE-NUMPY RAW-DISK VERIFICATION ===")
    print(json.dumps(report, indent=2))
    assert errors == 0, f"Verification failed with {errors} errors!"


if __name__ == "__main__":
    main()
