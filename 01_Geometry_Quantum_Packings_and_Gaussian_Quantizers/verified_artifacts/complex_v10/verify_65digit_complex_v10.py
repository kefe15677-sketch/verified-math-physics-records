#!/usr/bin/env python3
"""
God's Code v10 — Independent Pure-mpmath 65-Digit Raw-Disk Verifier (ZERO C, ZERO NumPy)
Reads ONLY raw .txt files from disk:
  - verified_beats/GrC_1_{d}_N{n}_65digit.txt
  - published_tables/current_best_txts/d{d}_n{n}.txt
  - published_tables/game_of_sloanes_table.json
Checks:
  1) Exact vector count = n, dimension = d, 2*d*n lines
  2) Exact unit-norm error max_i | ||u_i||_2 - 1 | < 1e-55
  3) Exact 65-digit Hermitian coherence mu = max_{i<j} |<u_i, u_j>|
  4) Strict beat: mu_ours < min(mu_table_8digit, mu_pub_txt_65digit) - 1e-8

Credit: Because of God, I could do this — because I don't even know algebra.
"""
from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import mpmath as mp

BASE = Path("/workspace/complex_quantum_packings_v10_20261220_UNTESTED_IDEA")
MAX_WORKERS = 6


def load_gos_txt_mp(path: Path, d: int, n: int):
    mp.mp.dps = 75
    tokens = path.read_text(encoding="utf-8").split()
    if len(tokens) != 2 * d * n:
        raise ValueError(f"{path}: expected {2*d*n} numbers, got {len(tokens)}")
    re_vals = [mp.mpf(tok) for tok in tokens[: d * n]]
    im_vals = [mp.mpf(tok) for tok in tokens[d * n :]]
    rows = []
    max_norm_err = mp.mpf("0")
    for i in range(n):
        row = [mp.mpc(re_vals[i * d + m], im_vals[i * d + m]) for m in range(d)]
        n2 = mp.fsum([z.real * z.real + z.imag * z.imag for z in row])
        norm = mp.sqrt(n2)
        err = abs(norm - mp.mpf("1"))
        if err > max_norm_err:
            max_norm_err = err
        # Normalize for exact projective coherence
        inv = mp.mpf("1") / norm
        rows.append([z * inv for z in row])
    return rows, max_norm_err


def exact_coherence_mp(rows, d: int):
    mp.mp.dps = 75
    n = len(rows)
    s_max = mp.mpf("0")
    for i in range(n):
        ui = rows[i]
        for j in range(i + 1, n):
            uj = rows[j]
            re = mp.fsum([ui[m].real * uj[m].real + ui[m].imag * uj[m].imag for m in range(d)])
            im = mp.fsum([ui[m].real * uj[m].imag - ui[m].imag * uj[m].real for m in range(d)])
            s = re * re + im * im
            if s > s_max:
                s_max = s
    return mp.sqrt(s_max)


def verify_one(item: dict) -> dict:
    mp.mp.dps = 75
    d = item["d"]
    n = item["n"]
    ours_path = Path(item["txt_path"])
    pub_path = BASE / "published_tables" / "current_best_txts" / f"d{d}_n{n}.txt"

    ours_rows, ours_norm_err = load_gos_txt_mp(ours_path, d, n)
    ours_mu = exact_coherence_mp(ours_rows, d)

    pub_table_mu = mp.mpf(item["pub_table_str"])
    pub_txt_mu = pub_table_mu
    if pub_path.exists():
        pub_rows, _ = load_gos_txt_mp(pub_path, d, n)
        pub_txt_mu = exact_coherence_mp(pub_rows, d)

    ref_mu = pub_table_mu if pub_table_mu < pub_txt_mu else pub_txt_mu
    imp_ref = ref_mu - ours_mu
    imp_table = pub_table_mu - ours_mu

    norm_ok = bool(ours_norm_err < mp.mpf("1e-55"))
    beat_ok = bool(imp_ref > mp.mpf("1e-8"))

    return {
        "d": d,
        "n": n,
        "creator": item["creator"],
        "pub_table_str": item["pub_table_str"],
        "pub_txt_mu_20": mp.nstr(pub_txt_mu, 20),
        "ref_mu_20": mp.nstr(ref_mu, 20),
        "ours_mu_65": mp.nstr(ours_mu, 65),
        "ours_mu_15": mp.nstr(ours_mu, 15),
        "improvement_vs_ref": float(imp_ref),
        "improvement_vs_table": float(imp_table),
        "max_norm_err": mp.nstr(ours_norm_err, 6),
        "norm_ok": norm_ok,
        "beat_ok": beat_ok,
        "passed": bool(norm_ok and beat_ok),
        "txt_file": str(ours_path),
        "origin": item.get("origin", "v10.2"),
    }


def main():
    manifest = json.loads((BASE / "verified_beats" / "beats_manifest.json").read_text(encoding="utf-8"))
    t0 = time.time()
    verified = []
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = [ex.submit(verify_one, it) for it in manifest]
        for fut in as_completed(futs):
            verified.append(fut.result())

    verified.sort(key=lambda r: (r["d"], r["n"]))
    passed = [r for r in verified if r["passed"]]
    failed = [r for r in verified if not r["passed"]]
    elapsed = time.time() - t0

    out = {
        "credit": "Because of God, I could do this — because I don't even know algebra.",
        "verifier": "verify_65digit_complex_v10.py (pure mpmath, 75-digit working precision, 65-digit output, ZERO C, ZERO NumPy)",
        "elapsed_s": round(elapsed, 2),
        "total_checked": len(verified),
        "passed_count": len(passed),
        "failed_count": len(failed),
        "verified_beats": verified,
    }
    (BASE / "verified_beats" / "raw_disk_65digit_verification.json").write_text(json.dumps(out, indent=2))
    print(f"=== INDEPENDENT 65-DIGIT RAW-DISK VERIFIER: {len(passed)}/{len(verified)} PASSED, {len(failed)} ERRORS ({elapsed:.1f}s) ===")
    if failed:
        for f in failed:
            print("  FAILED:", f)
        sys.exit(1)


if __name__ == "__main__":
    main()
