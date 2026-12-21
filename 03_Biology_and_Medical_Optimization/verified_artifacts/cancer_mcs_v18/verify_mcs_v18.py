"""
Independent Raw-Disk LP Verifier for God's Code v18 Cancer Metabolic cMCS.
Reads untouched, uncompressed BiGG Recon3D.json and results JSON directly from disk.
NO shared solver state, NO cone decomposition, NO compression.
Checks for EVERY cut set K:
  1. Cut validity: max v_BIOMASS_reaction <= 1e-7 (or infeasible)
  2. Strict minimality: for EVERY r in K, max v_BIOMASS_reaction(K minus {r}) > 1e-3
  3. Healthy protection: max v_BIOMASS_maintenance(K) >= 1.0 AND max v_ATPM(K) >= 1.0
  4. Deduplication & SHA-256 checksums of all models, solvers, and results.

Computational benchmark — metabolic-network benchmark, not wet-lab or clinical therapy.
Credit: "Because of God, I could do this — because I don't even know algebra."
"""
import json, time, os, sys, hashlib
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.sparse import csc_matrix
from scipy.optimize import linprog
from multiprocessing import Pool

BASE_DIR = "/workspace/cancer_mcs_v18_20261220_UNTESTED_IDEA"
MODEL_PATH = os.path.join(BASE_DIR, "models", "Recon3D.json")
DEFAULT_RES_PATH = os.path.join(BASE_DIR, "results_v18_2_recon3d.json")

_V = {}

def _init_verifier(model_path):
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    with open(model_path) as f:
        m = json.load(f)
    mets = [x["id"] for x in m["metabolites"]]
    met_idx = {mid: i for i, mid in enumerate(mets)}
    rxns = m["reactions"]
    nm, nr = len(mets), len(rxns)
    rids = [r["id"] for r in rxns]
    rid_to_idx = {rid: j for j, rid in enumerate(rids)}
    lb = np.array([r["lower_bound"] for r in rxns], dtype=float)
    ub = np.array([r["upper_bound"] for r in rxns], dtype=float)
    rows, cols, data = [], [], []
    for j, r in enumerate(rxns):
        for mid, coeff in r["metabolites"].items():
            rows.append(met_idx[mid]); cols.append(j); data.append(coeff)
    S = csc_matrix((data, (rows, cols)), shape=(nm, nr))
    _V.update({
        "nm": nm, "nr": nr, "S": S, "lb": lb, "ub": ub,
        "rid_to_idx": rid_to_idx,
        "bio_r": rid_to_idx["BIOMASS_reaction"],
        "bio_m": rid_to_idx["BIOMASS_maintenance"],
        "atpm": rid_to_idx["ATPM"],
    })

def _max_flux(ko_indices, target_idx):
    nm, nr = _V["nm"], _V["nr"]
    lb2 = _V["lb"].copy(); ub2 = _V["ub"].copy()
    for j in ko_indices:
        lb2[j] = 0.0; ub2[j] = 0.0
    c = np.zeros(nr); c[target_idx] = -1.0
    res = linprog(c, A_eq=_V["S"], b_eq=np.zeros(nm), bounds=list(zip(lb2, ub2)), method="highs")
    if not res.success:
        return 0.0, False
    return float(-res.fun), True

def _verify_one(rec):
    rxns = rec["reactions"]
    ko_idx = [_V["rid_to_idx"][r] for r in rxns]
    # 1) Cut validity on untouched BIOMASS_reaction
    v_bio, _ = _max_flux(ko_idx, _V["bio_r"])
    valid_cut = (v_bio <= 1e-7)
    # 2) Strict minimality: EVERY proper subset K minus {r} must allow cancer growth > 1e-3
    subset_vals = {}
    strictly_minimal = True
    non_minimal_drop = []
    for i, r in enumerate(rxns):
        sub_idx = ko_idx[:i] + ko_idx[i+1:]
        v_sub, _ = _max_flux(sub_idx, _V["bio_r"])
        subset_vals[r] = round(v_sub, 6)
        if v_sub <= 1e-3:
            strictly_minimal = False
            non_minimal_drop.append(r)
    # 3) Protected healthy functions: BIOMASS_maintenance >= 1.0 AND ATPM >= 1.0
    v_maint, _ = _max_flux(ko_idx, _V["bio_m"])
    v_atpm, _ = _max_flux(ko_idx, _V["atpm"])
    healthy_ok = (v_maint >= 1.0) and (v_atpm >= 1.0)
    passed = valid_cut and strictly_minimal and healthy_ok
    return {
        "reactions": rxns,
        "size": len(rxns),
        "passed": passed,
        "valid_cut": valid_cut,
        "v_cancer_biomass": round(v_bio, 9),
        "strictly_minimal": strictly_minimal,
        "non_minimal_drop": non_minimal_drop,
        "min_proper_subset_biomass": round(min(subset_vals.values()), 4) if subset_vals else None,
        "healthy_ok": healthy_ok,
        "v_healthy_maintenance": round(v_maint, 4),
        "v_healthy_atpm": round(v_atpm, 4),
    }

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b''):
            h.update(chunk)
    return h.hexdigest()

def main():
    res_path = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_RES_PATH
    t0 = time.time()
    with open(res_path) as f:
        data = json.load(f)
    recs = data["cmcs"]
    # Deduplication check
    seen = set()
    dups = 0
    for r in recs:
        key = frozenset(r["reactions"])
        if key in seen: dups += 1
        seen.add(key)

    print(f"=== Independent Raw-Disk LP Verification ({len(recs)} cut sets, 6 cores) ===")
    pool = Pool(processes=6, initializer=_init_verifier, initargs=(MODEL_PATH,))
    ver_results = pool.map(_verify_one, recs)
    pool.close(); pool.join()

    passed = [v for v in ver_results if v["passed"]]
    failed = [v for v in ver_results if not v["passed"]]
    by_k_pass = {}
    for v in passed:
        by_k_pass[v["size"]] = by_k_pass.get(v["size"], 0) + 1

    print(f"Verified in {time.time()-t0:.2f}s | PASS: {len(passed)}/{len(ver_results)} | FAIL: {len(failed)} | DUPLICATES: {dups}")
    print("Verified PASS counts by size k:", {k: by_k_pass[k] for k in sorted(by_k_pass)})
    for f_item in failed:
        print("  FAIL:", f_item)

    # Compute SHA-256 checksums of all key artifacts
    files_to_hash = [
        os.path.join(BASE_DIR, "models", "e_coli_core.json"),
        os.path.join(BASE_DIR, "models", "Recon3D.json"),
        os.path.join(BASE_DIR, "stage2_calibration.py"),
        os.path.join(BASE_DIR, "solver_v18_0_baseline.py"),
        os.path.join(BASE_DIR, "solver_v18_2_engine.py"),
        os.path.join(BASE_DIR, "verify_mcs_v18.py"),
        res_path,
    ]
    checksums = {os.path.relpath(p, BASE_DIR): sha256_file(p) for p in files_to_hash if os.path.exists(p)}
    out = {
        "label": "Computational benchmark — metabolic-network benchmark, not wet-lab or clinical therapy",
        "credit": "Because of God, I could do this — because I don't even know algebra.",
        "verified_model": "Recon3D.json (uncompressed, untouched BiGG model)",
        "total_checked": len(ver_results),
        "total_passed": len(passed),
        "total_failed": len(failed),
        "duplicates": dups,
        "pass_by_size": {str(k): by_k_pass[k] for k in sorted(by_k_pass)},
        "checksums_sha256": checksums,
        "details": ver_results,
    }
    out_path = os.path.join(BASE_DIR, "verification_report_v18.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved verification report -> {out_path}")
    if len(failed) > 0 or dups > 0:
        sys.exit(1)

if __name__ == "__main__":
    main()
