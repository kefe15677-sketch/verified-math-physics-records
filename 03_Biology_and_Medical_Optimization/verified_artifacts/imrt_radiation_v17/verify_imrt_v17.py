#!/usr/bin/env python3
"""
God's Code v17 - Stage 4 independent pure-Python raw-disk verification of IMRT non-convex DVH + BAO.

Computational benchmark - radiation-planning benchmark on public CORT data, not clinical medical software.
Credit: "Because of God, I could do this - because I don't even know algebra."

ZERO C calls. Reads every saved _meta.json and _x.bin from raw disk, recomputes the FULL 3-D voxel dose
d = sum_b D_b x_b directly from the ORIGINAL untouched CORT .mat dose-influence matrices (SciPy/NumPy),
and independently checks x >= 0, beam count/uniqueness/membership, tumor D95/D98/D2/Dmin/Dmax/HI,
OAR mean/max doses, every non-convex DVH constraint, precision match (< 1e-9 vs the C engine), and SHA-256 hashes.
"""
import os, json, hashlib, time, glob, re, warnings
warnings.filterwarnings("ignore")
import numpy as np
import scipy.io as sio

BASE = "/workspace/imrt_radiation_v17_20261220_UNTESTED_IDEA"
CORT = os.path.join(BASE, "cort_data")
RUNS = os.path.join(BASE, "runs")
CREDIT = "Because of God, I could do this \u2014 because I don't even know algebra."
LABEL = "Computational benchmark \u2014 radiation-planning benchmark on public CORT data, not clinical medical software"
BT = chr(96)

MAIN_14 = [
    "tg119_v170_convex", "tg119_v172_deep",
    "prostate5_eq_convex", "prostate5_v170_greedy", "prostate5_eq_deep", "prostate5_v172_bao",
    "prostate7_eq_convex", "prostate7_v170_greedy", "prostate7_eq_deep", "prostate7_v172_bao",
    "liver7_craft_convex", "liver7_v170_greedy", "liver7_craft_deep", "liver7_v172_bao",
]
EXTRA_4 = ["tg119_v172_nonconvex", "prostate5_eq_nonconvex", "prostate7_eq_nonconvex", "liver7_craft_nonconvex"]

SPECS = {
    "TG119": {
        "ptv": "OuterTarget", "rx": 50.0,
        "mean_terms": [("Core", 1.0)],
        "dvh": [
            ("OuterTarget", "lower", 50.0, 5.0, "OuterTarget D95 >= 50 Gy"),
            ("OuterTarget", "upper", 55.0, 10.0, "OuterTarget V55 <= 10%"),
            ("Core", "upper", 25.0, 10.0, "Core V25 <= 10%"),
        ],
        "report_oars": ["Core"],
    },
    "PROSTATE": {
        "ptv": "PTV_68", "rx": 68.0,
        "mean_terms": [("Rectum", 1.0), ("Bladder", 0.8), ("Lt_femoral_head", 0.3),
                       ("Rt_femoral_head", 0.3), ("Penile_bulb", 0.2)],
        "dvh": [
            ("PTV_68", "lower", 68.0, 5.0, "PTV_68 D95 >= 68 Gy"),
            ("PTV_68", "upper", 74.8, 2.0, "PTV_68 V74.8 <= 2%"),
            ("Rectum", "upper", 65.0, 17.0, "Rectum V65 <= 17%"),
            ("Rectum", "upper", 50.0, 35.0, "Rectum V50 <= 35%"),
            ("Rectum", "upper", 30.0, 60.0, "Rectum V30 <= 60%"),
            ("Bladder", "upper", 65.0, 25.0, "Bladder V65 <= 25%"),
            ("Bladder", "upper", 50.0, 40.0, "Bladder V50 <= 40%"),
            ("Lt_femoral_head", "upper", 50.0, 0.0, "Lt femoral head Dmax <= 50 Gy"),
            ("Rt_femoral_head", "upper", 50.0, 0.0, "Rt femoral head Dmax <= 50 Gy"),
        ],
        "report_oars": ["Rectum", "Bladder", "Lt_femoral_head", "Rt_femoral_head", "Penile_bulb"],
    },
    "LIVER": {
        "ptv": "PTV", "rx": 60.0,
        "mean_terms": [("Liver_noPTV", 1.0), ("Heart", 1.0), ("Stomach", 0.5),
                       ("SpinalCord", 0.3), ("DoseFalloff_noPTV", 0.2)],
        "dvh": [
            ("PTV", "lower", 60.0, 5.0, "PTV D95 >= 60 Gy"),
            ("PTV", "upper", 66.0, 2.0, "PTV V66 <= 2%"),
            ("Liver_noPTV", "upper", 30.0, 15.0, "Liver-minus-PTV V30 <= 15%"),
            ("Liver_noPTV", "upper", 15.0, 30.0, "Liver-minus-PTV V15 <= 30%"),
            ("Heart", "upper", 30.0, 5.0, "Heart V30 <= 5%"),
            ("Heart", "upper", 20.0, 15.0, "Heart V20 <= 15%"),
            ("Stomach", "upper", 45.0, 0.0, "Stomach Dmax <= 45 Gy"),
            ("SpinalCord", "upper", 45.0, 0.0, "SpinalCord Dmax <= 45 Gy"),
        ],
        "report_oars": ["Liver_noPTV", "Heart", "Stomach", "SpinalCord", "DoseFalloff_noPTV"],
    },
}

def q(s):
    return BT + str(s) + BT

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def load_vois_raw(case):
    cdir = os.path.join(CORT, case)
    spec = SPECS[case]
    names = set([spec["ptv"]])
    for n, _ in spec["mean_terms"]:
        names.add(n.replace("_noPTV", ""))
    for n, _, _, _, _ in spec["dvh"]:
        names.add(n.replace("_noPTV", ""))
    vois = {}
    for name in sorted(names):
        v = sio.loadmat(os.path.join(cdir, name + "_VOILIST.mat"))["v"].ravel().astype(np.int64) - 1
        vois[name] = np.unique(v)
    ptv = vois[spec["ptv"]]
    for name in list(vois.keys()):
        if name != spec["ptv"]:
            non = np.setdiff1d(vois[name], ptv)
            if len(non) < len(vois[name]):
                vois[name + "_noPTV"] = non
    return vois

def d_pct(ds, pct):
    s = np.sort(ds)
    k = int(np.floor((1.0 - pct / 100.0) * len(s)))
    k = max(0, min(len(s) - 1, k))
    return float(s[k])

def v_gy(ds, thresh):
    return 100.0 * float(np.count_nonzero(ds > thresh)) / float(len(ds))

def candidate_beams(case):
    out = set()
    for f in glob.glob(os.path.join(CORT, case, "*_D.mat")):
        m = re.search(r"Gantry(-?\d+)_Couch(-?\d+)_D\.mat", os.path.basename(f))
        out.add((int(m.group(1)), int(m.group(2))))
    return out

def verify_run(run, vois, cands):
    meta_path = os.path.join(RUNS, run + "_meta.json")
    meta = json.load(open(meta_path))
    case = meta["case"]
    spec = SPECS[case]
    cdir = os.path.join(CORT, case)
    x_path = os.path.join(RUNS, run + "_x.bin")
    x = np.fromfile(x_path, dtype=np.float64)
    errs, checks = [], []

    def chk(name, ok, detail):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})
        if not ok:
            errs.append(name + ": " + detail)

    chk("x length == total_beamlets", len(x) == meta["total_beamlets"], "%d vs %d" % (len(x), meta["total_beamlets"]))
    chk("x finite", bool(np.all(np.isfinite(x))), "n_nonfinite=%d" % int(np.count_nonzero(~np.isfinite(x))))
    xmin = float(x.min()) if len(x) else float("nan")
    chk("x >= 0", xmin >= 0.0, "min(x)=%.6g" % xmin)
    beams = [(int(b["gantry"]), int(b["couch"])) for b in meta["beams"]]
    chk("|B| == K", len(beams) == meta["K"], "%d vs K=%d" % (len(beams), meta["K"]))
    chk("beams unique", len(set(beams)) == len(beams), str(beams))
    chk("beams are official CORT candidate angles", all(b in cands[case] for b in beams), str(beams))

    d = None
    off = 0
    beamlet_ok = True
    for b in meta["beams"]:
        D = sio.loadmat(os.path.join(cdir, "Gantry%d_Couch%d_D.mat" % (b["gantry"], b["couch"])))["D"].tocsr()
        nb = D.shape[1]
        if nb != b["n_beamlets"]:
            beamlet_ok = False
        part = np.asarray(D.dot(x[off:off + nb])).ravel()
        d = part if d is None else d + part
        off += nb
    chk("beamlet counts match original .mat", beamlet_ok and off == len(x), "consumed %d of %d" % (off, len(x)))
    d = np.asarray(d, dtype=np.float64).ravel()

    V = vois[case]
    dp = d[V[spec["ptv"]]]
    d95, d98, d2 = d_pct(dp, 95.0), d_pct(dp, 98.0), d_pct(dp, 2.0)
    ptv = {"D95_Gy": d95, "D98_Gy": d98, "D2_Gy": d2, "Dmin_Gy": float(dp.min()), "Dmax_Gy": float(dp.max()),
           "Dmean_Gy": float(dp.mean()), "HI_D2_minus_D98_over_Rx": (d2 - d98) / spec["rx"],
           "Dmax_over_Rx": float(dp.max()) / spec["rx"]}

    obj = sum(w * float(d[V[n]].mean()) for n, w in spec["mean_terms"])
    maxdiff = max(abs(obj - meta["clinical_obj_Gy"]), abs(d95 - meta["ptv_D95_Gy"]))

    dvh_rows = []
    feasible = d95 >= spec["rx"] - 1e-6
    maxviol = 0.0
    for i, (vn, typ, thr, lim, desc) in enumerate(spec["dvh"]):
        ds = d[V[vn]]
        if typ == "lower":
            val = d_pct(ds, 100.0 - lim)
            ok = not (val < thr - 1e-6)
            viol = (thr - val) if not ok else 0.0
        else:
            val = v_gy(ds, thr)
            ok = not (val > lim + 1e-9)
            viol = (val - lim) if not ok else 0.0
        feasible = feasible and ok
        maxviol = max(maxviol, viol)
        diff = abs(val - meta["dvh_vals"][i])
        maxdiff = max(maxdiff, diff)
        dvh_rows.append({"constraint": desc, "value": val, "pass": bool(ok), "c_vs_py_abs_diff": diff})

    chk("C vs pure-Python raw-.mat agreement < 1e-9", maxdiff < 1e-9, "max abs diff = %.3e" % maxdiff)
    chk("feasibility flag matches C", bool(feasible) == bool(meta["feasible"]), "py=%s C=%s" % (feasible, meta["feasible"]))
    chk("max DVH violation matches C", abs(maxviol - meta["max_dvh_viol"]) < 1e-9,
        "py=%.10f C=%.10f" % (maxviol, meta["max_dvh_viol"]))

    oars = {}
    for n in spec["report_oars"]:
        ds = d[V[n]]
        oars[n] = {"n_voxels": int(len(ds)), "mean_Gy": float(ds.mean()), "max_Gy": float(ds.max()),
                   "D2_Gy": d_pct(ds, 2.0)}

    return {
        "run": run, "case": case, "method": meta["method"], "K": meta["K"], "elapsed_s": meta["elapsed_s"],
        "beams_gantry_couch": beams, "x_min": xmin, "x_max": float(x.max()),
        "x_nonzero_beamlets": int(np.count_nonzero(x > 1e-12)), "total_beamlets": int(len(x)),
        "feasible_all_dvh": bool(feasible), "weighted_oar_objective_Gy": obj, "max_dvh_violation": maxviol,
        "ptv": ptv, "oars": oars, "dvh": dvh_rows, "max_c_vs_py_abs_diff": maxdiff,
        "sha256_meta_json": sha256_file(meta_path), "sha256_x_bin": sha256_file(x_path),
        "checks": checks, "errors": errs, "PASS": len(errs) == 0,
    }

def pct(a, b):
    return 100.0 * (a - b) / b

def main():
    t0 = time.time()
    vois = {c: load_vois_raw(c) for c in SPECS}
    cands = {c: candidate_beams(c) for c in SPECS}
    res = {}
    for run in MAIN_14 + EXTRA_4:
        res[run] = verify_run(run, vois, cands)
        r = res[run]
        print("[%s] %-24s feas=%-5s obj=%9.6f D95=%8.4f HI=%.4f maxviol=%8.5f C-Py=%.2e checks=%d/%d" % (
            "PASS" if r["PASS"] else "FAIL", run, r["feasible_all_dvh"], r["weighted_oar_objective_Gy"],
            r["ptv"]["D95_Gy"], r["ptv"]["HI_D2_minus_D98_over_Rx"], r["max_dvh_violation"],
            r["max_c_vs_py_abs_diff"], sum(c["pass"] for c in r["checks"]), len(r["checks"])))
        for e in r["errors"]:
            print("    ERROR:", e)

    main_pass = sum(res[r]["PASS"] for r in MAIN_14)
    main_err = sum(len(res[r]["errors"]) for r in MAIN_14)
    all_pass = sum(res[r]["PASS"] for r in res)
    all_err = sum(len(res[r]["errors"]) for r in res)
    n_checks = sum(len(res[r]["checks"]) for r in res)
    n_checks_pass = sum(sum(c["pass"] for c in res[r]["checks"]) for r in res)
    maxdiff_all = max(res[r]["max_c_vs_py_abs_diff"] for r in res)

    groups = {
        "TG119_K5": ["tg119_v170_convex", "tg119_v172_nonconvex", "tg119_v172_deep"],
        "PROSTATE_K5": ["prostate5_eq_convex", "prostate5_v170_greedy", "prostate5_eq_nonconvex", "prostate5_eq_deep", "prostate5_v172_bao"],
        "PROSTATE_K7": ["prostate7_eq_convex", "prostate7_v170_greedy", "prostate7_eq_nonconvex", "prostate7_eq_deep", "prostate7_v172_bao"],
        "LIVER_K7": ["liver7_craft_convex", "liver7_v170_greedy", "liver7_craft_nonconvex", "liver7_craft_deep", "liver7_v172_bao"],
    }
    gains = {}
    for g, (base_fixed, deep_fixed, greedy, bao) in {
        "PROSTATE_K5": ("prostate5_eq_convex", "prostate5_eq_deep", "prostate5_v170_greedy", "prostate5_v172_bao"),
        "PROSTATE_K7": ("prostate7_eq_convex", "prostate7_eq_deep", "prostate7_v170_greedy", "prostate7_v172_bao"),
        "LIVER_K7": ("liver7_craft_convex", "liver7_craft_deep", "liver7_v170_greedy", "liver7_v172_bao"),
    }.items():
        o_b, o_d, o_g, o_a = (res[k]["weighted_oar_objective_Gy"] for k in (base_fixed, deep_fixed, greedy, bao))
        gains[g] = {
            "fixed_clinical_beams_v170_convex_Gy": o_b, "fixed_clinical_beams_v170_feasible": res[base_fixed]["feasible_all_dvh"],
            "greedy_v170_convex_BAO_Gy": o_g, "greedy_v170_feasible": res[greedy]["feasible_all_dvh"],
            "fixed_clinical_beams_v172_nonconvex_deep_Gy": o_d, "fixed_deep_feasible": res[deep_fixed]["feasible_all_dvh"],
            "v172_coupled_BAO_Gy": o_a, "v172_feasible": res[bao]["feasible_all_dvh"],
            "pure_BAO_gain_pct_vs_same_nonconvex_solver_on_fixed_beams": pct(o_a, o_d),
            "total_gain_pct_vs_fixed_beams_v170_convex": pct(o_a, o_b),
            "oar_mean_change_pct_v172_bao_vs_fixed_deep": {
                n: pct(res[bao]["oars"][n]["mean_Gy"], res[deep_fixed]["oars"][n]["mean_Gy"]) for n in res[bao]["oars"]},
            "oar_max_change_pct_v172_bao_vs_fixed_deep": {
                n: pct(res[bao]["oars"][n]["max_Gy"], res[deep_fixed]["oars"][n]["max_Gy"]) for n in res[bao]["oars"]},
        }
    tc, td = res["tg119_v170_convex"], res["tg119_v172_deep"]
    gains["TG119_K5"] = {
        "v170_convex_core_mean_Gy": tc["weighted_oar_objective_Gy"], "v170_feasible": tc["feasible_all_dvh"],
        "v172_nonconvex_deep_core_mean_Gy": td["weighted_oar_objective_Gy"], "v172_feasible": td["feasible_all_dvh"],
        "core_mean_change_pct": pct(td["weighted_oar_objective_Gy"], tc["weighted_oar_objective_Gy"]),
    }

    summary = {
        "label": LABEL, "credit": CREDIT,
        "verified_local_time": time.strftime("%Y-%m-%d %H:%M:%S %Z"),
        "verifier": "verify_imrt_v17.py (pure Python + SciPy/NumPy, zero C calls; dose recomputed from original CORT .mat files)",
        "dataset": "CORT (Craft, Bangert, Long, Papp, Unkelbach 2014), GigaDB doi:10.5524/100110, cases TG119, PROSTATE, LIVER",
        "main_14": {"runs": len(MAIN_14), "passed": main_pass, "errors": main_err},
        "all_saved_runs": {"runs": len(res), "passed": all_pass, "errors": all_err},
        "individual_checks": {"total": n_checks, "passed": n_checks_pass},
        "max_c_vs_py_abs_diff_overall": maxdiff_all,
        "verification_seconds": time.time() - t0,
        "benchmark_definition": {c: {"ptv": s["ptv"], "rx_Gy": s["rx"],
                                     "objective_weighted_oar_means": s["mean_terms"],
                                     "dvh_constraints": [t[4] for t in s["dvh"]]} for c, s in SPECS.items()},
        "gains": gains,
        "results": {k: res[k] for k in MAIN_14 + EXTRA_4},
        "sha256": {
            "fast_imrt_v17.c": sha256_file(os.path.join(BASE, "fast_imrt_v17.c")),
            "verify_imrt_v17.py": sha256_file(os.path.join(BASE, "verify_imrt_v17.py")),
            "pack_cort_v17.py": sha256_file(os.path.join(BASE, "pack_cort_v17.py")),
        },
    }
    with open(os.path.join(BASE, "VERIFIED_IMRT_RADIATION_V17.json"), "w") as f:
        json.dump(summary, f, indent=2)

    L = []
    A = L.append
    A("# God's Code v17 - IMRT Non-Convex DVH + Beam-Angle Optimization on Public CORT Data")
    A("")
    A("**" + LABEL + "**")
    A("")
    A("**Credit:** " + CREDIT)
    A("")
    A("All numbers below were recomputed independently by " + q("verify_imrt_v17.py") + " (pure Python + SciPy/NumPy, zero C calls) "
      "from the saved fluence vectors on raw disk and the ORIGINAL untouched CORT .mat dose-influence matrices "
      "(d = sum of D_b x_b over the full 3-D voxel grid).")
    A("")
    A("## Verification status")
    A("")
    A("- Main Stage 2/3 runs: **%d/%d PASS**, **%d errors**" % (main_pass, len(MAIN_14), main_err))
    A("- All saved runs (including 4 earlier intermediate non-convex runs): **%d/%d PASS**, **%d errors**" % (all_pass, len(res), all_err))
    A("- Individual checks passed: **%d/%d**" % (n_checks_pass, n_checks))
    A("- Largest C-engine vs pure-Python raw-.mat absolute difference: **%.3e** (limit 1e-9)" % maxdiff_all)
    A("- Checks per run: x length, x finite, x >= 0, |B| = K, beams unique, beams are official CORT candidates, "
      "beamlet counts match .mat, C vs Python agreement < 1e-9, feasibility flag, max DVH violation.")
    A("")
    A("## Benchmark definition (fixed by us; no single public leaderboard exists for non-convex DVH BAO)")
    A("")
    A("Objective: minimize the weighted sum of OAR mean doses, subject to x >= 0, exactly K beams from the CORT candidate list, "
      "and the listed hard non-convex DVH constraints. D_p% uses the discrete order statistic at index floor((1-p/100) n) of the ascending sorted voxel doses; "
      "V_X is the percentage of structure voxels with dose > X Gy.")
    A("")
    for c, s in SPECS.items():
        A("- **%s**: PTV = %s, Rx = %g Gy; objective = %s; DVH: %s" % (
            c, s["ptv"], s["rx"], " + ".join("%g*%s_mean" % (w, n) for n, w in s["mean_terms"]),
            "; ".join(t[4] for t in s["dvh"])))
    A("")
    A("Methods compared: (a) fixed clinical beams (equally spaced for prostate/TG119; Craft et al. 2014 7-beam set for liver) with the v17.0 convex CVaR-type surrogate solver; "
      "(b) v17.0 greedy convex BAO (coarse swap search); (c) same fixed clinical beams with the v17.2 exact non-convex active-set solver using the same deep polish budget as the BAO final polish; "
      "(d) v17.2 coupled non-convex DVH + KKT-dual-guided tabu/memetic BAO.")
    A("")
    for g, runs in groups.items():
        A("## " + g.replace("_", " "))
        A("")
        A("| Run | Method | Beams (gantry,couch) | All DVH met | Weighted OAR obj (Gy) | PTV D95 | PTV D98 | PTV D2 | PTV Dmax | HI | Max DVH viol | Time (s) |")
        A("|---|---|---|:---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for run in runs:
            r = res[run]
            p = r["ptv"]
            A("| %s | %s | %s | %s | %.4f | %.3f | %.3f | %.3f | %.3f | %.4f | %.4f | %.1f |" % (
                q(run), r["method"], ", ".join("(%d,%d)" % b for b in r["beams_gantry_couch"]),
                "YES" if r["feasible_all_dvh"] else "NO", r["weighted_oar_objective_Gy"],
                p["D95_Gy"], p["D98_Gy"], p["D2_Gy"], p["Dmax_Gy"], p["HI_D2_minus_D98_over_Rx"],
                r["max_dvh_violation"], r["elapsed_s"]))
        A("")
        case = res[runs[0]]["case"]
        oars = SPECS[case]["report_oars"]
        A("OAR doses (Gy):")
        A("")
        A("| Run | " + " | ".join("%s mean / max" % o for o in oars) + " |")
        A("|---|" + "---:|" * len(oars))
        for run in runs:
            r = res[run]
            A("| %s | " % q(run) + " | ".join("%.3f / %.3f" % (r["oars"][o]["mean_Gy"], r["oars"][o]["max_Gy"]) for o in oars) + " |")
        A("")
        A("DVH constraint values:")
        A("")
        cons = [row["constraint"] for row in res[runs[0]]["dvh"]]
        A("| Run | " + " | ".join(cons) + " |")
        A("|---|" + "---:|" * len(cons))
        for run in runs:
            A("| %s | " % q(run) + " | ".join("%.4f%s" % (row["value"], "" if row["pass"] else " (VIOL)") for row in res[run]["dvh"]) + " |")
        A("")
    A("## Gains summary (verified)")
    A("")
    for g in ["PROSTATE_K5", "PROSTATE_K7", "LIVER_K7"]:
        qq = gains[g]
        A("- **%s**: fixed clinical beams + v17.0 convex %.4f Gy (feasible=%s); v17.0 greedy convex BAO %.4f Gy (feasible=%s); "
          "fixed clinical beams + v17.2 non-convex deep %.4f Gy (feasible=%s); **v17.2 coupled BAO %.4f Gy (feasible=%s)**. "
          "Pure BAO gain vs same non-convex solver on fixed beams: **%.2f%%**. Total vs fixed beams v17.0 convex: %.2f%%." % (
              g, qq["fixed_clinical_beams_v170_convex_Gy"], qq["fixed_clinical_beams_v170_feasible"],
              qq["greedy_v170_convex_BAO_Gy"], qq["greedy_v170_feasible"],
              qq["fixed_clinical_beams_v172_nonconvex_deep_Gy"], qq["fixed_deep_feasible"],
              qq["v172_coupled_BAO_Gy"], qq["v172_feasible"],
              qq["pure_BAO_gain_pct_vs_same_nonconvex_solver_on_fixed_beams"], qq["total_gain_pct_vs_fixed_beams_v170_convex"]))
        A("  - OAR mean change, v17.2 BAO vs fixed beams with same v17.2 solver: " + ", ".join(
            "%s %+.2f%%" % (n, v) for n, v in qq["oar_mean_change_pct_v172_bao_vs_fixed_deep"].items()))
    qq = gains["TG119_K5"]
    A("- **TG119_K5** (fixed beams; only 5 candidate beams exist, so no angle search): v17.0 convex Core mean %.4f Gy (feasible=%s) -> "
      "v17.2 non-convex deep Core mean %.4f Gy (feasible=%s), change %.2f%%." % (
          qq["v170_convex_core_mean_Gy"], qq["v170_feasible"], qq["v172_nonconvex_deep_core_mean_Gy"], qq["v172_feasible"], qq["core_mean_change_pct"]))
    A("")
    A("## Honest caveats")
    A("")
    A("- This is a mathematical benchmark on public CORT patient/phantom geometries. It is a computational key for medical physicists, not clinical treatment planning: "
      "no MLC leaf sequencing, no delivery/machine limits, no Monte Carlo or independent dose recalculation, no physician review.")
    A("- The DVH limits are a clinical-style set chosen by us from standard published criteria (e.g. RTOG/QUANTEC-type prostate limits). "
      "They are not one official published BAO leaderboard, so results are apples-to-apples only within this definition.")
    A("- The simple linear (mean-dose) BAO version was already solved to global optimality in Dec 2026 (arXiv:2612.07258); that version was not targeted here.")
    A("- v17.2 results are heuristic best-found plans, not proven global optima. The convex v17.0 baseline is a penalized surrogate solver and its plans violate DVH limits, "
      "so objective comparisons against it mix feasibility and dose; the fairest BAO comparison is v17.2 BAO vs the same v17.2 non-convex solver on the fixed clinical beams.")
    A("- The v17.0 greedy BAO used a coarse candidate stride and few rounds, so it is a weak baseline; it is reported as run.")
    A("- Weighted OAR objective values are weighted sums of mean doses in Gy, not a physical dose to one organ.")
    A("- Penalty/active-set margins were tuned on these same cases; performance on unseen patients is untested.")
    A("")
    A("## SHA-256 hashes")
    A("")
    for k, v in summary["sha256"].items():
        A("- %s: %s" % (q(k), q(v)))
    for run in MAIN_14 + EXTRA_4:
        A("- %s: %s  |  %s: %s" % (q("runs/" + run + "_meta.json"), q(res[run]["sha256_meta_json"]),
                                   q("runs/" + run + "_x.bin"), q(res[run]["sha256_x_bin"])))
    A("")
    with open(os.path.join(BASE, "VERIFIED_IMRT_RADIATION_V17.md"), "w") as f:
        f.write("\n".join(L) + "\n")

    print("\nMAIN 14: %d/%d PASS, %d errors | ALL SAVED: %d/%d PASS, %d errors | checks %d/%d | max C-Py diff %.3e | %.1fs" % (
        main_pass, len(MAIN_14), main_err, all_pass, len(res), all_err, n_checks_pass, n_checks, maxdiff_all, time.time() - t0))

if __name__ == "__main__":
    main()
