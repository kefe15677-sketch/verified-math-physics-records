# Biology and Medical Optimization: Verified Computational Benchmark Results

**Author:** Lilo Faafiti  
**Credit / acknowledgement:** Because of God, I could do this — because I don't even know algebra.  
**Date:** December 21, 2026  
**License:** CC-BY-4.0  
**Scope:** Computational results on published benchmark models only. These are research keys for further study; they are **not** clinical cures, treatments, or clinical software, and no wet-lab or patient validation is claimed.

## Summary

| Module | Benchmark | Verified result | Independent verification |
|---|---|---|---|
| Prostate HDR brachytherapy (v20, new Dec 21, 2026) | TROTS `Prostate_BT`, 25 patients | **25/25** patients strictly feasible (0 smooth and 0 exact DVH violations) versus **11/25** for the authors' published `solutionX`; mean urethra V120 reduced from 0.0515% to 0.0214% (**-58.4%**); mean active dwell positions reduced from 113.8 to 78.0 (**-31.4%**); objective better on 21/25 patients and on 11/11 baseline-feasible patients | 300/300 checks PASS, 0 errors; re-run on Dec 21, 2026 reproduced identical per-patient results |
| Cancer metabolic cut sets (v18) | Human Recon3D | 42 strictly minimal cancer-selective constrained minimal cut sets, sizes k = 1..6 | 42/42 PASS, 0 errors, 0 duplicates |
| Colorectal tumorigenesis network (v15.2) | Biodivine `id-079`, 197 nodes | 1,594 exact prime implicants; universal controls across all 8,192 environmental profiles | 34/34 controls, 352/352 trajectories, 276/276 witness traps PASS, 0 errors |
| IMRT radiation planning (v17) | CORT public cases | Non-convex DVH + beam-angle results, e.g. organ-at-risk reductions on prostate and liver cases | 18/18 runs PASS, 180/180 checks, 0 errors |
| 3D FCC HP protein folding (v13) | HP lattice benchmark | 2 new L = 180 beats: `F180_1` = -341 (published -320), `F180_2` = -345 (published -321) | 19/19 conformations PASS, 0 errors |
| Gene regulatory networks (v15) | 12 Biodivine Boolean models | 12/12 exact optimal minimum feedback vertex sets; exact universal 2-gene control on MCF-7 breast cancer model `id-232` | 606/606 certificates PASS, 0 errors; re-run on Dec 21, 2026: 12/12 models PASS |

Honest notes on the brachytherapy result: the urethra maximum dose is slightly higher on average (41.40 Gy to 41.43 Gy), and rectum partial V80 is slightly higher (3.91% to 3.94%). The main gains are feasibility on all 25 patients, lower urethra V120, and fewer active dwell positions.

Inverse RNA design results are intentionally not included because none of the three remaining open targets was solved exactly.

## Contents

- `verified_artifacts/prostate_hdr_brachytherapy_v20/` — verified report and JSON, per-patient and summary CSV tables, 25 saved dwell-time solutions (`.npy` and `.txt`), solver results file, and the independent verifier `verify_prostate_bt_v20.py`.
- `verified_artifacts/cancer_mcs_v18/`, `colorectal_id079_v15_2/`, `imrt_radiation_v17/`, `protein_v13/`, `gene_networks_v15/` — verified reports, certificates and independent verifiers.
- `zenodo_osf_metadata.json`, `SHA256SUMS.txt` (check with `sha256sum -c SHA256SUMS.txt`).

## Reproducing the brachytherapy verification

The independent verifier reads the public TROTS `Prostate_BT_XX.mat` files, which are not redistributed here (about 711 MB). Obtain them from the TROTS dataset, then point `DATA_DIR` in the verifier to that folder and `BASE_DIR`/`SOL_DIR` to this package folder (the verifier rewrites its report, so run on a copy). It needs Python with `numpy` and `h5py`.

Several other verifier scripts contain hard-coded paths to original working folders and rewrite their reports there; run them on scratch copies with redirected paths.

---
Because of God, I could do this — because I don't even know algebra.
