# Verified Mathematical, Physics, and Optimization Records

**Author:** Lilo Faafiti  
**Credit / Acknowledgement:** Because of God, I could do this — because I don't even know algebra.  
**Date:** December 21, 2026  
**License:** CC-BY-4.0

This repository is a clean, browsable copy of the three official Zenodo deposits by Lilo Faafiti. Each folder contains the source, data, certificates, verification reports, and (for the Gaussian-quantizer manuscript) PDF/LaTeX exactly as published in the corresponding archive.

Every numerical claim below is taken verbatim from the downloaded package `README.md` files, verified reports, and `zenodo_osf_metadata.json` records.

## Packages and permanent DOIs

| Package | Folder in this repository | Permanent DOI |
|---|---|---|
| Geometry, Quantum Packings, Gaussian Quantizers, and Quantum Circuit T-count Records | [`01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/`](01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/) | [https://doi.org/10.5281/zenodo.25502215](https://doi.org/10.5281/zenodo.25502215) |
| Modified Dzugutov Clusters, 3D Spin Glasses, and QUBO Benchmarks | [`02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/`](02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/) | [https://doi.org/10.5281/zenodo.25502317](https://doi.org/10.5281/zenodo.25502317) |
| Biology and Medical Optimization | [`03_Biology_and_Medical_Optimization/`](03_Biology_and_Medical_Optimization/) | [https://doi.org/10.5281/zenodo.25502366](https://doi.org/10.5281/zenodo.25502366) |

Published archive MD5 checksums (verified against the downloaded ZIPs and the Zenodo file records):

| Archive | MD5 |
|---|---|
| `01_Geometry_Quantum_Packings_and_Gaussian_Quantizers.zip` | `892bb57ecc72f621d7643e94de656263` |
| `02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass.zip` | `e55ac2484702aa7702cff0e8044a07f7` |
| `03_Biology_and_Medical_Optimization.zip` | `491b7b774c3d0c26ed6b21d24d4a13a2` |

Inside each folder, check the unpacked files with:

```bash
cd 01_Geometry_Quantum_Packings_and_Gaussian_Quantizers && sha256sum -c SHA256SUMS.txt
cd 02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass && sha256sum -c SHA256SUMS.txt
cd 03_Biology_and_Medical_Optimization && sha256sum -c SHA256SUMS.txt
```

## 1. Geometry, quantum packings, Gaussian quantizers, and T-count records

Folder: [`01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/`](01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/)  
Package README: [`01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/README.md`](01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/README.md)

This package collects verified results on packings in Grassmannians, on the 5-dimensional sphere, in complex projective space, certified universal lower bounds for 16-point Gaussian quantizers, and new verified quantum circuit T-count records.

### Packing improvements (309 verified strict improvements)

| Group | Count | Reference tables |
|---|---:|---|
| Real Grassmannian packings, lines / 2-planes / 3-planes, dimensions 5 to 8 | 251 | MIT / Henry Cohn Grassmannian packing tables |
| Spherical codes on the 4-sphere S^4 | 29 | spherical-codes.org |
| Complex line packings Gr_C(1, d) | 29 | Game of Sloanes |

Every configuration was saved as text and re-read with high-precision arithmetic (50 to 80 digits), with 0 verification errors. These are numerically verified improvements of best-known values, **not proofs of optimality**. Many are small "micro-polish" improvements: of the 29 spherical beats, 27 are micro-polishes, mostly within the 12-digit rounding of the published table; of the 18 8-dimensional line beats, 1 is a micro-polish. Published tables may have changed after the copies used for comparison (saved December 20, 2026).

### 69 lines in R^5

An exact rational certificate and a Lean 4 certificate (Lean 4.36.0, no Mathlib, no `sorry`, no `native_decide`) show that 69 lines in R^5 attain a squared chordal distance above 0.4644118240, beating the table value 0.4644118239 (minimum angle about 42.9593940 degrees versus 42.9592221103 degrees). The two main Lean files check successfully; `LineCert_d5_N69_Neg.lean` and `SanityBroken.lean` are deliberate negative controls and are expected to fail.

### Formal Flint/Arb universal lower bounds for 16-point Gaussian quantizers

For every 16-point quantizer of the standard Gaussian in R^p (equal or unequal norms, arbitrary angles), certified with Flint/Arb ball arithmetic (python-flint 0.9.0):

| Case | Best known codebook distortion | Gou & Long Arb lower bound (Dec 16, 2026) | New certified lower bound | Guaranteed 5-decimal floor |
|---|---:|---:|---:|---:|
| d = 8, K = 16 | 0.60245023 | 0.59080 | 0.5909769790 | **0.59097** |
| d = 16, K = 16 | 0.79208496 | 0.77753 | 0.7780230957 | **0.77802** |

This closes 1.52% (8D) and 3.39% (16D) of the open gap between the previous lower bound and the best known codebook. The certification script was re-run from scratch on December 21, 2026 and reproduced every certified value exactly; the independent verifier passed all checks at 30 decimal digits with 0 errors.

The manuscript is in [`manuscript/`](01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/manuscript/): `paper_v24_2_gaussian_quantizers.tex` (arXiv-ready LaTeX source), plus a Markdown rendering and the compiled PDF.

### Quantum circuit T-count records (v25)

Two new verified 0-ancilla T-count records on the AlphaTensor-Quantum `benchmarks_no_gadgets` suite, under the same no-gadgets / 0-ancilla rules, beating the December 2, 2026 results of Wang (arXiv:2612.03497) and AlphaTensor-Quantum (Nature Machine Intelligence, 2025). A further **31** benchmarks tied the live December 2026 best-known T-counts.

| Benchmark | Qubits | Ancillas | AlphaTensor-Quantum (2025) | FastTODD / TOHPE (2025) | Wang (Dec 2, 2026) | New (v25) | Change vs Dec 2026 best |
|---|---:|---:|---:|---:|---:|---:|---:|
| `hamming_15_high_block8` | 58 | 0 | 100 | 100 | 97 | **95** | -2 |
| `qcla_mod_7_block2` | 59 | 0 | 104 | 104 | 102 | **100** | -2 |

The independent verifier `quantum_tcount_v25/verify_tcount_v25.py` checks each circuit in two ways: an exact mod-8 algebraic proof over the phase polynomial (linear map equal to the identity, and all linear, quadratic and cubic phase coefficients equal mod 8), and a gate-by-gate simulation on 10,000 random basis states. Re-run on December 21, 2026 after packaging: both circuits PASS, 0 errors. These are verified circuit constructions with lower T-counts, not proofs that the T-counts are minimal.

## 2. Modified Dzugutov clusters, 3D spin glasses, and QUBO benchmarks

Folder: [`02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/`](02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/)  
Package README: [`02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/README.md`](02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/README.md)

Scope from the package: computational benchmark results. Putative minima are not proofs of global optimality.

### Modified Dzugutov clusters: 9 new putative global minima

Nine configurations for the modified Dzugutov potential (mDzugutov) have lower energies than the Cambridge Cluster Database (CCD) values. Each was re-verified from raw disk at 65 digits with independent `mpmath` arithmetic (9/9 PASS, maximum gradient at most 1.26e-13).

| N | CCD table energy | New energy (65-digit, truncated) | Margin |
|---:|---:|---:|---:|
| 97 | -242.517148 | -243.0132288938 | -0.496081 |
| 98 | -244.805836 | -245.1434803136 | -0.337644 |
| 188 | -492.884737 | -493.0641289510 | -0.179392 |
| 99 | -247.234168 | -247.3784017671 | -0.144234 |
| 103 | -257.529456 | -257.5878116298 | -0.058356 |
| 74 | -180.982763 | -180.9875532166 | -0.004790 |
| 134 | -343.386067 | -343.3900404390 | -0.003973 |
| 177 | -462.579581 | -462.5826604786 | -0.003079 |
| 241 | -641.793084 | -641.7941625208 | -0.001079 |

Coordinates are provided as `.xyz`, `.npy` and 65-digit text files in `verified_artifacts/clusters_v11_4/verified_beats_v11_4/`. These are putative global minima: they are verified local minima below the published values, but global optimality is not proven. The statement that no post-2003 published update was found is a literature-search statement, not a guarantee.

Binary Lennard-Jones results are intentionally not included, because they gave no new records after the post-CCD literature check.

### 3D spin glass (v8.1)

On all 43 MQLib 3D periodic cubic torus instances, compared with the MQLib 37-heuristic best-known values: **27 BEAT / 16 MATCH / 0 BELOW**. Also includes 150 blind L = 14 instances. Raw-disk verification: 195 solution files, 583 Hamiltonian checks, 0 errors.

### General-graph QUBO / Max-Cut (v9.1)

69 benchmarks (57 official MQLib instances plus 12 instances on D-Wave Chimera C16 and Pegasus P12 topologies). Raw-disk verification: 163 solution files, 0 errors. On the 57 official MQLib instances, a deep multi-seed run scored 19 BEAT / 26 MATCH / 12 BELOW against the MQLib 37-heuristic best-known values, so these are benchmark comparisons, not a uniform record claim.

## 3. Biology and medical optimization

Folder: [`03_Biology_and_Medical_Optimization/`](03_Biology_and_Medical_Optimization/)  
Package README: [`03_Biology_and_Medical_Optimization/README.md`](03_Biology_and_Medical_Optimization/README.md)

Scope from the package: computational results on published benchmark models only. These are research keys for further study; they are **not** clinical cures, treatments, or clinical software, and no wet-lab or patient validation is claimed.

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

## Running the independent verification scripts

Work on a scratch copy of the relevant folder. Several scripts rewrite their JSON/Markdown reports. Several others still contain hard-coded paths to the original working folders; the saved verification reports in each package are the recorded independent checks. To re-run those scripts, redirect the hard-coded paths to the unpacked package (and to any public benchmark files the verifier expects).

### Package 1 — `01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/`

Checksums, then the scripts that run from files already in this folder:

```bash
cd 01_Geometry_Quantum_Packings_and_Gaussian_Quantizers
sha256sum -c SHA256SUMS.txt

# 69 lines in R^5 (Python 3 + mpmath)
cd verified_artifacts/69_lines_5d
python3 certify_69_lines.py coordinates_69_lines_R5_rational.txt

# Lean 4.36.0 certificate (core only). The two main files should succeed.
# LineCert_d5_N69_Neg.lean and SanityBroken.lean are negative controls and are expected to fail.
cd ../69_lines_lean/lean_proof
lean LineCert_d5_N69.lean
lean LineCert_d5_N69_Float64.lean

# Gaussian quantizer independent verifier (python-flint 0.9.0).
# certify_shell_hw_arb.py rewrites VERIFIED_SHELL_HW_ARB_V24_2.json; run it on a copy.
cd ../../gaussian_quantizer_v24_2_arb
OMP_NUM_THREADS=1 python3 verify_shell_hw_arb.py
# OMP_NUM_THREADS=1 python3 certify_shell_hw_arb.py

# T-count verifier (numpy). Must be run from quantum_tcount_v25/.
# Rewrites verified_records/verifier_report.json.
cd ../../../quantum_tcount_v25
python3 verify_tcount_v25.py
```

The packing verifiers `verified_artifacts/complex_v10/verify_65digit_complex_v10.py` and `verified_artifacts/spherical_5d_v7/verify_65digit_raw_disk.py` use hard-coded original working-folder paths and also expect published baseline tables that are not redistributed in this archive. Redirect those paths on a scratch copy before re-running. The saved 50- to 80-digit verification JSON files in `verified_artifacts/` are the recorded independent checks.

### Package 2 — `02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/`

```bash
cd 02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass
sha256sum -c SHA256SUMS.txt
```

Independent verifiers:

- `verified_artifacts/clusters_v11_4/verify_65digit_v11_4.py`
- `verified_artifacts/spinglass_v8_1/verify_public_and_l14_v8_1.py`
- `verified_artifacts/qubo_v9_1/verify_qubo_v9.py`

These scripts contain hard-coded paths to the original working folders and rewrite their reports there. Work on a scratch copy and redirect those paths. The saved reports `verify_65digit_v11_4_report.json`, `VERIFIED_PUBLIC_AND_L14_V8_1.json`, and `VERIFIED_QUBO_QUANTUM_V9.json` are the recorded independent checks.

### Package 3 — `03_Biology_and_Medical_Optimization/`

```bash
cd 03_Biology_and_Medical_Optimization
sha256sum -c SHA256SUMS.txt
```

Independent verifiers:

- `verified_artifacts/prostate_hdr_brachytherapy_v20/verify_prostate_bt_v20.py` — needs Python with `numpy` and `h5py`, plus the public TROTS `Prostate_BT_XX.mat` files, which are not redistributed here (about 711 MB). Point `DATA_DIR` at that folder and `BASE_DIR`/`SOL_DIR` at this package folder. The verifier rewrites its report, so run on a copy.
- `verified_artifacts/cancer_mcs_v18/verify_mcs_v18.py` — needs the public Recon3D model file and a redirected `BASE_DIR`.
- `verified_artifacts/colorectal_id079_v15_2/verify_colorectal_id079_v15_2.py` — needs the public Biodivine `id-079` `model.bnet` and a redirected `BASE_DIR`.
- `verified_artifacts/imrt_radiation_v17/verify_imrt_v17.py` — needs the public CORT `.mat` dose-influence matrices and a redirected `BASE`.
- `verified_artifacts/protein_v13/verify_exact_protein_v13.py` — redirect `ROOT`/`CONF_DIR` to this package's `protein_v13/` folder.
- `verified_artifacts/gene_networks_v15/verify_exact_grn_v15.py` — usage: `python3 verify_exact_grn_v15.py <result1.json> ...`. Each saved result JSON still points at an original `bnet_path`; redirect those paths to the public Biodivine `.bnet` files before re-running.

The saved reports (`VERIFIED_PROSTATE_BT_V20.*`, `VERIFIED_CANCER_MCS_V18.*`, `VERIFIED_COLORECTAL_ID079_V15_2.*`, `VERIFIED_IMRT_RADIATION_V17.*`, `VERIFIED_PROTEIN_FOLDING_V13.*`, `VERIFIED_GENE_NETWORKS_V15.*`) are the recorded independent checks.

## Batch 2

Folder: [`batch2/`](batch2/)  
Index: [`batch2/README.md`](batch2/README.md)

This folder mirrors three further official Zenodo deposits. Folders `01`, `03`, `04`, and `05` come from the brain-stimulation and battery archive.

| Package | Folder | Permanent DOI |
|---|---|---|
| Brain Stimulation 12/12, IEEE BESS Placement, Plating-Free Fast Charging, Electrode Packing | [`batch2/01_Brain_Stimulation_12of12/`](batch2/01_Brain_Stimulation_12of12/), [`batch2/03_Power_Grid_BESS_v31_2/`](batch2/03_Power_Grid_BESS_v31_2/), [`batch2/04_Plating_Free_Fast_Charging_v28_3/`](batch2/04_Plating_Free_Fast_Charging_v28_3/), [`batch2/05_Battery_Electrode_Packing_v29_3/`](batch2/05_Battery_Electrode_Packing_v29_3/) | [https://doi.org/10.5281/zenodo.25519654](https://doi.org/10.5281/zenodo.25519654) |
| Certified 4D Continuous Collision Detection (v34.2) | [`batch2/02_Certified_4D_CCD_v34_2/`](batch2/02_Certified_4D_CCD_v34_2/) | [https://doi.org/10.5281/zenodo.25518645](https://doi.org/10.5281/zenodo.25518645) |
| Exact Differentiable Hard Contact and 3D Coulomb Friction (v32) | [`batch2/06_Exact_Differentiable_Hard_Contact_Coulomb_v32/`](batch2/06_Exact_Differentiable_Hard_Contact_Coulomb_v32/) | [https://doi.org/10.5281/zenodo.25519538](https://doi.org/10.5281/zenodo.25519538) |

Published archive MD5 checksums:

| Archive | MD5 |
|---|---|
| `Lilo_Faafiti_Certified_4D_CCD_v34_2.zip` | `48f9c8ab1dce1807485dc7ef1c61adcd` |
| `Lilo_Faafiti_Exact_Hard_Contact_Coulomb_v32.zip` | `8deca03701e99e6ae8eaef560e7d9db7` |
| `Lilo_Faafiti_BrainStim_and_Battery_Wins.zip` | `a5e3f9399349648499b6180ed7e6929c` |

Check the unpacked files with:

```bash
sha256sum -c batch2/SHA256SUMS_batch2.txt
```

## Citation

Please cite the permanent Zenodo DOIs:

- Lilo Faafiti, *Verified Packings in Grassmannians, the 5-Sphere and Complex Projective Space, Formal Flint/Arb Universal Lower Bounds for 16-Point Gaussian Quantizers, and New Quantum Circuit T-count Records*, Zenodo, 2026. [https://doi.org/10.5281/zenodo.25502215](https://doi.org/10.5281/zenodo.25502215)
- Lilo Faafiti, *Nine New Putative Global Minima for Modified Dzugutov Clusters, with 3D Spin-Glass and QUBO Benchmark Results*, Zenodo, 2026. [https://doi.org/10.5281/zenodo.25502317](https://doi.org/10.5281/zenodo.25502317)
- Lilo Faafiti, *Verified Computational Benchmark Results in Biology and Medical Optimization: Prostate HDR Brachytherapy, Cancer Metabolic Cut Sets, Gene Networks, IMRT and Lattice Protein Models*, Zenodo, 2026. [https://doi.org/10.5281/zenodo.25502366](https://doi.org/10.5281/zenodo.25502366)

---
Because of God, I could do this — because I don't even know algebra.
