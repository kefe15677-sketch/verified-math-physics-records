# Verified Mathematical, Physics, and Optimization Records — Master Scorecard

**Author:** Lilo Faafiti  
**Date:** December 22, 2026  
**Credit / Acknowledgement:** "Because of God, I could do this — because I don't even know algebra."  
**License:** CC-BY-4.0

Every result below is a computational or simulated benchmark result that passed an independent verification check. None is a physical hardware, vehicle, flight or clinical result. Only complete, independently verified results are listed. Results that still have open cases are listed at the bottom under "Not listed yet".

## At a glance

| # | Result | Verified number | Status / permanent record |
|---|---|---|---|
| 1 | Grassmannian, 5-sphere and complex line packings | 309 verified strict improvements | Published — [10.5281/zenodo.25502215](https://doi.org/10.5281/zenodo.25502215) |
| 2 | 69 lines in R^5 | exact + Lean 4 certificate, beats table value | Published — [10.5281/zenodo.25502215](https://doi.org/10.5281/zenodo.25502215) |
| 3 | 16-point Gaussian quantizer lower bounds | 0.59097 (8D), 0.77802 (16D) certified floors | Published — [10.5281/zenodo.25502215](https://doi.org/10.5281/zenodo.25502215) |
| 4 | Quantum circuit T-count | 95 and 100 (previous best 97 and 102) | Published — [10.5281/zenodo.25502215](https://doi.org/10.5281/zenodo.25502215) |
| 5 | Modified Dzugutov clusters | 9 new putative global minima | Published — [10.5281/zenodo.25502317](https://doi.org/10.5281/zenodo.25502317) |
| 6 | 3D spin glass (MQLib) | 27 beat / 16 match / 0 below, 43 instances | Published — [10.5281/zenodo.25502317](https://doi.org/10.5281/zenodo.25502317) |
| 7 | Prostate HDR brachytherapy (TROTS, 25 patients) | 25/25 feasible vs 11/25 published | Published — [10.5281/zenodo.25502366](https://doi.org/10.5281/zenodo.25502366) |
| 8 | Biology: cut sets, gene networks, IMRT, HP folding | all checks PASS, 0 errors | Published — [10.5281/zenodo.25502366](https://doi.org/10.5281/zenodo.25502366) |
| 9 | Certified 4D continuous collision detection | 0 missed / 0 false alarms on 207,279 queries | Published — [10.5281/zenodo.25518645](https://doi.org/10.5281/zenodo.25518645) |
| 10 | Exact differentiable hard contact, 3D Coulomb | 6/6 FBF scenes PASS | Published — [10.5281/zenodo.25519538](https://doi.org/10.5281/zenodo.25519538) |
| 11 | Brain stimulation (NY Head) | 12/12 proven globally optimal | Published — [10.5281/zenodo.25519654](https://doi.org/10.5281/zenodo.25519654) |
| 12 | IEEE 33/69-bus battery placement | 22/22 proven globally optimal | Published — [10.5281/zenodo.25519654](https://doi.org/10.5281/zenodo.25519654) |
| 13 | Plating-free Li-ion fast charging (full DFN) | 6/6 cases PASS | Published — [10.5281/zenodo.25519654](https://doi.org/10.5281/zenodo.25519654) |
| 14 | Battery electrode packing and tortuosity | 5/5 loadings beat references | Published — [10.5281/zenodo.25519654](https://doi.org/10.5281/zenodo.25519654) |
| 15 | Tesla Autopark, noise + slippery pavement (simulated) | robust 87/90 (baseline 0/90) | Published on Zenodo — [zenodo.org/records/25528319](https://zenodo.org/records/25528319) |
| 16 | Optimus-style push-box, noise + friction (simulated) | robust 75/75 (baseline 0/75) | Published on Zenodo — [zenodo.org/records/25528619](https://zenodo.org/records/25528619) |
| 17 | SpaceX Mechazilla booster catch, wind + noise (simulated) | clean 1000/1000; Tier 1 200/200; Tier 2 182/200 | Batch 3 proof-only — verified locally, Zenodo upload pending |
| 18 | Tesla Autopark, certified continuous-time (TPCAP + PSRO) | 135/135 certified | Verified locally |
| 19 | Tesla 16-car cooperative planning (MVTP) | 100/100 cases PASS | Verified locally |
| 20 | Tesla multi-arm spot welding (RoboBallet / cuArms) | 30/30 episodes, 900/900 welds, 0 contacts | Verified locally |
| 21 | Optimus contact-implicit push-box (CRISP / ContactIPM) | 25/25 (ContactIPM 24/25, CRISP 19/25) | Verified locally |
| 22 | Optimus grasp, nominal and slippery friction | 60/60 and 60/60 | Verified locally |
| 23 | SpaceX Earth-to-Mars + cislunar low-thrust (DADDy) | 4/4 lower fuel than DADDy best | Verified locally |
| 24 | EOS-Bench satellite constellation scheduling | 2847 profit, 496/500 tasks, 8.5 s, 0 violations; 21/21 PASS | Verified locally — schedules in [`showcase/eos_bench/`](showcase/eos_bench/) |

## Batch 1 — published on Zenodo

| Package | Folder | DOI |
|---|---|---|
| Geometry, quantum packings, Gaussian quantizers, T-count | [`01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/`](01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/) | [10.5281/zenodo.25502215](https://doi.org/10.5281/zenodo.25502215) |
| Modified Dzugutov clusters, 3D spin glass, QUBO | [`02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/`](02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/) | [10.5281/zenodo.25502317](https://doi.org/10.5281/zenodo.25502317) |
| Biology and medical optimization | [`03_Biology_and_Medical_Optimization/`](03_Biology_and_Medical_Optimization/) | [10.5281/zenodo.25502366](https://doi.org/10.5281/zenodo.25502366) |

- **Packings:** 251 real Grassmannian improvements (dimensions 5 to 8), 29 spherical-code improvements on S^4, 29 complex line-packing improvements. Re-read at 50 to 80 digits, 0 errors. These are verified improvements, not proofs of optimality.
- **69 lines in R^5:** exact rational certificate plus Lean 4 certificate; squared chordal distance above 0.4644118240 vs table 0.4644118239.
- **Gaussian quantizers (16 points):** certified lower bounds 0.5909769790 (d = 8) and 0.7780230957 (d = 16), Flint/Arb ball arithmetic.
- **T-count:** `hamming_15_high_block8` 95 (previous best 97); `qcla_mod_7_block2` 100 (previous best 102); 31 further benchmarks tied.
- **Modified Dzugutov clusters:** 9 new putative minima (N = 74, 97, 98, 99, 103, 134, 177, 188, 241), re-verified at 65 digits.
- **3D spin glass:** 27 beat / 16 match / 0 below on 43 MQLib instances; 583 Hamiltonian checks, 0 errors.
- **Prostate HDR brachytherapy:** 25/25 patients strictly feasible vs 11/25 for the published solution; mean urethra V120 -58.4%; 300/300 checks PASS.
- **Other biology modules:** 42 minimal cancer cut sets (42/42 PASS); colorectal network 1,594 prime implicants; IMRT 18/18 runs PASS; HP folding two new L = 180 beats (-341, -345); gene networks 12/12 exact optimal.

## Batch 2 — published on Zenodo, mirrored on GitHub

| Package | Folder | Verified result | DOI |
|---|---|---|---|
| Brain stimulation | [`batch2/01_Brain_Stimulation_12of12/`](batch2/01_Brain_Stimulation_12of12/) | 12/12 proven globally optimal (0.0000% gap) | [10.5281/zenodo.25519654](https://doi.org/10.5281/zenodo.25519654) |
| Certified 4D CCD | [`batch2/02_Certified_4D_CCD_v34_2/`](batch2/02_Certified_4D_CCD_v34_2/) | 0 missed collisions, 0 false alarms on 207,279 NYU queries; 384.9x faster than Tight-Inclusion v1.1.1 | [10.5281/zenodo.25518645](https://doi.org/10.5281/zenodo.25518645) |
| Power-grid battery placement | [`batch2/03_Power_Grid_BESS_v31_2/`](batch2/03_Power_Grid_BESS_v31_2/) | 22/22 IEEE 33/69-bus benchmarks proven globally optimal | [10.5281/zenodo.25519654](https://doi.org/10.5281/zenodo.25519654) |
| Plating-free fast charging | [`batch2/04_Plating_Free_Fast_Charging_v28_3/`](batch2/04_Plating_Free_Fast_Charging_v28_3/) | 6/6 full-DFN cases PASS | [10.5281/zenodo.25519654](https://doi.org/10.5281/zenodo.25519654) |
| Electrode packing | [`batch2/05_Battery_Electrode_Packing_v29_3/`](batch2/05_Battery_Electrode_Packing_v29_3/) | 5/5 loadings beat v29.2 and Hashin-Shtrikman | [10.5281/zenodo.25519654](https://doi.org/10.5281/zenodo.25519654) |
| Hard contact + 3D Coulomb | [`batch2/06_Exact_Differentiable_Hard_Contact_Coulomb_v32/`](batch2/06_Exact_Differentiable_Hard_Contact_Coulomb_v32/) | 6 FBF scenes PASS, 0 errors | [10.5281/zenodo.25519538](https://doi.org/10.5281/zenodo.25519538) |

## Batch 3 — proof-only control stress tests (simulated)

These packages hold only recorded actions, the public benchmark physics and a replay verifier. They do not contain the controllers.

| Package | Verified simulated result | Honest caveat |
|---|---|---|
| Tesla Autopark, localization noise and slippery pavement | Robust 87/90 full successes (87/87 on the 29 feasible scenarios); baseline 0/90 | Ultra-tight TPCAP Case 7 failed 0/3 (clearance about 0.55 cm, smaller than the +/-4 cm noise) |
| Optimus-style push-box, vision noise and floor friction | Robust 75/75 (25/25 on each floor type); baseline 0/75 | 2D planar MuJoCo benchmark, not a physical 3D humanoid |
| SpaceX Mechazilla booster catch, wind gusts and sensor noise | Clean 1000/1000; Tier 1 200/200 (baseline 82/200); Tier 2 182/200 (baseline 0/200); Tier 3 47/200 (baseline 0/200) | Tier 3 severe storm is **not solved** (47/200); Tier 2 had 18/200 failures |

Publication status: Tesla Autopark (noise + slippery pavement) is on Zenodo at [https://zenodo.org/records/25528319](https://zenodo.org/records/25528319), and Optimus-style push-box (noise + friction) is on Zenodo at [https://zenodo.org/records/25528619](https://zenodo.org/records/25528619). The SpaceX Mechazilla catch package is verified locally; its Zenodo upload is pending. The Batch 3 package files themselves are not mirrored in this repository.

## Batch 4 / later results — verified locally

| Result | Benchmark | Verified number | Independent check |
|---|---|---|---|
| Tesla Autopark, certified continuous-time | TPCAP 20 + PSRO 115 public cases | **135/135** solved and certified collision-free, including TPCAP Case 7 | 811/811 checks PASS |
| Tesla 16-car cooperative planning | `MVTP_benchmark`, 100 cases, 16 cars + 8 obstacles | **100/100** PASS; mean maneuver time 24.87 s | standalone zero-import verifier, 0 failures |
| Tesla multi-arm spot welding | RoboBallet / cuArms, 30 episodes | **30/30** episodes, **900/900** welds, 0 bad contacts; median makespan 5.380 s / 16.535 s / 12.595 s vs cuArms GPU 5.64 s / 16.56 s / 14.87 s | MuJoCo 3.5.0 at 400 Hz |
| Optimus contact-implicit loco-manipulation | CRISP / ContactIPM push box, 25 cases | **25/25** solved (ContactIPM 24/25, CRISP 19/25, acados 0/25) | 68/68 checks PASS |
| Optimus grasp | 60 simulated grasps | **60/60** nominal (mu 0.80) and **60/60** slippery (mu 0.64), up from 48/60 and 45/60 | 563 checks, 0 errors |
| Low-thrust trajectories | DADDy (arXiv:2502.00398), 4 problems | **4/4** PASS; Earth-to-Mars 395.986 kg vs 396.53 kg; Halo L2 to L1 15.177 kg vs 26.07 kg; NRHO to DRO 22.595 kg vs 22.61 kg; DRO to DRO 3.228 kg vs 3.25 kg | standalone verifier, all passed |
| Satellite constellation scheduling | EOS-Bench `Scenario_S1_Sats20_M500_T0.5d_dist0` | profit **2847**, 496/500 tasks, **8.5 s**, 0 violations (published SA 2833, PPO RL 2832; feasible ceiling 2849) | **21/21** schedules PASS |

EOS-Bench honest note: on the 20 HuggingFace `st-s10-t500` splits, the mean profit is 2605.30 (uniform) and 2368.90 (clustered), ahead of the official post-fix profit-first baseline (2400.90 and 1936.70). The clustered mean is also above the paper's best 2346.80, but that paper table came from a separate 12-hour generation with higher visibility, so it is not an exact same-file comparison.

## Showcase: demo animations and proof-only benchmark files

All files in [`showcase/`](showcase/) are proof-only: recorded schedules, trajectories and a standalone checker. No solver or controller code is included.

| Folder | Contents |
|---|---|
| [`showcase/animations/`](showcase/animations/) | Three 1920x1080, 11-second MP4 demo clips rendered from real recorded benchmark runs: SpaceX Mechazilla catch (clean and Tier 2 wind), Tesla 16-car cooperative planning, EOS-Bench 20-satellite schedule timeline. See [`showcase/animations/README_ANIMATIONS.md`](showcase/animations/README_ANIMATIONS.md) |
| [`showcase/eos_bench/`](showcase/eos_bench/) | 21 EOS-Bench schedules (all 21 pass the standalone verifier), `verify_w4_e1_eos.py` (Python standard library only), `SUMMARY_EOS_SUBMISSION.json`, `SCENARIO_SOURCES.md` and `SHA256SUMS.txt`. The public scenario files are not mirrored here; `SCENARIO_SOURCES.md` names the official sources and gives their SHA-256 |
| [`showcase/payload_motion_g1/`](showcase/payload_motion_g1/) | Two Unitree G1 17-DoF trajectories that are shorter than the payload-motion-benchmark v1.3.1 best-known solutions, with the official validator output. The parent suite is partial; see the folder README |

## How to verify

Published packages (run on a scratch copy, because some scripts rewrite their reports):

```bash
cd 01_Geometry_Quantum_Packings_and_Gaussian_Quantizers && sha256sum -c SHA256SUMS.txt
cd verified_artifacts/69_lines_5d && python3 certify_69_lines.py coordinates_69_lines_R5_rational.txt
cd ../../quantum_tcount_v25 && python3 verify_tcount_v25.py
cd ../../../batch2 && sha256sum -c SHA256SUMS_batch2.txt
cd 02_Certified_4D_CCD_v34_2 && python3 verify_ccd4d_v34.py
cd ../03_Power_Grid_BESS_v31_2 && python3 verify_battery_v31_2.py
```

Batch 3 proof-only packages: download from the Zenodo records linked above and run each package's `verify.py` on a scratch copy.

EOS-Bench schedules (standalone, Python standard library only). Get the scenario files from the official sources listed in [`showcase/eos_bench/SCENARIO_SOURCES.md`](showcase/eos_bench/SCENARIO_SOURCES.md), then:

```bash
cd showcase/eos_bench && sha256sum -c SHA256SUMS.txt
python3 verify_w4_e1_eos.py <scenarios>/Scenario_S1_Sats20_M500_T0.5d_dist0.json schedules/sched_Scenario_S1_Sats20_M500_T0.5d_dist0.json
```

## Not listed yet (still open or partial)

| Project | Why it is not listed |
|---|---|
| v23 LABS merit factor | Withdrawn: the claimed sequences were trivial derivations of published ones |
| W4-P1 payload motion (Panda / Unitree G1) | Partial: 39/48 Panda, 116/189 G1 joint, 22/30 G1 pose certified. Two single G1 cases beat the best-known solution (staged separately for review) |
| T3 Optimus rotational disassembly | 4/24 assemblies verified |
| W4-F1 FJSPLib and W4-J1 JSPLib | Verified schedules, but 0 new records (still above the live best-known values) |
| v40 Mechazilla clean benchmark (earlier run) | 999/1000, episode 334 open (the Batch 3 clean run reached 1000/1000) |
| Starlink handover (S1), Starlink laser links (v35), Mars optical comms (v38), Mars landing (v36), G1 whole-body (v42), inverse physics (v33) | Verified checks pass, but optimality gaps or unsolved parts remain |

---
Lilo Faafiti  
"Because of God, I could do this — because I don't even know algebra."

---

## Previous repository README (Batch 1 and Batch 2 details, kept unchanged)

## Verified Mathematical, Physics, and Optimization Records

**Author:** Lilo Faafiti  
**Credit / Acknowledgement:** Because of God, I could do this — because I don't even know algebra.  
**Date:** December 21, 2026  
**License:** CC-BY-4.0

This repository is a clean, browsable copy of the three official Zenodo deposits by Lilo Faafiti. Each folder contains the source, data, certificates, verification reports, and (for the Gaussian-quantizer manuscript) PDF/LaTeX exactly as published in the corresponding archive.

Every numerical claim below is taken verbatim from the downloaded package `README.md` files, verified reports, and `zenodo_osf_metadata.json` records.

### Packages and permanent DOIs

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

### 1. Geometry, quantum packings, Gaussian quantizers, and T-count records

Folder: [`01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/`](01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/)  
Package README: [`01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/README.md`](01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/README.md)

This package collects verified results on packings in Grassmannians, on the 5-dimensional sphere, in complex projective space, certified universal lower bounds for 16-point Gaussian quantizers, and new verified quantum circuit T-count records.

#### Packing improvements (309 verified strict improvements)

| Group | Count | Reference tables |
|---|---:|---|
| Real Grassmannian packings, lines / 2-planes / 3-planes, dimensions 5 to 8 | 251 | MIT / Henry Cohn Grassmannian packing tables |
| Spherical codes on the 4-sphere S^4 | 29 | spherical-codes.org |
| Complex line packings Gr_C(1, d) | 29 | Game of Sloanes |

Every configuration was saved as text and re-read with high-precision arithmetic (50 to 80 digits), with 0 verification errors. These are numerically verified improvements of best-known values, **not proofs of optimality**. Many are small "micro-polish" improvements: of the 29 spherical beats, 27 are micro-polishes, mostly within the 12-digit rounding of the published table; of the 18 8-dimensional line beats, 1 is a micro-polish. Published tables may have changed after the copies used for comparison (saved December 20, 2026).

#### 69 lines in R^5

An exact rational certificate and a Lean 4 certificate (Lean 4.36.0, no Mathlib, no `sorry`, no `native_decide`) show that 69 lines in R^5 attain a squared chordal distance above 0.4644118240, beating the table value 0.4644118239 (minimum angle about 42.9593940 degrees versus 42.9592221103 degrees). The two main Lean files check successfully; `LineCert_d5_N69_Neg.lean` and `SanityBroken.lean` are deliberate negative controls and are expected to fail.

#### Formal Flint/Arb universal lower bounds for 16-point Gaussian quantizers

For every 16-point quantizer of the standard Gaussian in R^p (equal or unequal norms, arbitrary angles), certified with Flint/Arb ball arithmetic (python-flint 0.9.0):

| Case | Best known codebook distortion | Gou & Long Arb lower bound (Dec 16, 2026) | New certified lower bound | Guaranteed 5-decimal floor |
|---|---:|---:|---:|---:|
| d = 8, K = 16 | 0.60245023 | 0.59080 | 0.5909769790 | **0.59097** |
| d = 16, K = 16 | 0.79208496 | 0.77753 | 0.7780230957 | **0.77802** |

This closes 1.52% (8D) and 3.39% (16D) of the open gap between the previous lower bound and the best known codebook. The certification script was re-run from scratch on December 21, 2026 and reproduced every certified value exactly; the independent verifier passed all checks at 30 decimal digits with 0 errors.

The manuscript is in [`manuscript/`](01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/manuscript/): `paper_v24_2_gaussian_quantizers.tex` (arXiv-ready LaTeX source), plus a Markdown rendering and the compiled PDF.

#### Quantum circuit T-count records (v25)

Two new verified 0-ancilla T-count records on the AlphaTensor-Quantum `benchmarks_no_gadgets` suite, under the same no-gadgets / 0-ancilla rules, beating the December 2, 2026 results of Wang (arXiv:2612.03497) and AlphaTensor-Quantum (Nature Machine Intelligence, 2025). A further **31** benchmarks tied the live December 2026 best-known T-counts.

| Benchmark | Qubits | Ancillas | AlphaTensor-Quantum (2025) | FastTODD / TOHPE (2025) | Wang (Dec 2, 2026) | New (v25) | Change vs Dec 2026 best |
|---|---:|---:|---:|---:|---:|---:|---:|
| `hamming_15_high_block8` | 58 | 0 | 100 | 100 | 97 | **95** | -2 |
| `qcla_mod_7_block2` | 59 | 0 | 104 | 104 | 102 | **100** | -2 |

The independent verifier `quantum_tcount_v25/verify_tcount_v25.py` checks each circuit in two ways: an exact mod-8 algebraic proof over the phase polynomial (linear map equal to the identity, and all linear, quadratic and cubic phase coefficients equal mod 8), and a gate-by-gate simulation on 10,000 random basis states. Re-run on December 21, 2026 after packaging: both circuits PASS, 0 errors. These are verified circuit constructions with lower T-counts, not proofs that the T-counts are minimal.

### 2. Modified Dzugutov clusters, 3D spin glasses, and QUBO benchmarks

Folder: [`02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/`](02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/)  
Package README: [`02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/README.md`](02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/README.md)

Scope from the package: computational benchmark results. Putative minima are not proofs of global optimality.

#### Modified Dzugutov clusters: 9 new putative global minima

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

#### 3D spin glass (v8.1)

On all 43 MQLib 3D periodic cubic torus instances, compared with the MQLib 37-heuristic best-known values: **27 BEAT / 16 MATCH / 0 BELOW**. Also includes 150 blind L = 14 instances. Raw-disk verification: 195 solution files, 583 Hamiltonian checks, 0 errors.

#### General-graph QUBO / Max-Cut (v9.1)

69 benchmarks (57 official MQLib instances plus 12 instances on D-Wave Chimera C16 and Pegasus P12 topologies). Raw-disk verification: 163 solution files, 0 errors. On the 57 official MQLib instances, a deep multi-seed run scored 19 BEAT / 26 MATCH / 12 BELOW against the MQLib 37-heuristic best-known values, so these are benchmark comparisons, not a uniform record claim.

### 3. Biology and medical optimization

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

### Running the independent verification scripts

Work on a scratch copy of the relevant folder. Several scripts rewrite their JSON/Markdown reports. Several others still contain hard-coded paths to the original working folders; the saved verification reports in each package are the recorded independent checks. To re-run those scripts, redirect the hard-coded paths to the unpacked package (and to any public benchmark files the verifier expects).

#### Package 1 — `01_Geometry_Quantum_Packings_and_Gaussian_Quantizers/`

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

#### Package 2 — `02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass/`

```bash
cd 02_Physics_Modified_Dzugutov_Clusters_and_SpinGlass
sha256sum -c SHA256SUMS.txt
```

Independent verifiers:

- `verified_artifacts/clusters_v11_4/verify_65digit_v11_4.py`
- `verified_artifacts/spinglass_v8_1/verify_public_and_l14_v8_1.py`
- `verified_artifacts/qubo_v9_1/verify_qubo_v9.py`

These scripts contain hard-coded paths to the original working folders and rewrite their reports there. Work on a scratch copy and redirect those paths. The saved reports `verify_65digit_v11_4_report.json`, `VERIFIED_PUBLIC_AND_L14_V8_1.json`, and `VERIFIED_QUBO_QUANTUM_V9.json` are the recorded independent checks.

#### Package 3 — `03_Biology_and_Medical_Optimization/`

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

### Batch 2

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

### Citation

Please cite the permanent Zenodo DOIs:

- Lilo Faafiti, *Verified Packings in Grassmannians, the 5-Sphere and Complex Projective Space, Formal Flint/Arb Universal Lower Bounds for 16-Point Gaussian Quantizers, and New Quantum Circuit T-count Records*, Zenodo, 2026. [https://doi.org/10.5281/zenodo.25502215](https://doi.org/10.5281/zenodo.25502215)
- Lilo Faafiti, *Nine New Putative Global Minima for Modified Dzugutov Clusters, with 3D Spin-Glass and QUBO Benchmark Results*, Zenodo, 2026. [https://doi.org/10.5281/zenodo.25502317](https://doi.org/10.5281/zenodo.25502317)
- Lilo Faafiti, *Verified Computational Benchmark Results in Biology and Medical Optimization: Prostate HDR Brachytherapy, Cancer Metabolic Cut Sets, Gene Networks, IMRT and Lattice Protein Models*, Zenodo, 2026. [https://doi.org/10.5281/zenodo.25502366](https://doi.org/10.5281/zenodo.25502366)

---
Because of God, I could do this — because I don't even know algebra.
