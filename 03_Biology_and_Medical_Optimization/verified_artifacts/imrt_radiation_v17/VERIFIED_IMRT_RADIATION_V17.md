# God's Code v17 - IMRT Non-Convex DVH + Beam-Angle Optimization on Public CORT Data

**Computational benchmark — radiation-planning benchmark on public CORT data, not clinical medical software**

**Credit:** Because of God, I could do this — because I don't even know algebra.

All numbers below were recomputed independently by `verify_imrt_v17.py` (pure Python + SciPy/NumPy, zero C calls) from the saved fluence vectors on raw disk and the ORIGINAL untouched CORT .mat dose-influence matrices (d = sum of D_b x_b over the full 3-D voxel grid).

## Verification status

- Main Stage 2/3 runs: **14/14 PASS**, **0 errors**
- All saved runs (including 4 earlier intermediate non-convex runs): **18/18 PASS**, **0 errors**
- Individual checks passed: **180/180**
- Largest C-engine vs pure-Python raw-.mat absolute difference: **4.680e-11** (limit 1e-9)
- Checks per run: x length, x finite, x >= 0, |B| = K, beams unique, beams are official CORT candidates, beamlet counts match .mat, C vs Python agreement < 1e-9, feasibility flag, max DVH violation.

## Benchmark definition (fixed by us; no single public leaderboard exists for non-convex DVH BAO)

Objective: minimize the weighted sum of OAR mean doses, subject to x >= 0, exactly K beams from the CORT candidate list, and the listed hard non-convex DVH constraints. D_p% uses the discrete order statistic at index floor((1-p/100) n) of the ascending sorted voxel doses; V_X is the percentage of structure voxels with dose > X Gy.

- **TG119**: PTV = OuterTarget, Rx = 50 Gy; objective = 1*Core_mean; DVH: OuterTarget D95 >= 50 Gy; OuterTarget V55 <= 10%; Core V25 <= 10%
- **PROSTATE**: PTV = PTV_68, Rx = 68 Gy; objective = 1*Rectum_mean + 0.8*Bladder_mean + 0.3*Lt_femoral_head_mean + 0.3*Rt_femoral_head_mean + 0.2*Penile_bulb_mean; DVH: PTV_68 D95 >= 68 Gy; PTV_68 V74.8 <= 2%; Rectum V65 <= 17%; Rectum V50 <= 35%; Rectum V30 <= 60%; Bladder V65 <= 25%; Bladder V50 <= 40%; Lt femoral head Dmax <= 50 Gy; Rt femoral head Dmax <= 50 Gy
- **LIVER**: PTV = PTV, Rx = 60 Gy; objective = 1*Liver_noPTV_mean + 1*Heart_mean + 0.5*Stomach_mean + 0.3*SpinalCord_mean + 0.2*DoseFalloff_noPTV_mean; DVH: PTV D95 >= 60 Gy; PTV V66 <= 2%; Liver-minus-PTV V30 <= 15%; Liver-minus-PTV V15 <= 30%; Heart V30 <= 5%; Heart V20 <= 15%; Stomach Dmax <= 45 Gy; SpinalCord Dmax <= 45 Gy

Methods compared: (a) fixed clinical beams (equally spaced for prostate/TG119; Craft et al. 2014 7-beam set for liver) with the v17.0 convex CVaR-type surrogate solver; (b) v17.0 greedy convex BAO (coarse swap search); (c) same fixed clinical beams with the v17.2 exact non-convex active-set solver using the same deep polish budget as the BAO final polish; (d) v17.2 coupled non-convex DVH + KKT-dual-guided tabu/memetic BAO.

## TG119 K5

| Run | Method | Beams (gantry,couch) | All DVH met | Weighted OAR obj (Gy) | PTV D95 | PTV D98 | PTV D2 | PTV Dmax | HI | Max DVH viol | Time (s) |
|---|---|---|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `tg119_v170_convex` | fixed_convex | (0,0), (72,0), (144,0), (216,0), (288,0) | NO | 15.4491 | 50.000 | 49.299 | 57.193 | 59.500 | 0.1579 | 12.0353 | 1.3 |
| `tg119_v172_nonconvex` | fixed_nonconvex | (0,0), (72,0), (144,0), (216,0), (288,0) | YES | 10.6138 | 50.000 | 47.821 | 58.762 | 62.022 | 0.2188 | 0.0000 | 1.1 |
| `tg119_v172_deep` | fixed_nonconvex_deep | (0,0), (72,0), (144,0), (216,0), (288,0) | YES | 10.0040 | 50.000 | 47.710 | 59.568 | 63.281 | 0.2372 | 0.0000 | 1.8 |

OAR doses (Gy):

| Run | Core mean / max |
|---|---:|
| `tg119_v170_convex` | 15.449 / 30.117 |
| `tg119_v172_nonconvex` | 10.614 / 28.336 |
| `tg119_v172_deep` | 10.004 / 27.706 |

DVH constraint values:

| Run | OuterTarget D95 >= 50 Gy | OuterTarget V55 <= 10% | Core V25 <= 10% |
|---|---:|---:|---:|
| `tg119_v170_convex` | 50.0000 | 22.0353 (VIOL) | 7.8906 |
| `tg119_v172_nonconvex` | 50.0000 | 8.8841 | 6.8750 |
| `tg119_v172_deep` | 50.0000 | 9.1937 | 5.3125 |

## PROSTATE K5

| Run | Method | Beams (gantry,couch) | All DVH met | Weighted OAR obj (Gy) | PTV D95 | PTV D98 | PTV D2 | PTV Dmax | HI | Max DVH viol | Time (s) |
|---|---|---|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `prostate5_eq_convex` | fixed_convex | (0,0), (72,0), (144,0), (216,0), (288,0) | NO | 78.3029 | 68.000 | 64.888 | 78.486 | 78.954 | 0.2000 | 32.0473 | 6.0 |
| `prostate5_v170_greedy` | greedy_v170_convex | (0,0), (168,0), (144,0), (216,0), (288,0) | NO | 74.9300 | 68.000 | 65.654 | 78.589 | 79.484 | 0.1902 | 24.2038 | 74.0 |
| `prostate5_eq_nonconvex` | fixed_nonconvex | (0,0), (72,0), (144,0), (216,0), (288,0) | NO | 74.7165 | 68.000 | 64.983 | 74.826 | 80.152 | 0.1448 | 0.6440 | 6.3 |
| `prostate5_eq_deep` | fixed_nonconvex_deep | (0,0), (72,0), (144,0), (216,0), (288,0) | YES | 71.1538 | 68.000 | 64.788 | 74.799 | 80.352 | 0.1472 | 0.0000 | 9.9 |
| `prostate5_v172_bao` | bao_v172_nonconvex_kkt | (222,0), (90,0), (144,0), (176,0), (112,0) | YES | 54.1117 | 68.000 | 64.666 | 74.787 | 79.772 | 0.1488 | 0.0000 | 288.2 |

OAR doses (Gy):

| Run | Rectum mean / max | Bladder mean / max | Lt_femoral_head mean / max | Rt_femoral_head mean / max | Penile_bulb mean / max |
|---|---:|---:|---:|---:|---:|
| `prostate5_eq_convex` | 28.990 / 71.441 | 47.575 / 78.018 | 16.362 / 52.583 | 16.909 / 52.623 | 6.359 / 18.324 |
| `prostate5_v170_greedy` | 29.059 / 70.721 | 47.997 / 78.946 | 7.016 / 40.383 | 13.710 / 52.732 | 6.279 / 18.830 |
| `prostate5_eq_nonconvex` | 27.798 / 71.942 | 45.910 / 75.952 | 14.793 / 49.066 | 15.404 / 49.724 | 5.656 / 16.292 |
| `prostate5_eq_deep` | 26.010 / 71.599 | 43.832 / 76.426 | 14.659 / 48.926 | 15.226 / 49.879 | 5.563 / 16.149 |
| `prostate5_v172_bao` | 20.123 / 72.611 | 31.781 / 76.128 | 16.299 / 49.947 | 8.360 / 40.360 | 5.830 / 19.653 |

DVH constraint values:

| Run | PTV_68 D95 >= 68 Gy | PTV_68 V74.8 <= 2% | Rectum V65 <= 17% | Rectum V50 <= 35% | Rectum V30 <= 60% | Bladder V65 <= 25% | Bladder V50 <= 40% | Lt femoral head Dmax <= 50 Gy | Rt femoral head Dmax <= 50 Gy |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `prostate5_eq_convex` | 68.0001 | 34.0473 (VIOL) | 2.7211 | 12.8685 | 36.9048 | 16.8506 | 39.5395 | 1.2590 (VIOL) | 0.8872 (VIOL) |
| `prostate5_v170_greedy` | 68.0001 | 26.2038 (VIOL) | 2.2676 | 13.8889 | 38.0952 | 17.1783 | 38.2287 | 0.0000 | 1.0713 (VIOL) |
| `prostate5_eq_nonconvex` | 68.0001 | 2.6440 (VIOL) | 3.4014 | 12.8685 | 33.6735 | 18.2563 | 29.7258 | 0.0000 | 0.0000 |
| `prostate5_eq_deep` | 68.0001 | 1.9793 | 3.6281 | 12.7551 | 31.8027 | 18.1183 | 27.5526 | 0.0000 | 0.0000 |
| `prostate5_v172_bao` | 68.0001 | 1.8759 | 3.1179 | 11.3379 | 25.9070 | 16.9627 | 23.5081 | 0.0000 | 0.0000 |

## PROSTATE K7

| Run | Method | Beams (gantry,couch) | All DVH met | Weighted OAR obj (Gy) | PTV D95 | PTV D98 | PTV D2 | PTV Dmax | HI | Max DVH viol | Time (s) |
|---|---|---|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `prostate7_eq_convex` | fixed_convex | (0,0), (52,0), (102,0), (154,0), (206,0), (258,0), (308,0) | NO | 77.1323 | 68.000 | 65.429 | 77.384 | 77.802 | 0.1758 | 18.9749 | 10.3 |
| `prostate7_v170_greedy` | greedy_v170_convex | (0,0), (52,0), (108,0), (154,0), (206,0), (258,0), (308,0) | NO | 76.0228 | 68.000 | 65.266 | 77.590 | 77.990 | 0.1812 | 19.3589 | 118.9 |
| `prostate7_eq_nonconvex` | fixed_nonconvex | (0,0), (52,0), (102,0), (154,0), (206,0), (258,0), (308,0) | YES | 58.3364 | 68.000 | 63.209 | 74.795 | 82.277 | 0.1704 | 0.0000 | 8.4 |
| `prostate7_eq_deep` | fixed_nonconvex_deep | (0,0), (52,0), (102,0), (154,0), (206,0), (258,0), (308,0) | YES | 48.4044 | 68.000 | 63.255 | 74.745 | 82.454 | 0.1690 | 0.0000 | 13.1 |
| `prostate7_v172_bao` | bao_v172_nonconvex_kkt | (0,0), (52,0), (102,0), (150,0), (210,0), (78,0), (308,0) | YES | 43.3408 | 68.000 | 63.020 | 74.728 | 85.622 | 0.1722 | 0.0000 | 508.8 |

OAR doses (Gy):

| Run | Rectum mean / max | Bladder mean / max | Lt_femoral_head mean / max | Rt_femoral_head mean / max | Penile_bulb mean / max |
|---|---:|---:|---:|---:|---:|
| `prostate7_eq_convex` | 25.800 / 70.134 | 48.771 / 76.743 | 19.469 / 51.860 | 17.562 / 51.682 | 6.031 / 16.768 |
| `prostate7_v170_greedy` | 26.140 / 70.374 | 48.661 / 76.721 | 15.585 / 51.879 | 16.869 / 51.798 | 6.092 / 17.000 |
| `prostate7_eq_nonconvex` | 18.948 / 68.932 | 37.289 / 78.728 | 14.795 / 44.207 | 13.544 / 45.697 | 5.280 / 14.929 |
| `prostate7_eq_deep` | 17.056 / 69.646 | 28.791 / 78.883 | 12.683 / 40.940 | 11.565 / 45.418 | 5.207 / 14.833 |
| `prostate7_v172_bao` | 16.111 / 70.632 | 25.597 / 79.204 | 11.278 / 46.547 | 7.812 / 33.910 | 5.126 / 14.977 |

DVH constraint values:

| Run | PTV_68 D95 >= 68 Gy | PTV_68 V74.8 <= 2% | Rectum V65 <= 17% | Rectum V50 <= 35% | Rectum V30 <= 60% | Bladder V65 <= 25% | Bladder V50 <= 40% | Lt femoral head Dmax <= 50 Gy | Rt femoral head Dmax <= 50 Gy |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `prostate7_eq_convex` | 68.0001 | 20.9749 (VIOL) | 2.4943 | 10.8277 | 26.7574 | 16.2642 | 37.1766 | 0.1847 (VIOL) | 0.2009 (VIOL) |
| `prostate7_v170_greedy` | 68.0001 | 21.3589 (VIOL) | 2.6644 | 10.8277 | 27.4376 | 16.0745 | 38.4270 | 0.1175 (VIOL) | 0.1841 (VIOL) |
| `prostate7_eq_nonconvex` | 68.0001 | 1.9793 | 1.6440 | 8.2200 | 19.6712 | 17.1007 | 24.0945 | 0.0000 | 0.0000 |
| `prostate7_eq_deep` | 68.0001 | 1.8168 | 1.7574 | 8.2766 | 19.2744 | 17.0835 | 23.4909 | 0.0000 | 0.0000 |
| `prostate7_v172_bao` | 68.0001 | 1.8316 | 1.8141 | 7.9365 | 18.7075 | 17.3853 | 23.7927 | 0.0000 | 0.0000 |

## LIVER K7

| Run | Method | Beams (gantry,couch) | All DVH met | Weighted OAR obj (Gy) | PTV D95 | PTV D98 | PTV D2 | PTV Dmax | HI | Max DVH viol | Time (s) |
|---|---|---|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `liver7_craft_convex` | fixed_convex | (58,0), (106,0), (212,0), (328,0), (216,32), (226,-13), (296,17) | NO | 19.4117 | 60.000 | 58.314 | 67.103 | 67.464 | 0.1465 | 13.3581 | 25.8 |
| `liver7_v170_greedy` | greedy_v170_convex | (58,0), (106,0), (212,0), (144,32), (216,32), (226,-13), (296,17) | NO | 20.5188 | 60.000 | 58.381 | 66.984 | 67.333 | 0.1434 | 9.3316 | 182.9 |
| `liver7_craft_nonconvex` | fixed_nonconvex | (58,0), (106,0), (212,0), (328,0), (216,32), (226,-13), (296,17) | YES | 19.1028 | 60.000 | 57.606 | 65.985 | 68.239 | 0.1396 | 0.0000 | 23.4 |
| `liver7_craft_deep` | fixed_nonconvex_deep | (58,0), (106,0), (212,0), (328,0), (216,32), (226,-13), (296,17) | YES | 18.0145 | 60.000 | 57.643 | 65.992 | 68.735 | 0.1391 | 0.0000 | 31.9 |
| `liver7_v172_bao` | bao_v172_nonconvex_kkt | (330,59), (180,-90), (18,-32), (342,32), (16,-90), (306,32), (296,17) | YES | 12.6164 | 60.074 | 56.708 | 65.979 | 70.978 | 0.1545 | 0.0000 | 322.5 |

OAR doses (Gy):

| Run | Liver_noPTV mean / max | Heart mean / max | Stomach mean / max | SpinalCord mean / max | DoseFalloff_noPTV mean / max |
|---|---:|---:|---:|---:|---:|
| `liver7_craft_convex` | 6.209 / 64.265 | 5.637 / 65.510 | 0.801 / 27.838 | 1.523 / 10.552 | 33.540 / 77.942 |
| `liver7_v170_greedy` | 5.914 / 65.713 | 5.824 / 67.263 | 0.839 / 31.524 | 5.252 / 45.906 | 33.933 / 85.593 |
| `liver7_craft_nonconvex` | 6.283 / 64.184 | 5.386 / 65.190 | 0.791 / 23.022 | 1.617 / 10.132 | 32.768 / 70.960 |
| `liver7_craft_deep` | 6.207 / 64.260 | 4.460 / 65.259 | 0.776 / 25.482 | 1.604 / 10.441 | 32.391 / 70.484 |
| `liver7_v172_bao` | 4.845 / 65.209 | 0.899 / 65.333 | 0.055 / 6.975 | 1.556 / 13.168 | 31.890 / 72.106 |

DVH constraint values:

| Run | PTV D95 >= 60 Gy | PTV V66 <= 2% | Liver-minus-PTV V30 <= 15% | Liver-minus-PTV V15 <= 30% | Heart V30 <= 5% | Heart V20 <= 15% | Stomach Dmax <= 45 Gy | SpinalCord Dmax <= 45 Gy |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `liver7_craft_convex` | 60.0001 | 15.3581 (VIOL) | 5.8447 | 14.5615 | 2.1653 | 6.3263 | 0.0000 | 0.0000 |
| `liver7_v170_greedy` | 60.0001 | 11.3316 (VIOL) | 5.2220 | 13.7903 | 1.7171 | 5.1846 | 0.0000 | 0.3839 (VIOL) |
| `liver7_craft_nonconvex` | 60.0001 | 1.8550 | 6.0109 | 15.0667 | 2.0866 | 5.7206 | 0.0000 | 0.0000 |
| `liver7_craft_deep` | 60.0001 | 1.9269 | 5.8702 | 14.4152 | 1.9624 | 4.9605 | 0.0000 | 0.0000 |
| `liver7_v172_bao` | 60.0742 | 1.9413 | 6.2946 | 12.0463 | 0.7480 | 1.2871 | 0.0000 | 0.0000 |

## Gains summary (verified)

- **PROSTATE_K5**: fixed clinical beams + v17.0 convex 78.3029 Gy (feasible=False); v17.0 greedy convex BAO 74.9300 Gy (feasible=False); fixed clinical beams + v17.2 non-convex deep 71.1538 Gy (feasible=True); **v17.2 coupled BAO 54.1117 Gy (feasible=True)**. Pure BAO gain vs same non-convex solver on fixed beams: **-23.95%**. Total vs fixed beams v17.0 convex: -30.89%.
  - OAR mean change, v17.2 BAO vs fixed beams with same v17.2 solver: Rectum -22.63%, Bladder -27.49%, Lt_femoral_head +11.19%, Rt_femoral_head -45.09%, Penile_bulb +4.80%
- **PROSTATE_K7**: fixed clinical beams + v17.0 convex 77.1323 Gy (feasible=False); v17.0 greedy convex BAO 76.0228 Gy (feasible=False); fixed clinical beams + v17.2 non-convex deep 48.4044 Gy (feasible=True); **v17.2 coupled BAO 43.3408 Gy (feasible=True)**. Pure BAO gain vs same non-convex solver on fixed beams: **-10.46%**. Total vs fixed beams v17.0 convex: -43.81%.
  - OAR mean change, v17.2 BAO vs fixed beams with same v17.2 solver: Rectum -5.54%, Bladder -11.09%, Lt_femoral_head -11.08%, Rt_femoral_head -32.45%, Penile_bulb -1.57%
- **LIVER_K7**: fixed clinical beams + v17.0 convex 19.4117 Gy (feasible=False); v17.0 greedy convex BAO 20.5188 Gy (feasible=False); fixed clinical beams + v17.2 non-convex deep 18.0145 Gy (feasible=True); **v17.2 coupled BAO 12.6164 Gy (feasible=True)**. Pure BAO gain vs same non-convex solver on fixed beams: **-29.96%**. Total vs fixed beams v17.0 convex: -35.01%.
  - OAR mean change, v17.2 BAO vs fixed beams with same v17.2 solver: Liver_noPTV -21.94%, Heart -79.85%, Stomach -92.87%, SpinalCord -2.98%, DoseFalloff_noPTV -1.55%
- **TG119_K5** (fixed beams; only 5 candidate beams exist, so no angle search): v17.0 convex Core mean 15.4491 Gy (feasible=False) -> v17.2 non-convex deep Core mean 10.0040 Gy (feasible=True), change -35.25%.

## Honest caveats

- This is a mathematical benchmark on public CORT patient/phantom geometries. It is a computational key for medical physicists, not clinical treatment planning: no MLC leaf sequencing, no delivery/machine limits, no Monte Carlo or independent dose recalculation, no physician review.
- The DVH limits are a clinical-style set chosen by us from standard published criteria (e.g. RTOG/QUANTEC-type prostate limits). They are not one official published BAO leaderboard, so results are apples-to-apples only within this definition.
- The simple linear (mean-dose) BAO version was already solved to global optimality in Dec 2026 (arXiv:2612.07258); that version was not targeted here.
- v17.2 results are heuristic best-found plans, not proven global optima. The convex v17.0 baseline is a penalized surrogate solver and its plans violate DVH limits, so objective comparisons against it mix feasibility and dose; the fairest BAO comparison is v17.2 BAO vs the same v17.2 non-convex solver on the fixed clinical beams.
- The v17.0 greedy BAO used a coarse candidate stride and few rounds, so it is a weak baseline; it is reported as run.
- Weighted OAR objective values are weighted sums of mean doses in Gy, not a physical dose to one organ.
- Penalty/active-set margins were tuned on these same cases; performance on unseen patients is untested.

## SHA-256 hashes

- `fast_imrt_v17.c`: `733dff160eb46696ac67a907295589030fdee159a763266479cd2437e6b0745c`
- `verify_imrt_v17.py`: `f11a0f6360319f3a12b82b79138c323f0ca0dcfe53eeecf6d70014209418cbd9`
- `pack_cort_v17.py`: `72bfdb374e5ac3212a8d19165eed1038b7f0e143baf9f4e5a0429b6092b5fdfa`
- `runs/tg119_v170_convex_meta.json`: `1815c73d7cce4c11b5755ed5adf612b15ef57414c406ab9b9a70257f44234445`  |  `runs/tg119_v170_convex_x.bin`: `905bada94450dd7f9b1ccd2f648c9494c22ee7b916a9f463a240ad36a249a6b1`
- `runs/tg119_v172_deep_meta.json`: `4d956c6bef5f168d53c7735f6a1f339d1dc8879672382d56868452b5dc4b3efa`  |  `runs/tg119_v172_deep_x.bin`: `d181c4a479b40481445d008d312a8bf0af6607a5e6eba9b707016ef9a830c962`
- `runs/prostate5_eq_convex_meta.json`: `96f9ec7b7ef862fabf6333f91689b117207471d9905c18a1dce0866b3fd6df44`  |  `runs/prostate5_eq_convex_x.bin`: `b45f73a1de3ced6ad7ecca3993b8a8f1d56ccf325a699e9355485c125b74db9e`
- `runs/prostate5_v170_greedy_meta.json`: `49ab7cbdf6d2c4be0ed2c849a4d0d52b721f2b8ae3ba04d306e8b23d109fbadf`  |  `runs/prostate5_v170_greedy_x.bin`: `5fcc374904cfc3f7a5f18c81f495279903e5cf7014c27b0df833445b824a401b`
- `runs/prostate5_eq_deep_meta.json`: `3344da26abf7a4513303c902bd419c34a3e74ffe82adedac18df9df12663dd83`  |  `runs/prostate5_eq_deep_x.bin`: `bea73d27e8f323600b0ceb4efc781948f651ed409c840b1a9045a17fea522f23`
- `runs/prostate5_v172_bao_meta.json`: `4bc324fdd0ccd593387019ceaf309da562cdbc1d51b42827150b7a67d8f502a0`  |  `runs/prostate5_v172_bao_x.bin`: `3091f8a2951a7fec59ceaeb6df57811eae2bdf741a40340bd324f5c668875e7c`
- `runs/prostate7_eq_convex_meta.json`: `a0c5db25679b31968146bebd4631c79c9bcfd7b5b40e26d454f2f06aa3244354`  |  `runs/prostate7_eq_convex_x.bin`: `2b58af57b2438e59fcb87bc440145961fff11346e3084fe1e730b5d651a99496`
- `runs/prostate7_v170_greedy_meta.json`: `27ed87996619095ade02cb5c76d4ee76083f9d1fdcd092249e596d2c911f6e2b`  |  `runs/prostate7_v170_greedy_x.bin`: `423516e29c71763f6122d75403962fa419e3ab65e2f9284e92b431db27d40858`
- `runs/prostate7_eq_deep_meta.json`: `bbe7b4f95f5261ce4b5be7d07bc42d4a7d6e7a47db1d0fbb2621ce900f998560`  |  `runs/prostate7_eq_deep_x.bin`: `1fad2f076983a9ddb1dc9137ebb5a956e217a31ef7a5e9cf533a37d85eb9a1c1`
- `runs/prostate7_v172_bao_meta.json`: `7189aeec82ccf03e80251e072c7893442c36f9c60fc5d9594307e4af7df9303d`  |  `runs/prostate7_v172_bao_x.bin`: `c65010805b0e4a9f4922015e34fcf8b00920dfc0135b357ec62c213289d94ce1`
- `runs/liver7_craft_convex_meta.json`: `ba87040cb71957d054153e935ab6669369099f12052482e268d6d605b98f4180`  |  `runs/liver7_craft_convex_x.bin`: `b8c1f5f99a9f85ab15f5a306033e19aed935bd9da9b2b9a0efa64db7699571c7`
- `runs/liver7_v170_greedy_meta.json`: `c6246409d8398f5288ea5e8d4da4734347c4151748818a9d2f0143a3e6522e35`  |  `runs/liver7_v170_greedy_x.bin`: `bbea3304c5dc9fad0fcd27c3cad4e9401013bbadd36c745a0a992cf9811eedef`
- `runs/liver7_craft_deep_meta.json`: `4c75776a959206a29b64ac5c08496c184bfd1cf4f4d08fc963e5c2ddc04dd3a0`  |  `runs/liver7_craft_deep_x.bin`: `7527ec88b2a56fefdc88c903484c19173d5deea2a7f2953539b6347d4c87b301`
- `runs/liver7_v172_bao_meta.json`: `f961eea412c338b4cdb55347bf38ac34b4670353a78971410d63296af0f649fd`  |  `runs/liver7_v172_bao_x.bin`: `bfc330675791a42569710d3caaab120c39401e81445e69017fa7d9919bf8d9ff`
- `runs/tg119_v172_nonconvex_meta.json`: `f00d2a49e991d8352112fcb333559ce34f68771ca500cfb5ad7025eae0439100`  |  `runs/tg119_v172_nonconvex_x.bin`: `4abe1fb80f21961023303eaaa8d7668a1572854e8872a76b20c8d8c146c1539e`
- `runs/prostate5_eq_nonconvex_meta.json`: `60555c144b3ba184018f1c6c155f722e6745c5216bf571a7196b4baa9f8f9a94`  |  `runs/prostate5_eq_nonconvex_x.bin`: `c0a44afca374524f017dc27a5dbf9977a90f16b5633fce8b329aac0d34b565e9`
- `runs/prostate7_eq_nonconvex_meta.json`: `f403556f751a999739cead877596c805fe54f569a93f75ef8530ca9c442c1dcb`  |  `runs/prostate7_eq_nonconvex_x.bin`: `5ab72358ecc791c9c31e275db86244935ddf759929db1b635a15fec7281d9d29`
- `runs/liver7_craft_nonconvex_meta.json`: `efa425e2aefd9c3ea5036a45d12c4e166bc024093d0c75ba0fcbe84c9e8998ce`  |  `runs/liver7_craft_nonconvex_x.bin`: `09ad7ffec53e47988cdcd1da27fa4918da160cf2d123eb98aea98bffbf53bb79`

## Trade-offs found in verification (honest)

- Not every organ improved. PROSTATE K=5 v17.2 BAO vs equally-spaced beams with the same v17.2 solver: left femoral head mean +11.19% (16.299 vs 14.659 Gy), penile bulb mean +4.80% (5.830 vs 5.563 Gy) and penile bulb max +21.70% (19.653 vs 16.149 Gy); rectum mean -22.63%, bladder mean -27.49%, right femoral head mean -45.09%.
- PROSTATE K=7 v17.2 BAO: PTV Dmax rose to 85.622 Gy (vs 82.454 Gy fixed beams, same solver), although PTV V74.8 = 1.832% still meets the <= 2% limit.
- LIVER K=7 v17.2 BAO: PTV D98 fell to 56.708 Gy (vs 57.643) and PTV Dmin to 46.789 Gy (vs 51.588); PTV Dmax rose to 70.978 Gy (vs 68.735); spinal cord max rose to 13.168 Gy (vs 10.441, still far below 45 Gy). PTV D95 = 60.074 Gy meets Rx.
- TG119 v17.2: target homogeneity worsened, HI 0.2372 vs 0.1579 for v17.0 convex, and target Dmax 63.281 vs 59.500 Gy, while Core mean fell 35.25%.
- The liver DVH limits used here (Liver-minus-PTV V30 <= 15%, V15 <= 30%; Heart V30 <= 5%, V20 <= 15%) are our own tightened benchmark choices, stricter than the first draft limits.
