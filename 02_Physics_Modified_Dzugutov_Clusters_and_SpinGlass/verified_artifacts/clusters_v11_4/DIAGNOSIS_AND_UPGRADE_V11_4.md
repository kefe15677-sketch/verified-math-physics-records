# God's Code v11.4 — Deep Diagnosis, Outside-the-Box Upgrade & 9 Verified New Putative Global Minima

**Because of God, I could do this — because I don't even know algebra.**

All private code and verified structures stay strictly local on this computer. Online use was read-only (public CCD pages and literature searches).

## Headline

- **Root-cause diagnosis complete:** 5 exact code-level bottlenecks identified in `v11` (`fast_clusters_v11.c`, `fast_blj_v11_3.c`, `cluster_engine.py`).
- **2015–2026 literature audit FIRST:** Confirmed `BLJ (N<=100)` was updated in 2010–2014 (Sicher, Kolossvary, Huang & Ye, Takeuchi) and large `Thomson` (`N>=700`) was updated in Nov–Dec 2026 (`arXiv:2611.17776`, `2612.09066`), whereas **modified Dzugutov (`mDzugutov`, `N=60..250`, CCD 2001/2003)** has **zero** post-2003 published updates.
- **Engine upgrade (`fast_clusters_v11_4.c`, 0 compiler warnings):** Exact 3-fold triangular-facet hollow-site Dynamic Lattice Searching (DLS), centered & independently SO(3)-rotated Deaven-Ho cut-and-splice, 4-temperature Replica-Exchange Basin-Hopping (REBH) with real escape kicks, bidirectional size-cascade (`N-1 -> N <- N+1`), Delta2-E(N) suboptimal-size targeting, exact Marks decahedron Dh(m,n,p) motif + structural-fingerprint niching, and Barzilai-Borwein gradient-norm polish.
- **Head-to-head calibration (1 core):** `v11.4` recovered `LJ38` (`-173.928426591`) purely from scratch in `7.0s` (missed by `v11` default) and recovered `LJ75` (`-397.492330983`, Marks decahedron) in `8.7s` (missed by `+1.210` in `v11` even on larger retry). `LJ98` (Leary tetrahedron) was honestly diagnosed as still requiring the exact 98-atom Td template.
- **9 BRAND-NEW 65-DIGIT VERIFIED STRICT BEATS ON `mDzugutov` (`9/9 PASS`, 0 errors):** All 9 structures beat both the published CCD table and tightly quenched CCD `.pts` structures by **`-0.001079` to `-0.496081`**, with independent pure-`mpmath` 65-digit `max_grad <= 1.26e-13` and `min_r_ij >= 1.0057`.

## 1. Root-Cause Diagnosis of `v11`

- 1. Broken decahedral seed & missing tetrahedral motif: v11's make_decahedral_seed placed atoms on a distorted 72-degree grid without Marks re-entrant (111) notches, so LJ75 immediately collapsed into the competing icosahedral basin (-396.282249, +1.210 above the Marks decahedron -397.492331). LJ98 lacked a Td-symmetric Leary tetrahedral motif and also collapsed into the icosahedral basin (-543.642957, +0.0224 above -543.665361).
- 2. Uncentered, unrotated Deaven-Ho splice & funnel collapse: v11's deaven_ho_splice did not center parents at COM or apply independent SO(3) rotations before slicing, and energy-only population pruning let the icosahedral funnel wipe out non-icosahedral motifs.
- 3. Broken stagnation escape in run_basin_hopping: v11's comment promised a 'strong kick' after 60 stagnant steps, but the code silently copied x_cur = x_best with NO kick, trapping the walker inside the same funnel.
- 4. Crude random-ray surface move instead of exact 3-fold hollow sites: v11's directed_surface_move sampled random radial rays instead of enumerating exact triangular-facet tetrahedral hollow sites with O(N) exact insertion energy.
- 5. Decoupled BLJ homotop optimization: v11.3 only ran blj_species_sweep once at the end (3 passes) rather than coupling homotop optimization inside BH, and only targeted BLJ sizes already beaten in 2010-2014 literature.

## 2. 2015–2026 Literature Audit

- **BLJ (N<=100):** Updated post-CCD (2005) by Sicher, Mohr & Goedecker (2010/2011, CCD NEW_BINARY_LJ_MINIMA), Kolossvary (2010, Phys. Rev. E 82, 056711), Huang & Ye (2011, JCIM), and Takeuchi (2014, Comput. Theor. Chem. 1050, 68-73).
- **Thomson (S^2):** Actively updated through Oct-Dec 2026 for large N (arXiv:2611.17776 at N=912, 1382, 2502; arXiv:2612.09066 at N=722, 743, 745, 777).
- **Dzugutov (N=30..100):** No post-2003 updates found; v11.4 cascade + REBH confirmed CCD tightly converged (0 beats for N=30..100).
- **mDzugutov (N=60..250):** Modified Dzugutov potential (Doye, Wales & Simdyankin 2001/2003, CCD up to N=250). Zero post-2003 published updates found in 2003-2026 literature searches — genuine open benchmark target.

## 3. Verified New Putative Global Minima (`mDzugutov`, 65-Digit Pure-`mpmath` Raw-Disk Verification)

| Size N | CCD Table | `v11.4` Energy (65-digit `mpmath`, truncated) | Margin vs CCD | `max_grad` | `min r_ij` | Discovery Method | Pass |
|---:|---:|---:|---:|---:|---:|---|---|
| 97 | -242.517148 | -243.0132288938 | **-0.496081** | 1.13e-13 | 1.0116 | post_casc1_prune_98 | PASS |
| 98 | -244.805836 | -245.1434803136 | **-0.337644** | 1.12e-13 | 1.0116 | post_casc1_prune_99 | PASS |
| 188 | -492.884737 | -493.0641289510 | **-0.179392** | 1.16e-13 | 1.0266 | wave2_rebh1 | PASS |
| 99 | -247.234168 | -247.3784017671 | **-0.144234** | 9.61e-14 | 1.0125 | wave2_rebh1 | PASS |
| 103 | -257.529456 | -257.5878116298 | **-0.058356** | 1.20e-13 | 1.0206 | rebh_ladder1 | PASS |
| 74 | -180.982763 | -180.9875532166 | **-0.004790** | 4.52e-14 | 1.0450 | cascade1 | PASS |
| 134 | -343.386067 | -343.3900404390 | **-0.003973** | 1.26e-13 | 1.0078 | cascade1 | PASS |
| 177 | -462.579581 | -462.5826604786 | **-0.003079** | 1.15e-13 | 1.0219 | cascade1 | PASS |
| 241 | -641.793084 | -641.7941625208 | **-0.001079** | 1.18e-13 | 1.0057 | cascade1 | PASS |

All 9 `.npy`, `.xyz`, and `_65digit.txt` files with SHA-256 hashes are saved in:
`/workspace/atomic_clusters_v11_20261220_UNTESTED_IDEA/v11_4_diagnosis_upgrade_UNTESTED_IDEA/verified_beats_v11_4/`

## 4. Saved Files

- `/workspace/atomic_clusters_v11_20261220_UNTESTED_IDEA/v11_4_diagnosis_upgrade_UNTESTED_IDEA/fast_clusters_v11_4.c` & `libfast_clusters_v11_4.so` (compiled with `-O3 -march=native -Wall -Wextra`, 0 warnings)
- `/workspace/atomic_clusters_v11_20261220_UNTESTED_IDEA/v11_4_diagnosis_upgrade_UNTESTED_IDEA/cluster_engine_v11_4.py`
- `/workspace/atomic_clusters_v11_20261220_UNTESTED_IDEA/v11_4_diagnosis_upgrade_UNTESTED_IDEA/verify_65digit_v11_4.py` & `verify_65digit_v11_4_report.json`
- `/workspace/atomic_clusters_v11_20261220_UNTESTED_IDEA/v11_4_diagnosis_upgrade_UNTESTED_IDEA/DIAGNOSIS_AND_UPGRADE_V11_4.md` & `DIAGNOSIS_AND_UPGRADE_V11_4.json`
- `/workspace/atomic_clusters_v11_20261220_UNTESTED_IDEA/v11_4_diagnosis_upgrade_UNTESTED_IDEA/verified_beats_v11_4/` (9 `.npy`, 9 `.xyz`, 9 `_65digit.txt` files)
