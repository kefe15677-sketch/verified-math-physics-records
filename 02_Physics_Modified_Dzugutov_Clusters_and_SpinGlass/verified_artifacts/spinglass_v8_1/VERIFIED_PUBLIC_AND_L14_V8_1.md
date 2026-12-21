# God's Code v8.1 — Official Public 3D Spin-Glass Benchmarks & Blind L=14 Push (VERIFIED REPORT)

**Credit:** Because of God, I could do this — because I don't even know algebra.

**Status:** Computational benchmark — **finite-lattice computational solver benchmark** (all private code and results kept strictly local on this computer; read-only download of public MQLib benchmark instances only). Verified 100% from raw disk with 0 errors.

---

## 1. Level 1 — v8.1 Algorithmic Upgrades, Exactness Gate & Disjoint Dev Tuning
- **Compiler:** `gcc -O3 -march=native -Wall -Wextra -Werror` -> **0 warnings, 0 errors** (`fast_spinglass_v8_1.c/.so`).
- **Stage 1 Primitive & Format Gate (0 errors):**
  - Exact energy & `slice_dp_cylinder` monotonicity verified on odd and even lattices `L = 5, 7, 8, 14, 15` (`max energy err <= 1.3e-13`).
  - `ExpNegLUT` (4096-bin linear-interpolated L1-resident `exp(-x)`) + incremental energy tracking `E[r] += dE` verified for thermal balance.
  - Exact Max-Cut <-> Ising convention `J_ij = -w_ij`, `MaxCut(s) = 0.5 * (sum(w) - H(s))` verified directly against MQLib raw edge lists on `Torus_3_8_50`, `Torusg_3_8`, and `sg3dl051000.mc`.
- **Disjoint Dev Tuning (zero leakage):**
  - `L=14` Gaussian dev (`n=20`, seeds `30001..30020`, 3000 ms): locked `v81_gauss_1x20T` (`1x20T`, `T=[0.18, 1.85]`, `move_period=100`, fast LUT + incremental E + elite QPBO + targeted droplet + final cylinder slice DP) -> `mean E/N = -1.690650`, beating equally-tuned `B1_16T` (`-1.686423`) **19W/0T/1L** and `B2_2x16T` (`-1.684038`) **20W/0T/0L**.
  - `L=14 ±J` dev (`n=10`, seeds `31001..31010`, 3000 ms): locked `v81_pmj_2x32T` (64-bit multispin repacked from `4x16T` to `2x32T` + sub-percolation Houdayer ICM at zero extra sweep cost) -> beat `v8_4x16T` **6W/3T/1L**.

---

## 2. Official Public 3D Spin-Glass Benchmark Suites (All 43 MQLib 3D Cubic Torus Instances)
- **Provenance:** Downloaded read-only from the official MQLib public S3 archive (`https://mqlibinstances.s3.amazonaws.com/g*.zip`) with reference 37-heuristic scoreboard from `https://raw.githubusercontent.com/MQLib/MQLib/master/data/results.zip` (185 official runs per instance across 37 published Max-Cut/QUBO heuristics, Dunning–Gupta–Silberholz, *INFORMS J. Computing* 2018). Full URLs & SHA-256 checksums saved in `public_benchmarks/mqlib/public_3d_manifest.json`.
- **Overall 43-Instance Matched 1-Core Scoreboard (1s for L=5..7, 2s for L=8..10, 5s for L=14..15):**
  - **vs MQLib 37-Heuristic Best-Known:** **27 BEAT / 16 MATCH / 0 BELOW** (**0 losses out of 43!**)
  - **vs Tuned B1 (`C-PT-tuned`):** **15W / 27T / 1L**
  - **vs Tuned B2 (`C-PT-ICM-tuned`):** **13W / 29T / 1L**

| Public Benchmark Family | n | v8.1 vs MQLib-37 Best | v8.1 vs B1 | v8.1 vs B2 |
|---|---:|---|---|---|
| DIMACS 7th Challenge (L=8,15; ±J & Gauss) | 4 | **4 beat / 0 match / 0 below** | 1W/2T/1L | 2W/2T/0L |
| Festa et al. (2002) sg3dl05* (L=5 ±J) | 10 | **0 beat / 10 match / 0 below** | 0W/10T/0L | 0W/10T/0L |
| Festa et al. (2002) sg3dl10* (L=10 ±J) | 10 | **10 beat / 0 match / 0 below** | 4W/6T/0L | 1W/8T/1L |
| Festa et al. (2002) sg3dl14* (L=14 ±J) | 10 | **10 beat / 0 match / 0 below** | 10W/0T/0L | 10W/0T/0L |
| BiqMac t3g* (L=5,6,7 Gauss) | 9 | **3 beat / 6 match / 0 below** | 0W/9T/0L | 0W/9T/0L |

### Flagship DIMACS 7th Challenge L=15 (N=3375) 6-Seed × 15s Deep Push (Level 2 Gate B)
- **Torus_3_15_50 (L=15 ±J):** v8.1 best = **3020.0** (mean 3016.0) vs B1 best = 3016.0 (mean 3012.7) -> **6W/0T/0L**; **+52.0 above MQLib-37 best (2968.0)**.
- **Torusg_3_15 (L=15 Gaussian):** v8.1 best = **285626556.0** (mean 285430239.2) vs B1 best = 285422369.0 (mean 285333508.0) -> **5W/0T/1L**; **+3,092,038.0 above MQLib-37 best (282,534,518.0)**.
- **Torus_3_8_50 (L=8 ±J, 2s):** v8.1 = **458.0** (exact optimum; +2.0 above MQLib-37 456.0).
- **Torusg_3_8 (L=8 Gaussian, 2s):** v8.1 = **41,684,814.0** (exact optimum; +156,312.0 above MQLib-37 41,528,502.0).

---

## 3. Full Blind L=14 Benchmarks (150 Disjoint Instances, Matched 1-Core 3000 ms Wall-Clock)
All blind seeds (`40001..40100` for Gaussian, `50001..50050` for ±J) are 100% disjoint from all dev seeds (`30001..30020`, `31001..31010`). **ALL 4 of 4 comparisons pass `p < 0.01` after Holm-Bonferroni correction (max Holm `p = 1.86e-09`)!**

| Blind L=14 Regime (n, budget) | v8.1 Solver | vs Tuned Baseline | W / T / L | Mean dE/N [best, worst] | Wilcoxon p (Holm) | Sign-Test p |
|---|---|---|---:|---:|---:|---:|
| **L=14 Gaussian** (n=100, 3000 ms) | `v81_gauss_1x20T` | **B1 (C-PT-tuned, 16T)** | **83 / 0 / 17** | -0.002729 [-0.00753, +0.00257] | 6.43e-14 (**1.93e-13**) | 1.31e-11 |
| **L=14 Gaussian** (n=100, 3000 ms) | `v81_gauss_1x20T` | **B2 (C-PT-ICM-tuned, 2x16T)** | **98 / 0 / 2** | -0.006003 [-0.01199, +0.00143] | 5.11e-18 (**2.05e-17**) | 7.97e-27 |
| **L=14 ±J** (n=50, 3000 ms) | `v81_pmj_2x32T` | **B1 (C-PT-tuned, 16T)** | **47 / 2 / 1** | -0.003761 [-0.00875, +0.00146] | 1.86e-9 (**1.86e-9**) | 3.48e-13 |
| **L=14 ±J** (n=50, 3000 ms) | `v81_pmj_2x32T` | **B2 (C-PT-ICM-tuned, 2x12T)** | **50 / 0 / 0** | -0.006472 [-0.01166, -0.00146] | 6.17e-10 (**1.23e-9**) | 1.78e-15 |

---

## 4. Independent Pure-NumPy Raw-Disk Verification & LevelGate Status
- **Raw-Disk Verifier (`verify_public_and_l14_v8_1.py`, ZERO C calls):** Verified **195** `.npz` files (**583** exact Hamiltonian recomputations + **133** direct MQLib edge-list Max-Cut recomputations + **712** JSON cross-checks). **Errors: `0`**, max relative error `4.736e-15`.
- **LevelGate (`level_gate_state.json`):** Levels 1 & 2 both completed Gate A and Gate B (`current_unlocked_level = 3`).