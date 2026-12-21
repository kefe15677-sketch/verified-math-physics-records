# VERIFIED PROTEIN FOLDING GROUND-STATE BENCHMARKS (v13)

**Credit:** Because of God, I could do this — because I don't even know algebra.  
**Date:** December 20, 2026 (HST, UTC-10)  
**Workspace:** `/workspace/protein_folding_v13_20261220_UNTESTED_IDEA/`  
**Status:** COMPLETE — 19/19 saved raw-disk conformations independently verified in pure Python (0 C calls, 65-digit `mpmath` for continuous AB; exact integer SAW + H-H contact count for 3D HP), **0 errors**.  
**LevelGate:** `runs/level_gate_v13.json` — Level 1 (Gate A & B) and Level 2 (Gate A & B) PASSED (`current_unlocked_level = 3`).

---

## 1. Deep 2020–2026 Literature-First Audit Summary
Before spending any heavy CPU time, we verified current 2020–2026 published best-known ground-state energies and full provenance (`tables/provenance.json`):
- **Suite A (3D HP Lattice — Simple Cubic & Face-Centered Cubic):**
  - Calibration: `3d1..3d4` (SC, `arXiv:2412.20329v1`, Dec 2024) and `FCC_S1, FCC_S2, FCC_H5` (FCC, PMC3908773).
  - Open 3D FCC HP targets: `F180_1` (`L=180`, published BKV `-320`, HPstruct unknown `?`), `F180_2` (`L=180`, published BKV `-321`, HPstruct unknown `?`), and `F180_3` (`L=180`, published heuristic BKV `-316`, CPSP HPstruct native `-378`) from Tsay & Su (*Proteome Science* 2013, PMC3908773), cross-checked against IOP 2022 REWL (`10.1088/1742-6596/2207/1/012001`) and 2014–2026 FCC HP literature.
- **Suite B (3D AB Off-Lattice — Bošković & Brest 2020, *Swarm & Evol. Comput.* 57:100708, `arXiv:1903.01456v2`):**
  - Verified Eqs. (1)–(2) verbatim against Table 12 (`1BXP = -5.610373` vs reported `-5.6104`, exact unit bond lengths).
  - Calibration: `1BXP, F13, 1BXL, F21`.
  - Open targets: 11 sequences (`1ARE, 2KGU, F34, 1AGT, 1CRN, F55, 2KAP, 1HVV, 1GK4, F89, 2EWH`, `L=29..98`) where DE2P ran derivative-free DE for 4 days on 64 AMD Opteron cores. (Excluded `1PCH` due to an 87-vs-88 character length discrepancy in Table 2 of the source paper.)

---

## 2. Calibration & Algorithmic Progression (LevelGate Proof)
- **Fast C Engines:** `src/fast_protein_v13.c` (`v13.0/v13.1`) and `src/fast_protein_v13_2.c` (`v13.2/v13.3`) compiled with `gcc -O3 -march=native -Wall -Wextra` (**0 warnings**).
- **Calibration:** 6/6 exact matches on small 3D HP (`3d1=-11, 3d2=-13, 3d3=-9, 3d4=-18, FCC_S1=-23, FCC_S2=-23`) and 4/4 exact 4-decimal ties on 3D AB (`1BXP=-5.610373, F13=-6.996117, 1BXL=-17.396180, F21=-16.554437`).
- **Level 1 Gate A -> B (`v13.0 -> v13.1`):** CSA + Soft-Core Ghost-Polymer Tunneling beat standard Basin-Hopping (`F34 -2.80`, `F55 -2.24`, `1CRN -1.20`); H-Core Guided PT + Bond-Rebridging beat standard PT (`FCC_H5 -67 vs -64`, `F180_1 -309 vs -298`).
- **Level 2 Gate A -> B (`v13.2 -> v13.3`):**
  - `v13.2` (Greedy-compact SAW init + Exposed-H Targeted Pull for HP; Hydrophobic-Gravity Funnel + Worst-A-Bead Targeted Kick for AB) jumped `F180_1 -> -318`, `F180_2 -> -324`, `F180_3 -> -331`, and improved Suite B by `-1.84` to `-4.07` (`F55: -48.38 -> -52.45`).
  - `v13.3` (Warm-started Low-T `0.12..1.5` Exposed-H Polish) produced the run's biggest breakthrough: **`F180_1: -318 -> -341`** and **`F180_2: -324 -> -345`**!

---

## 3. Independently Verified Results (Pure Python, ZERO C Calls, 0 Errors)

### Suite A — 3D FCC HP Lattice Protein Folding (`verify_exact_protein_v13.py`)
| ID | L | Lattice | Published BKV | HPstruct | Our Verified E | Margin vs BKV | Overlaps | Bad Bonds | Status |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| **F180_1** | 180 | FCC | -320 | Unknown (`?`) | **-341** | **-21** | 0 | 0 | **VERIFIED NEW BEAT** |
| **F180_2** | 180 | FCC | -321 | Unknown (`?`) | **-345** | **-24** | 0 | 0 | **VERIFIED NEW BEAT** |
| **F180_3** | 180 | FCC | -316 | -378 | **-331** | **-15** | 0 | 0 | **BEATS HEURISTIC BKV** (above HPstruct -378) |
| FCC_H5 | 48 | FCC | -70 | -70 | -67 | +3 | 0 | 0 | Non-beat (calibration check) |

*Honest distinction:* `F180_1 = -341` and `F180_2 = -345` beat the best published energies (`-320` and `-321`, where exact HPstruct ground states are unknown) by 21 and 24 H-H contacts respectively. `F180_3 = -331` beats the published heuristic benchmark `-316` by 15 contacts, but is NOT a global optimum because CPSP HPstruct already reported `-378`.

### Suite B — 3D AB Off-Lattice Protein Folding (Bošković & Brest 2020 Eqs. 1–2, 65-digit `mpmath`)
| ID | L | DE2P (2020) BKV | Our Verified E (mp65) | Diff vs BKV | Max Bond Err | `||grad E||_inf` | Status |
|---|---:|---:|---:|---:|---:|---:|---|
| 1BXP | 13 | -5.6104 | -5.610373 | +0.0000 | 1.2e-66 | 4.7e-08 | **EXACT TIE** |
| F13 | 13 | -6.9961 | -6.996117 | -0.0000 | 2.4e-66 | 1.2e-08 | **EXACT TIE** |
| 1BXL | 16 | -17.3962 | -17.396180 | +0.0000 | 1.2e-66 | 4.9e-08 | **EXACT TIE** |
| F21 | 21 | -16.5544 | -16.554437 | -0.0000 | 2.4e-66 | 6.9e-07 | **EXACT TIE** |
| 1ARE | 29 | -25.2883 | -24.996202 | +0.2921 | 2.4e-66 | 6.5e-07 | Non-beat |
| F34 | 34 | -31.3732 | -30.954358 | +0.4188 | 1.2e-66 | 5.5e-07 | Non-beat |
| 2KGU | 34 | -53.6756 | -52.325345 | +1.3503 | 2.4e-66 | 6.1e-07 | Non-beat |
| 1AGT | 38 | -66.2973 | -65.581461 | +0.7158 | 2.4e-66 | 1.6e-06 | Non-beat |
| 1CRN | 46 | -95.3159 | -92.575707 | +2.7402 | 2.4e-66 | 1.4e-06 | Non-beat |
| F55 | 55 | -54.9269 | -52.454478 | +2.4724 | 3.6e-66 | 1.1e-06 | Non-beat |
| 2KAP | 60 | -89.5013 | -84.545771 | +4.9555 | 4.7e-66 | 6.6e-06 | Non-beat |
| 1HVV | 75 | -101.6018 | -93.669732 | +7.9321 | 2.4e-66 | 5.4e-06 | Non-beat |
| 1GK4 | 84 | -112.3674 | -105.762242 | +6.6052 | 3.6e-66 | 4.9e-06 | Non-beat |
| F89 | 89 | -86.4318 | -80.034160 | +6.3976 | 4.7e-66 | 2.6e-06 | Non-beat |
| 2EWH | 98 | -257.0741 | -244.646025 | +12.4281 | 4.7e-66 | 1.0e-05 | Non-beat |

*Honest reporting:* Suite B achieved **0 new beats** against DE2P's 4-day 64-core 2020 records within our ~52-second compute slice, while matching all 4 calibration global minima to 4 decimal places and coming within `+0.29..+0.72` on `1ARE, F34, 1AGT`.

---

## 4. Saved Files
- `VERIFIED_PROTEIN_FOLDING_V13.md` & `VERIFIED_PROTEIN_FOLDING_V13.json`
- `tables/provenance.json` & `tables/benchmarks.json`
- `runs/level_gate_v13.json` & `runs/level2_gateA_results.json`
- `src/fast_protein_v13.c`, `src/fast_protein_v13_2.c`, `src/verify_exact_protein_v13.py`
- `conformations/hp_*.json` (4 exact 3D FCC integer SAW coordinates) & `conformations/ab_*.json` (15 exact 3D AB angle vectors)
