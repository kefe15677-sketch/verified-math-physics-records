# Certified 4D Continuous Collision Detection (v34.2) — 0 Missed Collisions, 0 False Alarms on 207,279 NYU Queries

**Author:** Lilo Faafiti  
**Credit:** "Because of God, I could do this — because I don't even know algebra."  
**License:** CC-BY-4.0

**Honest scope:** computational benchmark on the public NYU continuous-collision-detection Sample-Queries, timed on one Intel Xeon CPU against Tight-Inclusion v1.1.1 compiled on the same CPU. Not a hardware or product claim.

## Result
| Category | Queries | Tight-Inclusion v1.1.1 FN / FP | Ours FN / FP | Speedup vs Tight-Inclusion |
|---|---:|---:|---:|---:|
| Handcrafted edge-edge | 4,194 | 0 / 143 | **0 / 0** | 1,095x (1,119x with AVX-512 8-wide) |
| Handcrafted vertex-face | 3,085 | 0 / 103 | **0 / 0** | 35.2x (36.5x AVX-512) |
| Simulation edge-edge | 100,000 | 0 / 0 | **0 / 0** | 5.36x (7.41x AVX-512) |
| Simulation vertex-face | 100,000 | 0 / 0 | **0 / 0** | 6.45x (9.04x AVX-512) |
| **All** | **207,279** | **0 / 246** | **0 / 0** | **384.9x overall (single core)** |

6-core throughput: 13.99 million queries per second.

## Independent verification
A standalone Python exact-rational oracle (`verify_ccd4d_v34.py`, `fractions.Fraction`) was re-run over **all 207,279 queries** for this release: 0 false negatives, 0 false positives. All 607 positive times of impact match the oracle to a maximum absolute error of 9.95e-14.

## Files
- `ccd4d_exact_avx512.c` — pure C11 + AVX-512 solver, no external libraries.
- `verify_ccd4d_v34.py` — independent exact-rational oracle.
- `ccd4d_v34_raw_results.json`, `ccd4d_v34_tois.csv`, `VERIFIED_CCD4D_V34.md/.json` — results.
- `ti_v111_results.json`, `bench_ti.cpp` — Tight-Inclusion baseline results and benchmark harness.

## Data
The NYU Sample-Queries (https://github.com/Continuous-Collision-Detection/Sample-Queries) are not redistributed here. Place the packed query file at `data/nyu_sample_queries.bin` (file list in `nyu_sample_queries_meta.json`). In the release copies, absolute local paths were changed to paths relative to this folder; nothing else in the solver or verifier was changed.

## Build
```
gcc -O3 -march=native -o ccd4d_exact_avx512 ccd4d_exact_avx512.c -lm   # AVX-512 CPU
./ccd4d_exact_avx512
python3 verify_ccd4d_v34.py
```

---
Lilo Faafiti  
"Because of God, I could do this — because I don't even know algebra."
