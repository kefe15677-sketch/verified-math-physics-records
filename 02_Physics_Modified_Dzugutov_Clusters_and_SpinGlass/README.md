# Modified Dzugutov Cluster Minima, 3D Spin Glasses, and QUBO Benchmarks

**Author:** Lilo Faafiti  
**Credit / acknowledgement:** Because of God, I could do this — because I don't even know algebra.  
**Date:** December 21, 2026  
**License:** CC-BY-4.0  
**Scope:** Computational benchmark results. Putative minima are not proofs of global optimality.

## Summary

### 1. Modified Dzugutov clusters: 9 new putative global minima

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

### 2. 3D spin glass (v8.1)

On all 43 MQLib 3D periodic cubic torus instances, compared with the MQLib 37-heuristic best-known values: **27 BEAT / 16 MATCH / 0 BELOW**. Also includes 150 blind L = 14 instances. Raw-disk verification: 195 solution files, 583 Hamiltonian checks, 0 errors.

### 3. General-graph QUBO / Max-Cut (v9.1)

69 benchmarks (57 official MQLib instances plus 12 instances on D-Wave Chimera C16 and Pegasus P12 topologies). Raw-disk verification: 163 solution files, 0 errors. On the 57 official MQLib instances, a deep multi-seed run scored 19 BEAT / 26 MATCH / 12 BELOW against the MQLib 37-heuristic best-known values, so these are benchmark comparisons, not a uniform record claim.

## Contents

- `verified_artifacts/clusters_v11_4/` — the 9 mDzugutov structures, 65-digit verification report and verifier.
- `verified_artifacts/spinglass_v8_1/` — spin-glass verified summaries, manifest and verifier.
- `verified_artifacts/qubo_v9_1/` — QUBO verified summaries and verifier.
- `zenodo_osf_metadata.json`, `SHA256SUMS.txt` (check with `sha256sum -c SHA256SUMS.txt`).

Note: several verifier scripts contain hard-coded paths to the original working folders and rewrite their reports there. To re-run them, work on a scratch copy and redirect those paths; the saved verification reports in this package are the recorded independent checks.

---
Because of God, I could do this — because I don't even know algebra.
