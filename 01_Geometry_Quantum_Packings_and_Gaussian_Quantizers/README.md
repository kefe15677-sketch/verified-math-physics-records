# Geometry, Quantum Packings, Gaussian Quantizer Lower Bounds, and Quantum Circuit T-count Records

**Author:** Lilo Faafiti  
**Credit / acknowledgement:** Because of God, I could do this — because I don't even know algebra.  
**Date:** December 21, 2026  
**License:** CC-BY-4.0  
**Scope:** Computational and computer-assisted mathematical results. Nothing in this package has been submitted to any public table or repository.

## Summary

This package collects verified results on packings in Grassmannians, on the 5-dimensional sphere, in complex projective space, and certified universal lower bounds for 16-point Gaussian quantizers, and new verified quantum circuit T-count records.

### 1. Packing improvements (309 verified strict improvements)

| Group | Count | Reference tables |
|---|---:|---|
| Real Grassmannian packings, lines / 2-planes / 3-planes, dimensions 5 to 8 | 251 | MIT / Henry Cohn Grassmannian packing tables |
| Spherical codes on the 4-sphere S^4 | 29 | spherical-codes.org |
| Complex line packings Gr_C(1, d) | 29 | Game of Sloanes |

Every configuration was saved as text and re-read with high-precision arithmetic (50 to 80 digits), with 0 verification errors. These are numerically verified improvements of best-known values, **not proofs of optimality**. Many are small "micro-polish" improvements: of the 29 spherical beats, 27 are micro-polishes, mostly within the 12-digit rounding of the published table; of the 18 8-dimensional line beats, 1 is a micro-polish. Published tables may have changed after the copies used for comparison (saved December 20, 2026).

### 2. 69 lines in R^5

An exact rational certificate and a Lean 4 certificate (Lean 4.36.0, no Mathlib, no `sorry`, no `native_decide`) show that 69 lines in R^5 attain a squared chordal distance above 0.4644118240, beating the table value 0.4644118239 (minimum angle about 42.9593940 degrees versus 42.9592221103 degrees). The two main Lean files check successfully; `LineCert_d5_N69_Neg.lean` and `SanityBroken.lean` are deliberate negative controls and are expected to fail.

### 3. Formal Flint/Arb universal lower bounds for 16-point Gaussian quantizers (new, December 21, 2026)

For every 16-point quantizer of the standard Gaussian in R^p (equal or unequal norms, arbitrary angles), certified with Flint/Arb ball arithmetic (python-flint 0.9.0):

| Case | Best known codebook distortion | Gou & Long Arb lower bound (Dec 16, 2026) | New certified lower bound | Guaranteed 5-decimal floor |
|---|---:|---:|---:|---:|
| d = 8, K = 16 | 0.60245023 | 0.59080 | 0.5909769790 | **0.59097** |
| d = 16, K = 16 | 0.79208496 | 0.77753 | 0.7780230957 | **0.77802** |

This closes 1.52% (8D) and 3.39% (16D) of the open gap between the previous lower bound and the best known codebook. The certification script was re-run from scratch on December 21, 2026 and reproduced every certified value exactly; the independent verifier passed all checks at 30 decimal digits with 0 errors.

The manuscript is in `manuscript/`: `paper_v24_2_gaussian_quantizers.tex` (arXiv-ready LaTeX source), plus a Markdown rendering and the compiled PDF.

### 4. Quantum circuit T-count records (v25, new, December 21, 2026)

Two new verified 0-ancilla T-count records on the AlphaTensor-Quantum `benchmarks_no_gadgets` suite, under the same no-gadgets / 0-ancilla rules, beating the December 2, 2026 results of Wang (arXiv:2612.03497) and AlphaTensor-Quantum (Nature Machine Intelligence, 2025). A further **31** benchmarks tied the live December 2026 best-known T-counts.

| Benchmark | Qubits | Ancillas | AlphaTensor-Quantum (2025) | FastTODD / TOHPE (2025) | Wang (Dec 2, 2026) | New (v25) | Change vs Dec 2026 best |
|---|---:|---:|---:|---:|---:|---:|---:|
| `hamming_15_high_block8` | 58 | 0 | 100 | 100 | 97 | **95** | -2 |
| `qcla_mod_7_block2` | 59 | 0 | 104 | 104 | 102 | **100** | -2 |

The independent verifier `quantum_tcount_v25/verify_tcount_v25.py` checks each circuit in two ways: an exact mod-8 algebraic proof over the phase polynomial (linear map equal to the identity, and all linear, quadratic and cubic phase coefficients equal mod 8), and a gate-by-gate simulation on 10,000 random basis states. Re-run on December 21, 2026 after packaging: both circuits PASS, 0 errors. These are verified circuit constructions with lower T-counts, not proofs that the T-counts are minimal.

## Contents

- `verified_artifacts/` — verified summaries, certificates, coordinate data and independent verification scripts for the packings and the 69-line result.
- `verified_artifacts/gaussian_quantizer_v24_2_arb/` — `certify_shell_hw_arb.py`, `verify_shell_hw_arb.py`, `VERIFIED_SHELL_HW_ARB_V24_2.json`, `VERIFIED_SHELL_HW_ARB_V24_2.md`.
- `manuscript/` — Gaussian quantizer lower-bound manuscript.
- `quantum_tcount_v25/` — verified T-count report and JSON, the two verified OpenQASM circuits (`hamming_15_high_block8` T=95, `qcla_mod_7_block2` T=100), the independent verifier, the record manifest and verifier report, and the public AlphaTensor-Quantum reference decompositions (`reference_benchmarks/benchmarks_no_gadgets.npz`, Apache-2.0 license included).
- `zenodo_osf_metadata.json` — deposit metadata.
- `SHA256SUMS.txt` — checksums; check with `sha256sum -c SHA256SUMS.txt`.

## Reproducing the Gaussian quantizer certificate

Requires Python with `python-flint` 0.9.0.

```bash
cd verified_artifacts/gaussian_quantizer_v24_2_arb
OMP_NUM_THREADS=1 python3 certify_shell_hw_arb.py   # rewrites VERIFIED_SHELL_HW_ARB_V24_2.json in this folder; run on a copy
OMP_NUM_THREADS=1 python3 verify_shell_hw_arb.py
```

```bash
cd verified_artifacts/69_lines_5d && python3 certify_69_lines.py coordinates_69_lines_R5_rational.txt
cd ../69_lines_lean/lean_proof && lean LineCert_d5_N69.lean
```

```bash
cd quantum_tcount_v25 && python3 verify_tcount_v25.py   # needs numpy; rewrites verified_records/verifier_report.json, so run on a copy
```

---
Because of God, I could do this — because I don't even know algebra.
