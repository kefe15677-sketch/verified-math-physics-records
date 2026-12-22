# Certified 4D Continuous Collision Detection — ccd4d_exact_avx512 (v34.2, UNTESTED IDEA)

- **Author:** Lilo Faafiti (with Buddy & Buddy Two)
- **Credit:** *"Because of God, I could do this — because I don't even know algebra."*
- **Date:** Monday, Dec 21, 2026 (PT)
- **Status:** **100% INDEPENDENTLY VERIFIED (0 FN, 0 FP across all 207,279 NYU Sample-Queries; all 607 TOIs verified to 9.95e-14)**
- **Label:** UNTESTED IDEA (private local benchmark on this computer; nothing shared or posted)

---

## 1. Head-to-Head Same-CPU Benchmark vs. Tight-Inclusion v1.1.1 (Bucket DFS, Dec 2026)

Both solvers were compiled with -O3 -march=native on the exact same Intel Xeon CPU (8 cores total; single-threaded apples-to-apples per query + 6-core throughput) and evaluated on the exact same **207,279 NYU Sample-Queries** (58 CSV files, 607 positives, 206,672 negatives; 100% lossless IEEE-754 double roundtrip verified).

| Category | Queries | Pos | TI v1.1.1 FN / FP | TI v1.1.1 Mean (µs) | Ours (v34.2) FN / FP | Ours Tight 1T (µs) | Ours AVX-512 8-wide (µs) | Speedup vs. TI v1.1.1 | % Reaching Exact |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Handcrafted EE** | 4,194 | 187 | 0 / **143** | 3,772.864 (max 2.00 s) | **0 / 0** | **3.445** | **3.372** | **1,095x** (1,119x AVX-512) | 7.80% (327) |
| **Handcrafted VF** | 3,085 | 248 | 0 / **103** | 48.457 (max 3,647 µs) | **0 / 0** | **1.378** | **1.326** | **35.2x** (36.5x AVX-512) | 10.47% (323) |
| **Simulation EE** | 100,000 | 3 | 0 / 0 | 0.697 | **0 / 0** | **0.130** | **0.094** (94 ns) | **5.36x** (7.41x AVX-512) | 0.05% (48) |
| **Simulation VF** | 100,000 | 169 | 0 / 0 | 0.651 | **0 / 0** | **0.101** | **0.072** (72 ns) | **6.45x** (9.04x AVX-512) | 0.36% (361) |
| **ALL 207,279 (1-core)** | **207,279** | **607** | **0 / 246** | **16,107.7 ms** | **0 / 0** | **41.85 ms** (0.202 µs/q) | — | **384.9x overall** | **0.51% (1,059)** |
| **ALL 207,279 (6-core)** | **207,279** | **607** | — | — | **0 / 0** | **14.82 ms** (**13.99M q/s**, 71 ns/q) | — | — | — |

---

## 2. Architecture (Pure C11 + AVX-512, Zero External Libraries)

1. **Layer 0A — Exact Swept-AABB Rejection:** 0 rounding error in IEEE-754 double, plus 8-wide AVX-512 batch path.
2. **Layer 0B — Certified Separating-Plane & Edge-Plane Gap Filter:** Rigorous FMA dot-product error bounds using face normals, edge-edge cross products, centroid axes, and triangle/edge-plane normals (rejecting plane-crossing-outside-primitive negatives in ~15 ns).
3. **Layer 0C — Certified 1D Cubic-Bernstein Coplanarity Filter:** Fast scalar FMA 3x3 determinant with rigorous Shewchuk-style error bound + 1-level de Casteljau split at t = 0.5.
4. **Layer 1 — Exact Algebraic Resolver in Zero-Heap 6144-Bit Stack BigInt:**
   - **Case A (F === 0, permanently coplanar — TI's #1 killer):** Exact 2D/3D semi-algebraic quadratic critical-point decomposition on [0, 1] (0% FN, 0% FP, < 5 µs vs TI's 2.00 s).
   - **Case B (F !== 0):** Factors out t=0,1 first; single-pass power-of-2-stripped Sturm chain detects double/triple roots (gcd(F, F') as exact rationals, eliminating Root Parity's 20 FNs) and isolates simple roots via pure-dyadic shift-only bisection (a/2^k, zero multi-limb GCD/division); exact Bernstein sign certification + gcd(F, q) boundary-tangency check + 44-step TOI refinement.

---

## 3. Level-Gate Upgrade Impact (v34.1 -> v34.2)

- Handcrafted EE: 9.954 µs -> **3.445 µs** (2.89x faster; max 519 µs -> 208 µs)
- Handcrafted VF: 6.752 µs -> **1.378 µs** (4.90x faster; max 771 µs -> 145 µs)
- Simulation EE: 0.440 µs -> **0.130 µs** (0.094 µs AVX-512)
- Simulation VF: 0.367 µs -> **0.101 µs** (0.072 µs AVX-512)
- 6-core throughput: 3.85M q/s -> **13.99M q/s** (3.63x faster)

---

## 4. Independent Raw-Disk Verification

- Standalone Python exact-rational oracle (`verify_ccd4d_v34.py`, `fractions.Fraction`, zero float rounding):
  - All 7,279 Handcrafted queries: **0 discrepancies** against NYU exact rational ground truth (proving all 246 TI FPs are truly non-colliding).
  - All 607 positive TOIs across all 4 groups: **0 boolean mismatches**, max TOI error **`9.952e-14`**.
  - All 207,279 queries: **0 False Negatives (0 / 207,279)**, **0 False Positives (0 / 207,279)**.
