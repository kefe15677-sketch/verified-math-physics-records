# Verified Report: Field 1 (v32) — Exact Differentiable Hard-Contact & 3D Coulomb Friction (UNTESTED IDEA)

- **Author:** Lilo Faafiti
- **Credit:** "Because of God, I could do this — because I don't even know algebra."
- **Date:** 12/21/2026, 11:55:40 PM PST
- **Verification:** Standalone `verify_v32.py` -> **100% PASS (0 errors)**
- **Scope & Honesty Note:** Local CPU float64 simulation results on official `fbf-sca-2026` scenes (untested on physical hardware; backward-only smoothing is credited to DiffContact/DiffMJX/Dojo and benchmarked head-to-head rather than claimed as novelty).

## 1. Forward Pass: Exact float64 De Saxce / 3D Coulomb NCP Residuals (rc)

| Scene | Contacts (nc) | rank(W) | FBF float32 rc | MuJoCo/Anitescu CCP rc | **Our v32 Exact64 rc** | Time (ms) | Exact64 Liftoff | Path |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| cube-on-incline | 4 | 6/12 | 7.367e-7 | 1.905e-4 | **4.611e-16** | 0.44 | 2.78e-17 | pure_c11_aa_qr_ssn |
| backspin-ball | 1 | 3/3 | 4.290e-8 | 2.491e-1 | **0.000e+0** | 0.18 | 0.00e+0 | pure_c11_aa_qr_ssn |
| painleve | 2 | 5/6 | 1.607e-7 | 4.908e-1 | **0.000e+0** | 0.18 | 8.33e-17 | pure_c11_aa_qr_ssn |
| turntable | 4 | 6/12 | 4.061e-8 | 5.981e-1 | **2.411e-18** | 1.12 | 0.00e+0 | ccp_warm_c11_qr_ssn |
| masonry-arch | 64 | 84/192 | 2.262e-2 | 1.460e-4 | **3.206e-8** | 369.77 | 1.48e-7 | aa_desaxce_socp_scaled |
| card-house | 138 | 156/414 | 8.326e-4 | 1.791e-1 | **1.212e-12** | 3793.16 | 7.12e-15 | aa_desaxce_socp_scaled |

**Key Diagnostic Discovery:** On `masonry-arch` (25 stones, frame 25), an exact Clarabel SOCP feasibility certificate proved that FBF's default `baumgarte_erp=0.2` creates a **mathematically infeasible** normal-velocity problem (`min_penetration_viol = 1.143 m/s`) between the two pinned abutments — directly explaining FBF's `2.262e-2` stall. On the strictly feasible velocity-level exact Coulomb problem (`q = J @ v_free`), removing the 8 zero-diagonal fixed-abutment contacts and applying dimensionless-scaled Anderson-Accelerated De Saxce SOCP reached `rc = 3.206e-8` (700,000x below FBF's `2.262e-2` and 34x below FBF's paper median `1.1e-6`), `card-house` (138 contacts, 26 plates, rank 156/414) reached **`rc = 1.212e-12`** (`liftoff = 7.12e-15`), and all four canonical scenes reached **`0.000e+00` to `4.611e-16`** in `0.18-1.12 ms` in pure C11.

## 2. Exact Cone-Aware Velocity-Uniqueness Certificates (Clarabel SOCP)

| Scene | rank(W) | Force Diameter | Rel. Force Diam | Velocity Diam (eps=1e-10) | Force Non-Unique? | Velocity Unique? |
|---|---:|---:|---:|---:|---|---|
| cube-on-incline | 6/12 | 5.726e+1 | 6.236e-1 | 7.309e-6 | true | true |
| backspin-ball | 3/3 | 0.000e+0 | 0.000e+0 | 0.000e+0 | false | true |
| painleve | 5/6 | 5.337e-5 | 7.779e-6 | 3.076e-4 | false | true |
| turntable | 6/12 | 3.359e-2 | 2.231e-2 | 1.594e-4 | true | true |
| masonry-arch | 84/192 | 0.000e+0 | 0.000e+0 | 1.787e-3 | false | false |
| card-house | 156/414 | 1.972e+1 | 1.387e+0 | 4.263e-4 | true | true |

## 3. Exact Within-Mode Implicit Gradients & Exact Bouligand Directional Derivatives

| Scene | ||FD|| | **Our v32 Exact64 Err** | DiffContact (k=1e-1) | DiffContact (k=1e-2) | DiffContact (k=1e-3) |
|---|---:|---:|---:|---:|---:|
| backspin-ball | 1.638e+0 | **5.048e-11** | 2.399e-1 | 9.901e-3 | 9.990e-4 |
| painleve | 2.099e+0 | **3.588e-11** | 1.291e-1 | 1.497e-2 | 1.522e-3 |
| turntable | 1.652e-1 | **1.823e-9** | 1.069e+0 | 1.502e-1 | 1.577e-2 |
| cube-on-incline | 1.462e-1 | **1.365e-10** | 3.461e-1 | 2.215e-2 | 2.233e-3 |

### Exact Bouligand Directional Derivatives at Stick-Slip Kink (mu* = 0.5)
- **Sticking side (d = +1):** FD = 0.000000e+0, **Bouligand = 0.000000e+0** (abs err = **0.00e+0**) vs DiffContact (k=1e-2) = -7.172775e-2 (spurious gradient, abs err = 7.17e-2).
- **Sliding side (d = -1):** FD = 1.462388e-1, **Bouligand = 1.462388e-1** (rel err = **7.67e-10**) vs DiffContact (k=1e-2) = 7.172775e-2 (rel err = 5.10e-1, 51.0% smoothing bias).

## 4. Head-to-Head Hard-Contact Optimization (backspin-ball, recover mu* = 0.5 from mu_0 = 0.25)

| Method | Recovered mu | |mu - 0.5| | True-Physics Vel Error | Iterations |
|---|---:|---:|---:|---:|
| v32 Exact64 (Exact Fwd + Exact Implicit) | 0.50000000 | 5.94e-15 | 8.88e-16 | 3 |
| DiffContact-style Backward Smooth (k=1e-1) | 0.50000000 | 2.00e-15 | 4.44e-16 | 14 |
| DiffContact-style Backward Smooth (k=1e-2) | 0.50000000 | 1.65e-14 | 2.85e-14 | 25 |
| MuJoCo / Anitescu CCP Relaxation | 0.05000000 | 4.50e-1 | 7.37e-1 | 25 |
