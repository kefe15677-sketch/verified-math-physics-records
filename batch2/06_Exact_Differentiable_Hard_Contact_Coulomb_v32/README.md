# Exact Differentiable Hard Contact and 3D Coulomb Friction (v32)

**Author:** Lilo Faafiti  
**Credit:** "Because of God, I could do this — because I don't even know algebra."  
**License:** CC-BY-4.0

**Honest scope:** local CPU float64 simulation on the six official scenes of the public `fbf-sca-2026` benchmark (https://github.com/matthcsong/fbf-sca-2026). Not tested on physical hardware. Backward-only contact smoothing was already published by DiffContact, DiffMJX and Dojo; it is used here only as a comparison, not claimed as new.

## Result
- Forward 3D Coulomb residuals: cube-on-incline 4.6e-16, backspin-ball 0, Painleve 0, turntable 2.4e-18, card house (138 contacts) 1.2e-12, masonry arch (64 contacts) 3.2e-8, each lower than both the FBF float32 and the MuJoCo/Anitescu CCP baselines on the same problem.
- Exact within-mode implicit gradients agree with finite differences to 1.8e-9 or better; exact Bouligand directional derivatives at the stick-slip kink match finite differences (stick side error 0, slide side relative error 7.7e-10), while smoothed backward gradients show large bias there.
- Standalone independent verifier `verify_v32.py`: **100% PASS, 0 errors**.

## Honest caveats
- On the masonry arch, the cone-aware velocity-uniqueness certificate gives a velocity diameter of 1.79e-3, above the 1e-3 uniqueness threshold, so post-impact velocity uniqueness is **not** certified for that scene.
- On the masonry arch with FBF's default Baumgarte stabilization (`baumgarte_erp=0.2`), an exact SOCP certificate shows the stabilized normal-velocity problem is mathematically infeasible. Our masonry-arch result is for the strictly feasible velocity-level problem (`q = J v_free`), so it is not a like-for-like comparison with FBF's stabilized run.
- The masonry-arch residual 3.2e-8 is above machine precision; the 1e-11 target was met on the other five scenes.

## Files
`coulomb_exact64.c`, `coulomb_residual_oracle.py`, `coulomb_diff_cert.py`, `run_stage2_coulomb64.py`, `extract_fbf_snapshots.py`, `verify_v32.py`, `snapshots/` (saved contact problems and solutions), `VERIFIED_COULOMB_V32.md/.json`. The third-party FBF repository is not redistributed; clone it from its authors. In the release copies, local absolute paths were changed to relative paths.

## Re-verify
```
pip install numpy scipy clarabel
python3 verify_v32.py
```

---
Lilo Faafiti  
"Because of God, I could do this — because I don't even know algebra."
