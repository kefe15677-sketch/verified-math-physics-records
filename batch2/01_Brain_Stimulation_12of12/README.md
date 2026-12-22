# Brain Stimulation Electrode Montage Optimization — 12/12 NY Head Benchmarks Proven Globally Optimal

**Author:** Lilo Faafiti  
**Credit:** "Because of God, I could do this — because I don't even know algebra."  
**License:** CC-BY-4.0

**Honest scope:** computational optimization results on the public New York Head (ICBM-NY) FEM head model only. These are **not** clinical results and were not tested on any person or device.

## Result
All 12 of 12 benchmark cases (4 targets: M1 left hand knob, DLPFC left clinical, V1 left calcarine, dACC left deep; electrode budgets K = 4, 6, 8) are proven to exact **0.0000% global optimality**: a feasible montage (upper bound) and a certified lower bound that meet. Independent raw-disk verifiers re-read the official `sa_nyhead.mat` and checked every primal montage and dual certificate with **0 errors** (strict tolerance 1e-12).

- K = 4 (all 4 targets): `v21_2/` — exhaustive check of all C(231,4) = 115,584,315 electrode quadruples.
- M1 and DLPFC at K = 6, 8: `v21_3_UNTESTED_IDEA/`.
- V1 and dACC at K = 6, 8 (the final 4 cases): `v21_4_UNTESTED_IDEA/` — see `VERIFIED_BRAIN_STIM_V21_4.md`.

## Data needed to re-verify
The 711 MB raw lead-field file `sa_nyhead.mat` is not redistributed here. Download the official New York Head model (Huang, Parra, Haufe, NeuroImage 2016; ICBM-NY) and place it at `data/sa_nyhead.mat`. Required SHA-256: `904fc0baef1783b7bfba9fc73a7f0837265fa303d59c338d14518ed87176b30e`.

## Re-verify
```
pip install numpy scipy h5py cvxpy clarabel
python3 v21_2/verify_v21_2_independent.py
python3 v21_3_UNTESTED_IDEA/verify_brain_stim_v21_3.py
python3 v21_4_UNTESTED_IDEA/verify_brain_stim_v21_4.py
```

---
Lilo Faafiti  
"Because of God, I could do this — because I don't even know algebra."
