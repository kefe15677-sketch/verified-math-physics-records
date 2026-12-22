# Verified Computational Results — Batch 2 (Lilo Faafiti)

**Author:** Lilo Faafiti  
**Credit:** "Because of God, I could do this — because I don't even know algebra."  
**License:** CC-BY-4.0

All results below are computational, independently verified results on standard public models and benchmarks. None is a physical lab, hardware, or clinical result.

Earlier published packages (Geometry/Quantum, Physics, Biology & Medical) are in the repository root folders `01_`, `02_`, `03_` from the first batch, with Zenodo DOIs 10.5281/zenodo.25502215, 10.5281/zenodo.25502317 and 10.5281/zenodo.25502366.

## Batch 2 packages

| Folder | Result | Independent verification |
|---|---|---|
| `batch2/01_Brain_Stimulation_12of12/` | Brain stimulation montages on the NY Head model: 12/12 cases proven globally optimal (0.0000% gap) | PASS, 0 errors |
| `batch2/02_Certified_4D_CCD_v34_2/` | Certified 4D continuous collision detection: 0 missed collisions and 0 false alarms on all 207,279 NYU queries, 384.9x faster overall than Tight-Inclusion v1.1.1 on the same CPU | Exact-rational oracle re-run on all 207,279 queries: 0 FN, 0 FP |
| `batch2/03_Power_Grid_BESS_v31_2/` | IEEE 33/69-bus battery placement: all 22/22 benchmarks proven globally optimal | PASS, 0 errors |
| `batch2/04_Plating_Free_Fast_Charging_v28_3/` | Plating-free Li-ion fast charging, full DFN model: 6/6 cases | PASS, 0 errors |
| `batch2/05_Battery_Electrode_Packing_v29_3/` | Electrode packing and tortuosity: 5/5 loadings beat v29.2 and Hashin-Shtrikman | PASS, 0 errors |
| `batch2/06_Exact_Differentiable_Hard_Contact_Coulomb_v32/` | Exact differentiable hard contact and 3D Coulomb friction on the 6 FBF scenes | PASS, 0 errors |

Each folder has its own README with the honest scope, caveats, and re-verification steps. Large public input datasets (NY Head `sa_nyhead.mat`, NYU Sample-Queries, the FBF repository) are not redistributed; each README links to the public source.

---
Lilo Faafiti  
"Because of God, I could do this — because I don't even know algebra."
