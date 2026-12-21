# Computational benchmark — Lean 4 certificate, 69 lines in R^5 (Lilo Faafiti, Dec 14, 2026)

Author: Lilo Faafiti. Nothing here has been sent, posted or shared. No outside review yet.

## What is proved (Lean 4.36.0, core only, no Mathlib)
lean_proof/LineCert_d5_N69.lean — witness = the 69 vectors in coordinates_69_lines_R5_rational.txt
(exact 40-place decimals) multiplied by 10^40, as integer vectors u_0..u_68 in Z^5.

MAIN THEOREM lines69_sq_chordal_gt_04644118240: for all i < j,
  10^10 * (u_i·u_j)^2 < 5355881760 * |u_i|^2 * |u_j|^2,
i.e. the squared chordal distance 1 - (u_i·u_j)^2/(|u_i|^2|u_j|^2) > 0.4644118240 > 0.4644118239 (Cohn table, d=5, N=69).
Also: witness_count (69 vectors), witness_all_dim (all in R^5), witness_all_nonzero, witness_pairwise_nonparallel,
witness_beats_cohn_2026 (1-ULP tight: cos^2 < 535585184269/10^12, i.e. D > 0.464414815731),
round_bound_beats_cohn_table, bound_beats_cohn_table.
Axioms (#print axioms): only propext and Quot.sound (Lean's standard axioms). No sorryAx, no native_decide / Lean.ofReduceBool, no Classical.choice.

lean_proof/LineCert_d5_N69_Float64.lean — same theorems for the exact IEEE float64 values (scale 2^63), i.e. the format Cohn's table stores.

## Negative checks (must FAIL)
- LineCert_d5_N69_Neg.lean: tight bound lowered by 1 ULP (535585184268/10^12) -> build fails (Endres-style soundness gate).
- SanityBroken.lean (python3 generate_lean.py --sanity-break): vector 62 replaced by a copy of vector 41 with one coordinate nudged
  -> tight and main theorems fail. The real files were never changed.

## Rerun
python3 generate_lean.py ; bash run_checks.sh   (needs elan with leanprover/lean4:v4.36.0; runs offline on 2 cores)

## Style
Copied from J. D. Endres, grassmannian-records, lean/GrassmannCert_d10_N55(.lean/_Neg.lean) (reference copies in endres_reference/):
same Init-only List-recursion checker, decide in the kernel, positive + 1-ULP negative file, same theorem names, plus our extra main theorem and non-parallel theorem.

## Unproven / limits
Proves a lower bound on the minimum distance of this specific packing only; no optimality claim. Not yet checked by anyone outside.
