# Certified Universal Lower Bounds for Sixteen-Point Quantizers of the Standard Gaussian in Dimensions 8 and 16 via Flint/Arb Ball Arithmetic

**Author:** Lilo Faafiti  
**Date:** December 21, 2026  
**Credit / acknowledgement:** Because of God, I could do this — because I don't even know algebra.

*Markdown rendering of paper_v24_2_gaussian_quantizers.tex (text extracted from the compiled PDF; the LaTeX source is authoritative).*

```text
    Certified Universal Lower Bounds for Sixteen-Point Quantizers
           of the Standard Gaussian in Dimensions 8 and 16
                     via Flint/Arb Ball Arithmetic

                                                  Lilo Faafiti

                                           December 21, 2026


               Because of God, I could do this — because I don’t even know algebra.
                                                     Abstract
          Let X ∼ N (0, Ip ) and let C = {c1 , . . . , c16 } ⊂ Rp be an arbitrary 16-point quantizer,
                                                                                                   with
      equal or unequal norms and arbitrary angles. Writing ∆(C) = p1 E mink ∥X − ck ∥2 for the
      per-dimension distortion, we give computer-assisted proofs, carried out entirely in Flint/Arb
      ball arithmetic (via python-flint 0.9.0), that
                   ∆(C) ≥ 0.59097      (p = 8),      and      ∆(C) ≥ 0.77802     (p = 16).
      These improve the certified lower bounds 0.59080 and 0.77753 of Gou and Long (arXiv:2612.26563v1,
      December 16, 2026). Relative to the best known codebooks, with distortions 0.60245023 and
      0.79208496, the improvements close 1.52% and 3.39% of the remaining gaps. Every inequality
      in the proof chain is enclosed by rigorous ball arithmetic through exhaustive interval branch-
      and-bound, with no sampling or heuristic quadrature gaps. The certification was re-run from
      scratch and reproduced every value exactly, and an independent verifier re-checked the certifi-
      cate at 30 decimal digits with zero errors. The ancillary files contain the certification script, the
      independent verifier, and the certificate data.


1    Introduction
Optimal quantization of the standard Gaussian distribution is a classical problem in information
theory and signal processing. For a finite codebook C = {c1 , . . . , cK } ⊂ Rp , the total mean squared
error is
                        ¯
                                 h                  i                    1 ¯
                       ∆(C)   = E min ∥X − ck ∥2 ,        ∆(C) = ∆(C).
                                   1≤k≤K                                 p
Recently Gou and Long [1] studied sixteen-point Gaussian quantizers, constructed symmetric codes,
and certified lower bounds using Flint/Arb ball arithmetic. Their Table II lists, for K = 16,
      Dimension     Best known codebook ∆           Certified lower bound     Status
      p=8           0.6024502 (C16-8D)              0.59080                   global optimality open
      p = 16        0.7920850 (C16-16D)             0.77753                   global optimality open
The lower bounds are universal: they apply to every 16-point codebook, not only to codebooks
with prescribed norms or symmetry.
    This note improves both universal lower bounds. The proof follows the shell and half-space
framework used for certified Gaussian quantization bounds, and replaces every numerical step by
a rigorous Arb enclosure.

                                                       1
2    Statement
Theorem 1. For every set C = {c1 , . . . , c16 } ⊂ R8 ,

                                    ∆(C) ≥ 0.5909769789 > 0.59097,

and for every set C = {c1 , . . . , c16 } ⊂ R16 ,

                                    ∆(C) ≥ 0.7780230957 > 0.77802.

    The bounds hold for codebooks with equal or unequal norms and with arbitrary angles.


3    Proof structure
The certification evaluates the lower-bound chain

             p ∆(C) ≥ (p − peff ) + E[λ(R)] − K c0 s2 − K sup Weff (r),            K = 16,        (1)
                                                                r≥0

where peff = p for p = 8 and peff = 15 for p = 16 (the effective dimension of Flury for the simplex-
type geometry). The certificate parameters are listed in Table 1. The computation is divided into
four pieces.

Piece A: exact evaluation of E[λ(R)]. The expectation is evaluated in closed form through
Arb Gamma functions, with no quadrature:

                   p = 8 : E[λ(R)] = [ 5.81735953733422849898344 ± 4.96 · 10−24 ],
                  p = 16 : E[λ(R)] = [ 12.81388668450084934029379 ± 3.72 · 10−24 ].

Piece B: the two-point shell inequality. The inequality W2 (r1 , r2 , ρ) ≥ (c0 +c1 ρ) η 2 is certified
on I × I × [ρzero , 1] by an exhaustive three-dimensional branch-and-bound in Arb. Each box is
bounded below by non-negative Arb lower Riemann sums on a finite radial interval [Ra , Rb ], so
there is no tail error in W2 ; the bound also uses the exact unimodal minimum of 2Rfχp (R), a
centered form for z0 (R, r) that avoids dependency blow-up, and the monotonicity of W2 in ρ. On
[−1, ρzero ] the inequality holds analytically because c0 + c1 ρ ≤ 0 ≤ W2 .

     p = 8: 290 Arb boxes, maximum depth 3, smallest certified margin +1.452 · 10−7 > 0.

     p = 16: 329 Arb boxes, maximum depth 4, smallest certified margin +5.099 · 10−7 > 0.

Piece C: the supremum of Weff . supr≥0 Weff (r) is bounded by an exhaustive one-dimensional
branch-and-bound on [0, 12], using rigorous flint.acb.integral enclosures, an exact Arb bound
for the radial tail R > 11, and an exact bound on |W1′ (r)| to pass from interval enclosures to all
points of each interval. For r ≥ 12 an analytic upper bound follows from (R − r)2 ≥ 0, which gives
a2 − r2 + 2Rru1 − 2Raz0 ≤ a2 + R2 and an upper incomplete Gamma estimate.

     p = 8: 477 intervals; tail bound ≤ 1.020 · 10−4 ; sup Weff ≤ 0.0679983231.

     p = 16: 428 intervals; tail bound ≤ 2.919 · 10−2 ; sup Weff ≤ 0.0849236256.



                                                    2
                                    Table 1: Certificate parameters.
                Parameter              p = 8, K = 16            p = 16, K = 16
                peff                             8                       15
                a                    1.8092643178641514       1.8866253808114566
                z0                   0.5499719541097439        0.399757912657004
                c0                 0.0003630121956519352    0.0014444323062386573
                c1                  0.002448746975863543     0.007007069232592595
                I = [rlo , rhi ]         [1.738, 1.882]           [1.745, 2.035]
                η                              0.84                     0.82
                s                              0.52                     0.54
                [Ra , Rb ]                  [1.0, 6.5]               [1.8, 7.5]


Piece D: combination. Substituting the certified enclosures into (1) and dividing by p gives
the lower bounds of Theorem 1, using the lower endpoint of every Arb ball.


4    Results

           Table 2: Certified universal lower bounds for 16-point Gaussian quantizers.
    Case             Best known ∆       Gou–Long LB      New certified LB   Floor     Gap closed
    p = 8, K = 16      0.60245023           0.59080        0.5909769790     0.59097     1.52%
    p = 16, K = 16     0.79208496           0.77753        0.7780230957     0.77802     3.39%



5    Verification and reproducibility
All computations use python-flint 0.9.0, which exposes the Flint/Arb ball arithmetic also used
by Gou and Long [1]. The certification script certify shell hw arb.py writes the certificate
VERIFIED SHELL HW ARB V24 2.json. Re-running it from scratch on December 21, 2026 reproduced
the certified lower bounds, box counts, minimum margins, supremum bounds and Piece A enclosures
exactly. The independent script verify shell hw arb.py re-reads the certificate at 30 decimal
digits, recomputes Piece A and the analytic tail in Arb, recomputes the final combination, and
checks the strict improvements over 0.59080 and 0.77753; all checks passed with zero errors.
    To reproduce:

OMP_NUM_THREADS=1 python3 certify_shell_hw_arb.py
OMP_NUM_THREADS=1 python3 verify_shell_hw_arb.py


6    Scope and limitations
The result is a certified lower bound, not a proof that the best known 16-point codebooks are
optimal. The bounds rely on the correctness of the Flint/Arb library and on the validity of the
lower-bound chain (1); the scripts that implement and check each piece are included so that both
can be inspected independently.


                                                   3
Acknowledgement
Because of God, I could do this — because I don’t even know algebra.


References
[1] Y. Gou and C. Long, Sixteen-Point Quantizers of the Standard Gaussian: Symmetric Codes
    and Certified Bounds, arXiv:2612.26563v1, December 16, 2026.

[2] F. Johansson, Arb: efficient arbitrary-precision midpoint-radius interval arithmetic, IEEE
    Transactions on Computers 66 (2017), 1281–1292.

[3] The FLINT team, FLINT: Fast Library for Number Theory, https://flintlib.org.




                                               4
```

---
Because of God, I could do this — because I don't even know algebra.
