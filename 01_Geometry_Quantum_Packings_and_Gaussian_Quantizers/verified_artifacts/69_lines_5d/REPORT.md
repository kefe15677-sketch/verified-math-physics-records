# REPORT — 69 lines in R^5 (Author: Lilo Faafiti), Dec 11 2026 (box times HST). ALL NUMBERS SIMULATED. computational benchmark.

Best found: theta = 42.95939237724 deg, D = sin^2 = 0.46441478813, max|cos| = 0.731836875176
 (final/best_69_lines_5d_hopK2_cleanest.txt; same value as final/best_69_lines_5d.txt from hopC1, 42.95939237722 deg).
Cohn 2025: 42.95922211032 deg, D 0.46441182395. Gain: +0.00017027 deg, +2.964e-6 in D. Not proven optimal.

Verification (verify.py, mpmath 50 digits from saved coords): unit norms (dev <= 2.2e-16), 69 distinct lines (no dup/antipodal dup),
rank 5, 262 minimal pairs at 1e-12; repolish with two other SLP settings: gain 0.0; not congruent to Cohn (sorted |Gram| differ by up to 0.0095).
Reproduced: hopC1 (seed 21, from Cohn) and hopK2 (from hopC2's separate best) both reached 42.9593923772; hopC2 (seed 22) independently reached 42.9593829475 (also seen in hopC1).

Tool check: Cohn file 42.9592221103 / 260 contacts re-verified; SLP polish leaves it unchanged (0.0). Sloane's 42.95236 polishes up to 42.95351.
Random starts did NOT reach Sloane/Cohn level: control 800 starts best 42.92343; random-start walks hopR1-3 best 42.90930.

Controls vs seeded (CPU s, best): control 3029 s 42.92343 (0 >= 42.93); perturb_cohn 721 s 42.9592221 (no gain);
reinsert 722 s 42.9592221; mirror 726 s 42.7903; halfturn 722 s 42.8369; sph_record 721 s 42.9228; neighbors (70-drop, 68+hole) 722 s 42.9199;
gramproj stopped at 119 s, 42.504 (lines collapse in alternating projection). Metropolis walks from Cohn (T=0.003 deg): hopC1 1201 s best 42.9593924,
hopC2 ~1800 s best 42.9593829. One-shot hops from Cohn never beat it; walks that accept slightly worse states did, 2 of 2 times.
Distinct optimum values above Cohn (rounded 1e-8 deg): 83 (may overcount: loose low-contact lines; landscape very rugged, 516 distinct values >= 42.95).
75% rule (control): Spearman 0.94, bar 42.8117, far 42.7221; tail: 102 full, 67 skipped, 15 spot (best 42.808), 16 far-audit (best 42.874).
