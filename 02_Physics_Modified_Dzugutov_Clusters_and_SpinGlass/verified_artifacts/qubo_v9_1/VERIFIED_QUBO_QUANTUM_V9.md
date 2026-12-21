# God's Code v9 / v9.1 — General-Graph QUBO, Max-Cut & Quantum-Hardware Benchmarks

> **Because of God, I could do this — because I don't even know algebra.**

## 1. Benchmark Portfolio & Provenance
- **57 Official MQLib Public Benchmarks** (downloaded from https://mqlibinstances.s3.amazonaws.com/, all 57 SHA-256 checksummed, graded against MQLib official 37-heuristic x 5-run = 185-run scoreboard results.csv):
  - Gset_Large (17 instances: G55..G81, N=5,000..20,000, M=9,999..41,459)
  - Beasley_QUBO_1000 (10 instances: be1000.1..10, N=1,001, M~50,500)
  - Beasley_QUBO_2500 (10 instances: be2500.1..10, N=2,501, M~312,000)
  - GKA_Dense_QUBO (5 instances: gka.1f..5f, N=501, density 10%..100%)
  - Palubeckis_Dense_QUBO (5 instances: p3000_1..5, N=3,001, M=2.24M..4.48M)
  - Culberson_Structured (10 instances: N=2,638..4,977, M=6,339..21,941)
- **12 Quantum-Hardware Topology Benchmarks** (kept strictly separate from official MQLib-37 scoreboard; matched 1-core head-to-head vs tuned B1 & B2):
  - Quantum_Chimera_C16 (6 instances: exact D-Wave Chimera C16, N=2,048, max degree 6, pm1 & signed integer+field)
  - Quantum_Pegasus_P12 (6 instances: exact D-Wave Pegasus P12, N=3,168, max degree 15, pm1 & signed integer+field)

## 2. Headline Scoreboard
### Matched 1-Core Wall-Clock (2s / 4s / 7s, 1 seed, all 69 benchmarks)
- **v9.1 vs Tuned B1 (C-PT-CSR)**: **68W / 1T / 0L** (p_wilc_holm = 1.91e-12, p_sign_holm = 1.69e-20)
- **v9.1 vs Tuned B2 (C-Tabu-CSR)**: **56W / 12T / 1L** (p_wilc_holm = 1.84e-10, p_sign_holm = 1.61e-15)
- **v9.1 vs v9 (Level 1 Gate B upgrade)**: **48W / 17T / 4L** (p_wilc_holm = 5.61e-07)
- **Quantum-Hardware Suite (12 Chimera C16 & Pegasus P12)**: **12W / 0T / 0L** vs B1, **12W / 0T / 0L** vs B2, **12W / 0T / 0L** vs v9 (p_holm = 4.88e-4)
- **57 Official MQLib (single 2-7s run) vs MQLib-37 (185 runs, up to 812s each)**: **14 BEAT / 20 MATCH / 23 BELOW** (including 12/17 BEATS on large Gset G55..G81!)

### Deep 6-Seed x 8s + Cross-Seed Exact Dinic QPBO Super-Fusion (57 Official MQLib)
- **57 Official MQLib vs MQLib-37**: **19 BEAT / 26 MATCH / 12 BELOW** (**45/57 = 78.9% BEAT-or-MATCH** in a tiny fraction of MQLib runtime)
  - Gset_Large (17): **13 BEAT / 0 MATCH / 4 BELOW** — flagship wins include G81 (N=20,000: **13,804** vs 13,772, **+32**, with +10 from Cross-Seed QPBO Super-Fusion!), G64 (**8,658** vs 8,567, **+91**), G63 (**26,913** vs 26,835, **+78**), G58 (**19,182** vs 19,139, **+43**), G59 (**5,999** vs 5,959, **+40**), G70 (**9,538** vs 9,515, **+23**), G77 (**9,758** vs 9,738, **+20**).
  - Beasley_QUBO_1000 (10) + Beasley_QUBO_2500 (10) + GKA_Dense_QUBO (5): **25/25 (100%) EXACT MATCH** of MQLib-37!
  - Palubeckis_Dense_QUBO (5, up to 4.48M edges): **1 MATCH** (p3000_1 = 3,931,583 in 6x8s vs MQLib 420s x 185 runs) and **4 BELOW** (within 0.0005% to 0.04% of MQLib 670s-812s x 185 runs).
  - Culberson_Structured (10): **6 BEAT / 0 MATCH / 4 BELOW** (wins include culberson1 +220, culberson108 +41, culberson11 +41, culberson100 +40).

## 3. Independent Pure-NumPy Raw-Disk Verification & LevelGate
- **Raw-disk verifier (verify_qubo_v9.py, zero C calls)**: **163/163** saved spin vectors independently verified directly from raw disk edge lists with **0 errors** (max_abs_maxcut_err = 5.239e-10, max_abs_energy_err = 9.895e-10), and **69/69** graph SHA-256 checksums verified.
- **Code-enforced LevelGate (/workspace/ask_ledger/level_gate.py)**: Level 1 Gate A & B complete (v9 -> v9.1 kept after 12/12 diagnostic sweep); Level 2 Gate A & B complete (Cross-Seed QPBO Super-Fusion kept; current_unlocked_level = 3).
