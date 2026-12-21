#!/usr/bin/env python3
"""
verify_tcount_v25.py -- Independent Raw-Disk Two-Method Exact Verifier for God's Code v25
Credit: "Because of God, I could do this — because I don't even know algebra."

Reads saved OpenQASM 2.0 (.qasm) and reference ATQ .npz files directly from raw disk and verifies:
  1. Exact qubit count == m (0 ancillas) and exact T + Tdg gate count == T_claimed < T_live.
  2. Method 1 (Exact Algebraic Proof mod 8): Gate-by-gate symbolic simulation of every CNOT/T/Tdg/S/Sdg/Z/CZ
     proving L_final == I_m and exact identity of ALL linear, quadratic, and cubic phase coefficients mod 8
     (mathematically proving exact unitary equivalence U_new == U_ATQ across all 2^m basis states).
  3. Method 2 (Independent Gate-by-Gate Basis-State Simulation): Executes raw QASM gates directly on
     10,000 random computational basis states x in {0,1}^m, confirming exact bitstring restoration and
     0 mod-8 phase discrepancy against the raw ATQ reference parity matrix.
"""

import json
import os
import re
import sys
import numpy as np


def parse_qasm(path):
    """Parse OpenQASM 2.0 circuit containing cx, t, tdg, s, sdg, z, cz."""
    n_qubits = None
    gates = []
    with open(path, "r") as f:
        for raw in f:
            line = raw.split("//")[0].strip()
            if not line or line.startswith("OPENQASM") or line.startswith("include"):
                continue
            m_qreg = re.match(r"^qreg\s+\w+\[(\d+)\];$", line)
            if m_qreg:
                n_qubits = int(m_qreg.group(1))
                continue
            m1 = re.match(r"^(t|tdg|s|sdg|z)\s+\w+\[(\d+)\];$", line)
            if m1:
                gates.append((m1.group(1), int(m1.group(2))))
                continue
            m2 = re.match(r"^(cx|cz)\s+\w+\[(\d+)\]\s*,\s*\w+\[(\d+)\];$", line)
            if m2:
                gates.append((m2.group(1), int(m2.group(2)), int(m2.group(3))))
                continue
            raise ValueError(f"Unsupported QASM line in {path}: {line}")
    if n_qubits is None:
        raise ValueError(f"No qreg found in {path}")
    return n_qubits, gates


def phase_poly_coeffs_from_parity_matrix(P):
    """
    Exact mod-8 polynomial coefficients of f(x) = sum_a (P[a] . x) (mod 8):
      (p . x) = sum_i p_i x_i - 2 sum_{i<j} p_i p_j x_i x_j + 4 sum_{i<j<k} p_i p_j p_k x_i x_j x_k (mod 8)
    Returns (lin[m] mod 8, quad[m,m] mod 8 upper-tri, cub[m,m,m] mod 8 upper-tri).
    """
    P = P.astype(np.int64)
    r, m = P.shape
    lin = np.sum(P, axis=0) % 8
    # Quadratic: (-2) * sum_a P[a,i] P[a,j] mod 8 for i < j
    quad_full = ((-2) * (P.T @ P)) % 8
    quad = np.triu(quad_full, k=1) % 8
    # Cubic: 4 * sum_a P[a,i] P[a,j] P[a,k] mod 8 for i < j < k
    P_u8 = (P & 1).astype(np.uint8)
    S3 = np.einsum("ai,aj,ak->ijk", P_u8, P_u8, P_u8) & 1
    cub = np.zeros((m, m, m), dtype=np.int64)
    for i in range(m):
        for j in range(i + 1, m):
            cub[i, j, j + 1 :] = (4 * S3[i, j, j + 1 :]) % 8
    return lin, quad, cub


def method1_algebraic_qasm_verify(n, gates, ref_lin, ref_quad, ref_cub):
    """
    Method 1: Independent gate-by-gate algebraic verifier over Z_8[x_0..x_{n-1}].
    Tracks exact GF(2) linear state of each wire and accumulates exact mod-8 phase polynomial.
    """
    # wire_lin[q] is bitmask (int) of input variables XORed on wire q
    wire_lin = [1 << q for q in range(n)]
    lin = np.zeros(n, dtype=np.int64)
    quad = np.zeros((n, n), dtype=np.int64)
    cub = np.zeros((n, n, n), dtype=np.int64)

    def add_parity_phase(mask, weight_mod8):
        bits = [i for i in range(n) if (mask >> i) & 1]
        k = len(bits)
        w = weight_mod8 % 8
        if w == 0 or k == 0:
            return
        # w * (xor_{i in bits} x_i) mod 8
        for i in bits:
            lin[i] = (lin[i] + w) % 8
        w2 = (-2 * w) % 8
        if w2 != 0 and k >= 2:
            for idx1 in range(k):
                i = bits[idx1]
                for idx2 in range(idx1 + 1, k):
                    j = bits[idx2]
                    quad[i, j] = (quad[i, j] + w2) % 8
        w4 = (4 * w) % 8
        if w4 != 0 and k >= 3:
            for idx1 in range(k):
                i = bits[idx1]
                for idx2 in range(idx1 + 1, k):
                    j = bits[idx2]
                    for idx3 in range(idx2 + 1, k):
                        l = bits[idx3]
                        cub[i, j, l] = (cub[i, j, l] + w4) % 8

    def add_cz_phase(mask1, mask2):
        # 4 * (mask1 . x) * (mask2 . x) mod 8
        b1 = [i for i in range(n) if (mask1 >> i) & 1]
        b2 = [j for j in range(n) if (mask2 >> j) & 1]
        for i in b1:
            for j in b2:
                if i == j:
                    lin[i] = (lin[i] + 4) % 8
                elif i < j:
                    quad[i, j] = (quad[i, j] + 4) % 8
                else:
                    quad[j, i] = (quad[j, i] + 4) % 8

    phase_w = {"t": 1, "tdg": 7, "s": 2, "sdg": 6, "z": 4}
    for g in gates:
        op = g[0]
        if op == "cx":
            wire_lin[g[2]] ^= wire_lin[g[1]]
        elif op in phase_w:
            add_parity_phase(wire_lin[g[1]], phase_w[op])
        elif op == "cz":
            add_cz_phase(wire_lin[g[1]], wire_lin[g[2]])
        else:
            raise ValueError(f"Unknown op: {op}")

    lin_map_ok = (wire_lin == [1 << q for q in range(n)])
    lin_ok = bool(np.array_equal(lin % 8, ref_lin % 8))
    quad_ok = bool(np.array_equal(quad % 8, ref_quad % 8))
    cub_ok = bool(np.array_equal(cub % 8, ref_cub % 8))
    return lin_map_ok and lin_ok and quad_ok and cub_ok, {
        "linear_map_identity": lin_map_ok,
        "linear_mod8_exact": lin_ok,
        "quadratic_mod8_exact": quad_ok,
        "cubic_mod8_exact": cub_ok,
    }


def method2_random_basis_sim(n, gates, ref_P, n_samples=10000, seed=20261221):
    """
    Method 2: Independent gate-by-gate simulation on n_samples random computational basis states x in {0,1}^n.
    """
    rng = np.random.default_rng(seed)
    X0 = rng.integers(0, 2, size=(n_samples, n), dtype=np.uint8)
    # Reference phase mod 8 directly from raw ATQ parity matrix: sum_a ((P[a] . x) mod 2) mod 8
    ref_parities = (X0.astype(np.uint16) @ ref_P.astype(np.uint16).T) & 1
    ref_phase = np.sum(ref_parities, axis=1) % 8

    # Gate-by-gate execution on state array X (n_samples, n)
    X = X0.copy()
    phase = np.zeros(n_samples, dtype=np.int64)
    pw = {"t": 1, "tdg": 7, "s": 2, "sdg": 6, "z": 4}
    for g in gates:
        op = g[0]
        if op == "cx":
            X[:, g[2]] ^= X[:, g[1]]
        elif op in pw:
            phase = (phase + pw[op] * X[:, g[1]]) % 8
        elif op == "cz":
            phase = (phase + 4 * (X[:, g[1]] & X[:, g[2]])) % 8

    state_err = int(np.sum(X != X0))
    phase_err = int(np.sum((phase % 8) != (ref_phase % 8)))
    return (state_err == 0 and phase_err == 0), {
        "samples": n_samples,
        "state_errors": state_err,
        "phase_errors": phase_err,
    }


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    manifest_path = os.path.join(base, "verified_records", "manifest.json")
    with open(manifest_path, "r") as f:
        manifest = json.load(f)

    atq_npz = np.load(os.path.join(base, "reference_benchmarks/benchmarks_no_gadgets.npz"))
    all_errors = 0
    report = []

    print("=== Independent Raw-Disk Two-Method Verifier (God's Code v25) ===")
    print('Credit: "Because of God, I could do this — because I don\'t even know algebra."')
    for rec in manifest["records"]:
        key = rec["key"]
        qasm_path = rec["qasm_path"]
        t_live = rec["T_live"]
        t_claimed = rec["T_new"]

        ref_P = atq_npz[key][0].astype(np.uint8)
        m_ref = ref_P.shape[1]

        n, gates = parse_qasm(qasm_path)
        t_count = sum(1 for g in gates if g[0] in ("t", "tdg"))
        cnot_count = sum(1 for g in gates if g[0] == "cx")

        ref_lin, ref_quad, ref_cub = phase_poly_coeffs_from_parity_matrix(ref_P)
        m1_ok, m1_info = method1_algebraic_qasm_verify(n, gates, ref_lin, ref_quad, ref_cub)
        m2_ok, m2_info = method2_random_basis_sim(n, gates, ref_P, n_samples=10000)

        strict_beat = (t_count < t_live)
        counts_ok = (n == m_ref and t_count == t_claimed)
        ok = m1_ok and m2_ok and strict_beat and counts_ok
        if not ok:
            all_errors += 1

        status = "PASS" if ok else "FAIL"
        print(
            f"  [{status}] {key:26s} | m={n} (0 anc) | T_live={t_live} -> T_new={t_count} "
            f"(delta={t_count - t_live:+d}) | CNOT={cnot_count} | M1_exact={m1_ok} | M2_10k_sim={m2_ok}"
        )
        report.append({
            "key": key,
            "status": status,
            "qubits": n,
            "ancillas": 0,
            "T_atq": int(ref_P.shape[0]),
            "T_live": t_live,
            "T_new": t_count,
            "delta_vs_live": t_count - t_live,
            "delta_vs_atq": t_count - int(ref_P.shape[0]),
            "cnot_count": cnot_count,
            "method1_algebraic_exact": m1_info,
            "method2_random_basis_10k": m2_info,
            "qasm_path": qasm_path,
        })

    print(f"\nSUMMARY: {len(report)} records checked, {all_errors} errors -> {'ALL PASS' if all_errors == 0 else 'FAILED'}")
    out_json = os.path.join(base, "verified_records", "verifier_report.json")
    with open(out_json, "w") as f:
        json.dump({"errors": all_errors, "records": report}, f, indent=2)
    sys.exit(0 if all_errors == 0 else 1)


if __name__ == "__main__":
    main()
