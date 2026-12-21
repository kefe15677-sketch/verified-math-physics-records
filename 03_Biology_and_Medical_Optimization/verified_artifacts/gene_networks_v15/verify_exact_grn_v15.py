#!/usr/bin/env python3
"""
Independent Pure-Python Exact Raw-Disk Verifier for v15 Gene Regulatory Networks.
ZERO C calls. ZERO recursion (iterative Shunting-Yard parser + flat gate evaluator).
Parses raw .bnet files directly from disk and verifies:
  1. Fixed points: exact f(x) == x for all N genes (0 mismatches).
  2. Cyclic attractors: exact period T >= 2, f(x_t) == x_{(t+1)%T}, all states distinct.
  3. Trap spaces: f_3(s) refines s under 3-valued Kleene logic.
  4. Global minimal control sets: 3-valued Kleene propagation from (*, ..., *) with
     pinned control genes (and fixed env inputs if specified) converges to all target
     phenotype genes fixed to their exact target values (100% sound over all 2^N states!).
  5. Feedback Vertex Sets (MFVS): deleting FVS nodes from the directed interaction graph
     of internal (non-input) nodes yields a 100% exact DAG (verified by Kahn's topological sort).

Credit: Because of God, I could do this — because I don't even know algebra.
"""
from __future__ import annotations
import json
import re
import sys
from collections import deque
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

TOKEN_RE = re.compile(r"\s*(?:([A-Za-z_][A-Za-z0-9_]*)|([01])|([&|!()])|(.))")

# Flat gate opcodes:
# 0: CONST0
# 1: CONST1
# 2: VAR (a = var_idx)
# 3: NOT (a = gate_idx)
# 4: AND (a = gate_idx, b = gate_idx)
# 5: OR  (a = gate_idx, b = gate_idx)
OP_CONST0 = 0
OP_CONST1 = 1
OP_VAR = 2
OP_NOT = 3
OP_AND = 4
OP_OR = 5


class BNetModel:
    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.raw_text = self.path.read_text(encoding="utf-8")
        self.names: List[str] = []
        self.name_to_idx: Dict[str, int] = {}
        self.raw_rules: Dict[str, str] = {}
        self.input_names: List[str] = []
        self.internal_names: List[str] = []
        # Flat compiled gates across all rules:
        # gates[g] = (op, a, b), rule_root[var_idx] = gate_idx
        self.gates: List[Tuple[int, int, int]] = []
        self.rule_root: List[int] = []
        self.deps: List[Set[int]] = []
        self._parse()

    def _tokenize(self, expr: str) -> List[Tuple[str, str]]:
        tokens: List[Tuple[str, str]] = []
        pos = 0
        n = len(expr)
        while pos < n:
            m = TOKEN_RE.match(expr, pos)
            if not m:
                raise ValueError(f"Unexpected char at {pos} in {expr!r}")
            pos = m.end()
            if m.group(1):
                tokens.append(("ID", m.group(1)))
            elif m.group(2):
                tokens.append(("CONST", m.group(2)))
            elif m.group(3):
                tokens.append((m.group(3), m.group(3)))
            elif m.group(4):
                raise ValueError(f"Illegal token {m.group(4)!r} in {expr!r}")
        return tokens

    def _compile_expr_iterative(self, expr: str) -> Tuple[int, Set[int]]:
        """Iterative Shunting-Yard parser compiling directly into flat self.gates."""
        tokens = self._tokenize(expr)
        # Operator precedence: '!' (3, right-assoc), '&' (2, left-assoc), '|' (1, left-assoc)
        prec = {"!": 3, "&": 2, "|": 1}
        val_stack: List[int] = []
        op_stack: List[str] = []
        deps: Set[int] = set()

        def apply_op(op: str) -> None:
            if op == "!":
                a = val_stack.pop()
                g = len(self.gates)
                self.gates.append((OP_NOT, a, -1))
                val_stack.append(g)
            elif op == "&":
                b = val_stack.pop()
                a = val_stack.pop()
                g = len(self.gates)
                self.gates.append((OP_AND, a, b))
                val_stack.append(g)
            elif op == "|":
                b = val_stack.pop()
                a = val_stack.pop()
                g = len(self.gates)
                self.gates.append((OP_OR, a, b))
                val_stack.append(g)
            else:
                raise ValueError(f"Unknown op {op}")

        for kind, tok in tokens:
            if kind == "CONST":
                g = len(self.gates)
                self.gates.append((OP_CONST1 if tok == "1" else OP_CONST0, -1, -1))
                val_stack.append(g)
            elif kind == "ID":
                vidx = self.name_to_idx[tok]
                deps.add(vidx)
                g = len(self.gates)
                self.gates.append((OP_VAR, vidx, -1))
                val_stack.append(g)
            elif kind == "(":
                op_stack.append("(")
            elif kind == ")":
                while op_stack and op_stack[-1] != "(":
                    apply_op(op_stack.pop())
                if not op_stack or op_stack[-1] != "(":
                    raise ValueError(f"Mismatched ')' in {expr!r}")
                op_stack.pop()
            elif kind == "!":
                # Right-associative unary prefix
                op_stack.append("!")
            elif kind in ("&", "|"):
                p = prec[kind]
                while op_stack and op_stack[-1] != "(" and prec[op_stack[-1]] >= p:
                    apply_op(op_stack.pop())
                op_stack.append(kind)
            else:
                raise ValueError(f"Unexpected token {(kind, tok)}")

        while op_stack:
            top = op_stack.pop()
            if top == "(":
                raise ValueError(f"Mismatched '(' in {expr!r}")
            apply_op(top)

        if len(val_stack) != 1:
            raise ValueError(f"Invalid expression {expr!r}: stack={val_stack}")
        return val_stack[0], deps

    def _parse(self) -> None:
        lhs_order: List[str] = []
        for raw_line in self.raw_text.splitlines():
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            if line.lower().startswith("targets,") or line.lower().startswith("targets "):
                continue
            if "," not in line:
                continue
            lhs, rhs = line.split(",", 1)
            lhs = lhs.strip()
            rhs = rhs.strip()
            if lhs not in self.raw_rules:
                lhs_order.append(lhs)
            self.raw_rules[lhs] = rhs

        rhs_syms: Set[str] = set()
        for rhs in self.raw_rules.values():
            for m in TOKEN_RE.finditer(rhs):
                if m.group(1):
                    rhs_syms.add(m.group(1))

        lhs_set = set(lhs_order)
        missing_lhs = sorted(rhs_syms - lhs_set)
        self.names = list(lhs_order) + missing_lhs
        self.name_to_idx = {n: i for i, n in enumerate(self.names)}
        for m in missing_lhs:
            self.raw_rules[m] = m

        self.gates = []
        self.rule_root = []
        self.deps = []
        self.input_names = []
        self.internal_names = []

        for idx, name in enumerate(self.names):
            rhs = self.raw_rules[name]
            root, d = self._compile_expr_iterative(rhs)
            self.rule_root.append(root)
            self.deps.append(d)
            g = self.gates[root]
            if name in missing_lhs or (g[0] == OP_VAR and g[1] == idx):
                self.input_names.append(name)
            else:
                self.internal_names.append(name)

    @property
    def n(self) -> int:
        return len(self.names)

    def step_sync(self, state: List[int]) -> List[int]:
        ng = len(self.gates)
        reg = [0] * ng
        gates = self.gates
        for i in range(ng):
            op, a, b = gates[i]
            if op == OP_CONST0:
                reg[i] = 0
            elif op == OP_CONST1:
                reg[i] = 1
            elif op == OP_VAR:
                reg[i] = state[a]
            elif op == OP_NOT:
                reg[i] = 1 - reg[a]
            elif op == OP_AND:
                reg[i] = reg[a] & reg[b]
            else:
                reg[i] = reg[a] | reg[b]
        return [reg[r] for r in self.rule_root]

    def step_kleene(self, state: List[Optional[int]]) -> List[Optional[int]]:
        """Exact 3-valued Kleene evaluation over {0, 1, None}."""
        ng = len(self.gates)
        # Encode as (can0, can1) booleans
        c0 = [False] * ng
        c1 = [False] * ng
        gates = self.gates
        for i in range(ng):
            op, a, b = gates[i]
            if op == OP_CONST0:
                c0[i] = True
            elif op == OP_CONST1:
                c1[i] = True
            elif op == OP_VAR:
                v = state[a]
                if v == 0:
                    c0[i] = True
                elif v == 1:
                    c1[i] = True
                else:
                    c0[i] = True
                    c1[i] = True
            elif op == OP_NOT:
                c0[i] = c1[a]
                c1[i] = c0[a]
            elif op == OP_AND:
                c0[i] = c0[a] or c0[b]
                c1[i] = c1[a] and c1[b]
            else:  # OP_OR
                c0[i] = c0[a] and c0[b]
                c1[i] = c1[a] or c1[b]
        out: List[Optional[int]] = [None] * self.n
        for i, r in enumerate(self.rule_root):
            if c0[r] and not c1[r]:
                out[i] = 0
            elif c1[r] and not c0[r]:
                out[i] = 1
            else:
                out[i] = None
        return out

    def kleene_propagate(self, pinned: Dict[str, int], max_iters: int = 2000) -> Tuple[List[Optional[int]], int]:
        state: List[Optional[int]] = [None] * self.n
        pinned_idx: Dict[int, int] = {}
        for k, v in pinned.items():
            idx = self.name_to_idx[k]
            assert v in (0, 1)
            pinned_idx[idx] = int(v)
            state[idx] = int(v)

        for it in range(1, max_iters + 1):
            nxt = self.step_kleene(state)
            for idx, v in pinned_idx.items():
                nxt[idx] = v
            if nxt == state:
                return state, it
            state = nxt
        return state, max_iters

    # --- EXACT VERIFICATION METHODS ---

    def verify_fixed_point(self, state_bits: List[int]) -> Tuple[bool, int]:
        if len(state_bits) != self.n:
            return False, -1
        nxt = self.step_sync(state_bits)
        mismatches = sum(1 for a, b in zip(state_bits, nxt) if a != b)
        return mismatches == 0, mismatches

    def verify_cycle(self, states: List[List[int]]) -> Tuple[bool, str]:
        T = len(states)
        if T < 2:
            return False, f"period {T} < 2"
        seen = set()
        for t, s in enumerate(states):
            if len(s) != self.n:
                return False, f"len mismatch at t={t}"
            key = tuple(s)
            if key in seen:
                return False, f"duplicate state at t={t}"
            seen.add(key)
        for t in range(T):
            nxt = self.step_sync(states[t])
            if nxt != states[(t + 1) % T]:
                return False, f"transition mismatch at t={t}"
        return True, f"exact period {T}"

    def verify_trap_space(self, partial: Dict[str, int]) -> Tuple[bool, int]:
        state: List[Optional[int]] = [None] * self.n
        for k, v in partial.items():
            state[self.name_to_idx[k]] = int(v)
        nxt = self.step_kleene(state)
        mismatches = 0
        for k, v in partial.items():
            if nxt[self.name_to_idx[k]] != v:
                mismatches += 1
        return mismatches == 0, mismatches

    def verify_global_control(
        self,
        control: Dict[str, int],
        target: Dict[str, int],
        env_inputs: Optional[Dict[str, int]] = None,
    ) -> Tuple[bool, Dict[str, Optional[int]], int]:
        pinned = dict(env_inputs or {})
        pinned.update(control)
        final_state, iters = self.kleene_propagate(pinned)
        reached = {k: final_state[self.name_to_idx[k]] for k in target}
        ok = all(reached[k] == int(v) for k, v in target.items())
        return ok, reached, iters

    def verify_fvs(self, fvs_names: List[str], include_inputs: bool = False) -> Tuple[bool, int]:
        fvs_set = set(fvs_names)
        for name in fvs_set:
            if name not in self.name_to_idx:
                return False, -1
        nodes = set(self.names if include_inputs else self.internal_names) - fvs_set
        node_idxs = {self.name_to_idx[n] for n in nodes}
        adj: Dict[int, List[int]] = {i: [] for i in node_idxs}
        indeg: Dict[int, int] = {i: 0 for i in node_idxs}

        for v_idx in node_idxs:
            for u_idx in self.deps[v_idx]:
                if u_idx in node_idxs:
                    if u_idx == v_idx:
                        return False, 1
                    adj[u_idx].append(v_idx)
                    indeg[v_idx] += 1

        q = deque([u for u, d in indeg.items() if d == 0])
        visited = 0
        while q:
            u = q.popleft()
            visited += 1
            for w in adj[u]:
                indeg[w] -= 1
                if indeg[w] == 0:
                    q.append(w)
        remaining = len(node_idxs) - visited
        return remaining == 0, remaining


def verify_result_file(result_path: str | Path) -> Dict[str, object]:
    data = json.loads(Path(result_path).read_text(encoding="utf-8"))
    model = BNetModel(data["bnet_path"])
    report: Dict[str, object] = {
        "model_id": data.get("model_id"),
        "name": data.get("name"),
        "n_nodes": model.n,
        "n_internal": len(model.internal_names),
        "n_inputs": len(model.input_names),
        "checks": {},
        "all_pass": True,
    }

    fps = data.get("fixed_points", [])
    fp_ok = fp_bad = 0
    seen_fp = set()
    for bits in fps:
        key = tuple(bits)
        if key in seen_fp:
            fp_bad += 1
            continue
        seen_fp.add(key)
        ok, _ = model.verify_fixed_point(bits)
        if ok: fp_ok += 1
        else: fp_bad += 1
    report["checks"]["fixed_points"] = {"checked": len(fps), "pass": fp_ok, "fail": fp_bad}
    if fp_bad > 0: report["all_pass"] = False

    cycs = data.get("cyclic_attractors", [])
    cyc_ok = cyc_bad = 0
    for cyc in cycs:
        ok, _ = model.verify_cycle(cyc["states"])
        if ok: cyc_ok += 1
        else: cyc_bad += 1
    report["checks"]["cyclic_attractors"] = {"checked": len(cycs), "pass": cyc_ok, "fail": cyc_bad}
    if cyc_bad > 0: report["all_pass"] = False

    tss = data.get("trap_spaces", [])
    ts_ok = ts_bad = 0
    for ts in tss:
        ok, _ = model.verify_trap_space(ts["fixed"])
        if ok: ts_ok += 1
        else: ts_bad += 1
    report["checks"]["trap_spaces"] = {"checked": len(tss), "pass": ts_ok, "fail": ts_bad}
    if ts_bad > 0: report["all_pass"] = False

    ctrls = data.get("control_sets", [])
    ctrl_ok = ctrl_bad = 0
    for c in ctrls:
        ok, reached, iters = model.verify_global_control(
            c["control"], c["target"], c.get("env_inputs")
        )
        if ok: ctrl_ok += 1
        else: ctrl_bad += 1
    report["checks"]["control_sets"] = {"checked": len(ctrls), "pass": ctrl_ok, "fail": ctrl_bad}
    if ctrl_bad > 0: report["all_pass"] = False

    if "fvs" in data and data["fvs"] is not None:
        fvs_nodes = data["fvs"]["nodes"]
        ok, rem = model.verify_fvs(fvs_nodes, include_inputs=False)
        report["checks"]["fvs"] = {
            "size": len(fvs_nodes),
            "remaining_cycle_nodes": rem,
            "pass": ok,
        }
        if not ok: report["all_pass"] = False

    return report


if __name__ == "__main__":
    paths = sys.argv[1:]
    if not paths:
        print("Usage: verify_exact_grn_v15.py <result1.json> ...")
        sys.exit(1)
    total_fail = 0
    for p in paths:
        rep = verify_result_file(p)
        status = "PASS" if rep["all_pass"] else "FAIL"
        if not rep["all_pass"]:
            total_fail += 1
        print(f"[{status}] {rep['model_id']} ({rep['name']}): {json.dumps(rep['checks'])}")
    sys.exit(0 if total_fail == 0 else 2)
