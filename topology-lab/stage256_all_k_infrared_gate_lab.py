#!/usr/bin/env python3
"""
Stage 256: Closed-Form Structure of the 2K + 1 Infrared Gate. Two lemmas
proved for all K; the closed form of S_K and the 4-node core are a conjecture
verified for K = 8..22.

CORE_AXES: integers x >= 1 (x > 0 encoded by binary words B_x(q) on the
  positive-carry Collatz map 3x + 1) restricted to residues mod 2^K without
  any (001) carry-defect event below bit K and with trailing-1 run L_0(x) < K.
  All-prime integrality c = 1 is encoded in the pure +1 source yielding the
  exact 00-free allowed set A_K and the 2K - 2 edge v <= 2 DAG of depth 6
  (both proved for all K), and the 5-family 2K + 1 surviving set S_K with
  minimum mean valuation v_min = 2 > log2(3) (verified K = 8..22, not proved
  for general K).
KILL_GATE_1_STAGE: (a) Lemma 256-1: exact equality of A_K with 00-free odd
  residues in [1, 2^K - 3] and |A_K| = F_{K+2} - 2 for K = 4..15;
  (b) Lemma 256-2: 0 edges with v = 2 outside (1, 1), exact equality of the
  closed-form 2K - 2 v = 1 edge set with brute-force transitions, 0 cycles,
  and pruning depth == 6 for K = 7..15;
  (c) Conjecture 256-1: disjointness and |S_K| == 2K + 1 for K = 8..40, exact
  equality S_K == alive(K), exact 4-node core C_K with
  min(v, K) == 2*(K//2) - 3 >= 5 after removing sink r = 1, and Karp
  v_min == 2.000000 > log2(3) for K = 8..22;
  (d) sibling gate, every cycle reached from odd starts below 3000:
  RESULT = NOT SEPARATED on the mandated siblings. On 3x+5 the only
  zero-defect cycles are the fixed points [1], [5]; the 19, 23, 187, 347
  cycles all carry negative carry defects, exactly as the statement predicts
  for 3x+1. On 3x-1 every element has d_0 = -1 by convention, so the count is
  never zero and the test is vacuous. Zero-defect non-trivial cycles exist
  only on 3x+7 [5, 11], 3x+25 [17, 19, 41, 37], 3x+47 [5, 31, 35, 19, 13, 43, 11].

Usage: python3 topology-lab/stage256_all_k_infrared_gate_lab.py
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Dict, List, Set, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))

from stage254_holomorphic_q_fluxion_lab import gamma_coeffs
from stage255_mobius_uv_ir_bridge_lab import has_001_below_K

CHECKS = 0
ERRORS = 0


def check(cond: bool, what: str) -> None:
    global CHECKS, ERRORS
    CHECKS += 1
    if not cond:
        ERRORS += 1
        print(f"  FAIL: {what}", flush=True)


def fib(n: int) -> int:
    """Standard Fibonacci sequence with F_1 = F_2 = 1."""
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def build_modular_graph(K: int) -> Tuple[List[int], Dict[int, List[Tuple[int, int]]], Dict[int, List[int]]]:
    allowed = [r for r in range(1, (1 << K) - 1, 2) if not has_001_below_K(r, K)]
    allowed_set = set(allowed)
    mask = (1 << K) - 1
    adj: Dict[int, List[Tuple[int, int]]] = {}
    adj_le2: Dict[int, List[int]] = {}
    for r in allowed:
        y0 = 3 * r + 1
        if (y0 & mask) == 0:
            adj[r] = [(w, K) for w in allowed]
            adj_le2[r] = []
        else:
            v = (y0 & -y0).bit_length() - 1
            nxt_full: Set[Tuple[int, int]] = set()
            nxt_le2: Set[int] = set()
            for t in range(1 << v):
                xn = ((3 * (r + (t << K)) + 1) >> v) & mask
                if xn in allowed_set:
                    nxt_full.add((xn, v))
                    if v <= 2 and not (r == 1 and xn == 1):
                        nxt_le2.add(xn)
            adj[r] = sorted(nxt_full)
            adj_le2[r] = sorted(nxt_le2)
    return allowed, adj, adj_le2


def closed_form_edges_v1(K: int) -> Set[Tuple[int, int]]:
    """Exact 2K - 2 directed edges of the v <= 2 subgraph on A_K (excl. 1->1), K >= 7."""
    edges: Set[Tuple[int, int]] = set()
    # Class I: M_s = 2^s - 1 -> 2^s + 2^{s-1} - 1 (t = 0), 2 <= s <= K - 1 (K - 2 edges)
    for s in range(2, K):
        u = (1 << s) - 1
        w = (1 << s) + (1 << (s - 1)) - 1
        edges.add((u, w))
    # Class Ib: t = 1 lifts of M_{K-1}, M_{K-2}, M_{K-3} (3 edges)
    edges.add(((1 << (K - 1)) - 1, (1 << (K - 2)) - 1))
    edges.add(((1 << (K - 2)) - 1, (1 << (K - 1)) + (1 << (K - 2)) + (1 << (K - 3)) - 1))
    edges.add(((1 << (K - 3)) - 1, (1 << (K - 1)) + (1 << (K - 3)) + (1 << (K - 4)) - 1))
    # Class II: wrap nodes W_s -> M_{s-1}, 2 <= s <= K - 2 (K - 3 edges)
    for s in range(2, K - 1):
        if (s - K) % 2 == 0:
            ws = ((1 << (K + 1)) + (1 << s)) // 3 - 1
        else:
            ws = ((1 << K) + (1 << s)) // 3 - 1
        edges.add((ws, (1 << (s - 1)) - 1))
    return edges


def closed_form_SK(K: int) -> Tuple[Set[int], List[List[int]], Set[int]]:
    """Exact 5-family closed form of S_K (|S_K| = 2K + 1) and 4-node core C_K for K >= 8."""
    A_even = 2 * ((K + 1) // 2)
    A_odd = 2 * (K // 2) + 1
    F1 = [((1 << v) - 1) // 3 for v in range(2, A_even + 1, 2)]
    F2 = [(5 * (1 << v) - 1) // 3 for v in range(1, A_odd - 1, 2)]
    F3 = [((1 << A_odd) + (1 << v) - 1) // 3 for v in range(1, A_odd - 3, 2)]
    F4 = [((1 << A_even) + 3 * (1 << v) - 1) // 3 for v in range(1, A_even - 2, 2)]
    F5 = [
        (11 * (1 << (A_even - 5)) - 1) // 3,
        (23 * (1 << (A_odd - 6)) - 1) // 3,
        (23 * (1 << (A_odd - 4)) - 1) // 3,
    ]
    parts = [F1, F2, F3, F4, F5]
    flat = [u for p in parts for u in p]
    core = {
        ((1 << (A_even - 2)) - 1) // 3,
        ((1 << A_even) - 1) // 3,
        (5 * (1 << (A_odd - 4)) - 1) // 3,
        (5 * (1 << (A_odd - 2)) - 1) // 3,
    }
    check(len(flat) == len(set(flat)), f"K={K}: duplicate element across F1..F5")
    return set(flat), parts, core


def part_a() -> None:
    print("Part A. Lemma 256-1 — 00-Free Characterization of A_K & Fibonacci Cardinality.")
    for K in range(4, 16):
        mask_limit = (1 << K) - 1
        a_k = [r for r in range(1, mask_limit, 2) if not has_001_below_K(r, K)]
        zf = [r for r in range(1, mask_limit, 2) if "00" not in bin(r)[2:]]
        expected_n = fib(K + 2) - 2
        check(a_k == zf, f"K={K}: A_K != 00-free odd residues")
        check(len(a_k) == expected_n, f"K={K}: |A_K|={len(a_k)} != F_{K+2}-2={expected_n}")
    print(f"  Verified A_K == {{00-free odd r < 2^K - 1}} and |A_K| = F_{{K+2}} - 2 for K = 4..15 (|A_15| = {fib(17)-2}).")


def part_b() -> None:
    print("\nPart B. Lemma 256-2 — Exact 2K - 2 Edge Classification & Depth-6 v <= 2 DAG.")
    for K in range(7, 16):
        allowed, adj, adj_le2 = build_modular_graph(K)
        # Verify zero v = 2 edges outside (1, 1)
        v2_other = [
            (r, w)
            for r in allowed
            for w, v in adj[r]
            if v == 2 and not (r == 1 and w == 1)
        ]
        check(len(v2_other) == 0, f"K={K}: found unexpected v=2 edges: {v2_other}")

        brute_edges = {(r, w) for r in allowed for w in adj_le2[r]}
        cf_edges = closed_form_edges_v1(K)
        check(len(cf_edges) == 2 * K - 2, f"K={K}: |cf_edges|={len(cf_edges)} != {2*K-2}")
        check(brute_edges == cf_edges, f"K={K}: brute_edges != cf_edges (sym diff={len(brute_edges ^ cf_edges)})")

        # Pruning depth check (must be acyclic and terminate in exactly 6 rounds)
        alive_dag = set(allowed)
        depth = 0
        while alive_dag:
            dead = [u for u in alive_dag if not any(w in alive_dag for w in adj_le2[u])]
            if not dead:
                break
            alive_dag.difference_update(dead)
            depth += 1
        check(len(alive_dag) == 0 and depth == 6, f"K={K}: DAG failed (rem={len(alive_dag)}, depth={depth})")

        # Unique 5-edge / 6-vertex longest path check
        longest_chain = [
            (1 << (K - 1)) - 1,
            (1 << (K - 1)) + (1 << (K - 2)) - 1,
            (1 << (K - 3)) - 1,
            (1 << (K - 1)) + (1 << (K - 3)) + (1 << (K - 4)) - 1,
            (1 << (K - 5)) - 1,
            (1 << (K - 5)) + (1 << (K - 6)) - 1,
        ]
        for i in range(len(longest_chain) - 1):
            check((longest_chain[i], longest_chain[i + 1]) in cf_edges, f"K={K}: missing chain edge {i}")
    print("  Verified 0 non-trivial v=2 edges, exact 2K - 2 v=1 edge set, and acyclic depth-6 DAG for K = 7..15.")


def part_c() -> None:
    print("\nPart C. Conjecture 256-1 — 5-Family Set S_K (|S_K|=2K+1), 4-Node Core C_K & v_min = 2.")
    log2_3 = math.log2(3.0)
    # Disjointness and cardinality for K = 8..40
    for K in range(8, 41):
        sk, parts, core = closed_form_SK(K)
        check(len(sk) == 2 * K + 1, f"K={K}: |S_K|={len(sk)} != {2*K+1}")
        check(len(core) == 4 and core.issubset(sk), f"K={K}: invalid 4-node core")
        for u in sk:
            check(1 <= u < (1 << K) - 1 and (u & 1) == 1, f"K={K}: u={u} out of odd range")
            check("00" not in bin(u)[2:], f"K={K}: u={u} contains 00")
    print("  Verified disjoint 5-family union |S_K| = 2K + 1 and 00-free membership for all K = 8..40.")

    # Brute-force pruning equality, 4-node core outside sink {1}, and Karp minimum mean weight for K = 8..22
    for K in range(8, 23):
        allowed, adj, _ = build_modular_graph(K)
        sk, parts, core = closed_form_SK(K)

        # Full surviving set
        alive = set(allowed)
        while True:
            dead = [u for u in alive if not any(w in alive for w, _ in adj[u])]
            if not dead:
                break
            alive.difference_update(dead)
        check(alive == sk, f"K={K}: alive != S_K (|alive|={len(alive)}, diff={alive ^ sk})")

        # Core after removing sink r = 1
        alive_no1 = set(allowed) - {1}
        while True:
            dead = [u for u in alive_no1 if not any(w in alive_no1 and w != 1 for w, _ in adj[u])]
            if not dead:
                break
            alive_no1.difference_update(dead)
        check(alive_no1 == core, f"K={K}: alive_no1={sorted(alive_no1)} != core={sorted(core)}")
        min_v_core = min(
            v
            for u in core
            for w, v in adj[u]
            if w in core
        )
        expected_min_v = 2 * (K // 2) - 3
        check(min_v_core == expected_min_v and min_v_core >= 5, f"K={K}: min_v_core={min_v_core} != {expected_min_v}")

        # Exact Karp minimum mean cycle weight on S_K
        nodes = sorted(alive)
        n = len(nodes)
        INF = 1e12
        dp: List[Dict[int, float]] = [{u: 0.0 for u in nodes}]
        for _ in range(n):
            cur = {u: INF for u in nodes}
            for u in nodes:
                du = dp[-1][u]
                if du < INF:
                    for w, v in adj[u]:
                        if w in alive and du + v < cur[w]:
                            cur[w] = du + v
            dp.append(cur)
        min_mean_v = min(
            max((dp[n][u] - dp[k][u]) / (n - k) for k in range(n) if dp[k][u] < INF)
            for u in nodes
            if dp[n][u] < INF
        )
        check(abs(min_mean_v - 2.0) < 1e-12 and min_mean_v > log2_3, f"K={K}: min_mean_v={min_mean_v}")
        print(
            f"    K={K:2d}: |A_K|={len(allowed):5d}, |S_K|={len(alive):2d} "
            f"(sizes={[len(p) for p in parts]}), |C_K|=4, min_v(C_K)={min_v_core}, v_min={min_mean_v:.6f}"
        )


def odd_cycles(c: int, start_limit: int = 3000) -> List[List[int]]:
    """Every cycle of x -> (3x + c) / 2^v reached from an odd start below start_limit."""
    seen: Set[int] = set()
    out: List[List[int]] = []
    for x0 in range(1, start_limit, 2):
        x = x0
        path: Dict[int, int] = {}
        while x not in path and x not in seen and x < 10**12:
            path[x] = len(path)
            y = 3 * x + c
            if y <= 0:
                break
            x = y >> ((y & -y).bit_length() - 1)
        if x in path:
            first = path[x]
            out.append([p for p, i in sorted(path.items(), key=lambda kv: kv[1]) if i >= first])
        seen.update(path)
    return out


def part_d() -> None:
    print("\nPart D. Sibling gate — negative carry-defect count on every cycle (odd starts < 3000).")
    zero_defect_nontrivial: Dict[int, List[List[int]]] = {}
    nontrivial_minima: Dict[int, List[int]] = {}
    for c in (1, 5, -1, 7, 25, 47):
        zero_defect_nontrivial[c] = []
        nontrivial_minima[c] = []
        for cyc in odd_cycles(c):
            neg = sum(sum(1 for d in gamma_coeffs(x, c) if d == -1) for x in cyc)
            v_sum = 0
            for x in cyc:
                y = 3 * x + c
                v_sum += (y & -y).bit_length() - 1
            if len(cyc) > 1:
                nontrivial_minima[c].append(min(cyc))
                if neg == 0:
                    zero_defect_nontrivial[c].append(cyc)
            if c == -1:
                # Stage 254 convention: d_0 = -1 on every element, so neg >= len(cyc) always.
                check(neg >= len(cyc), f"3x-1 cycle {cyc}: neg={neg} < len")
            label = str(cyc) if len(cyc) <= 8 else f"[min {min(cyc)}, length {len(cyc)}]"
            extra = f" (beyond d_0: {neg - len(cyc)})" if c == -1 else ""
            print(f"    3x{c:+3d} cycle {label}: neg_defects={neg}{extra}, mean_v={v_sum / len(cyc):.4f}")

    # 3x+1: the only cycle found is the fixed point 1.
    check(nontrivial_minima[1] == [], f"3x+1 non-trivial cycle found: {nontrivial_minima[1]}")
    # Mandated sibling 3x+5: four non-trivial cycles, every one carries defects -> NOT separated.
    check(sorted(nontrivial_minima[5]) == [19, 23, 187, 347], f"3x+5 cycles: {nontrivial_minima[5]}")
    check(zero_defect_nontrivial[5] == [], f"3x+5 zero-defect cycle: {zero_defect_nontrivial[5]}")
    # Mandated sibling 3x-1: two non-trivial cycles; the count can never be zero (vacuous test).
    check(sorted(nontrivial_minima[-1]) == [5, 17], f"3x-1 cycles: {nontrivial_minima[-1]}")
    check(zero_defect_nontrivial[-1] == [], f"3x-1 zero-defect cycle: {zero_defect_nontrivial[-1]}")
    # Other siblings: a zero-defect non-trivial cycle exists.
    check(zero_defect_nontrivial[7] == [[5, 11]], f"3x+7: {zero_defect_nontrivial[7]}")
    check(zero_defect_nontrivial[25] == [[17, 19, 41, 37]], f"3x+25: {zero_defect_nontrivial[25]}")
    check(zero_defect_nontrivial[47] == [[5, 31, 35, 19, 13, 43, 11]], f"3x+47: {zero_defect_nontrivial[47]}")
    print("  GATE RESULT: NOT SEPARATED on the mandated siblings 3x+5 and 3x-1.")
    print("    3x+5: zero-defect cycles are exactly the fixed points [1], [5]; cycles 19, 23, 187, 347 all carry defects.")
    print("    3x-1: d_0 = -1 on every element, so the count is never zero (vacuous).")
    print("    Zero-defect non-trivial cycles exist only on 3x+7, 3x+25, 3x+47.")


def main() -> None:
    part_a()
    part_b()
    part_c()
    part_d()
    print(f"\nchecks = {CHECKS}   total_errors = {ERRORS}")
    if ERRORS:
        sys.exit(1)


if __name__ == "__main__":
    main()
