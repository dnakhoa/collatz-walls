#!/usr/bin/env python3
"""Stage 211 (Route 1): Electrical Network, Critical theta*=1 Harmonic Defect, & Martin Boundary.

Tests three untouched discrete potential theory questions across all four siblings
(3x+1, 3x-1, 3x+5, 5x+1):
1. Critical theta* = 1 Harmonic Defect: E[T_{q,c}(x) - x] = (q/3 - 1)x + c/3 across
   complete 2-adic windows mod 2^m (m = 10, 12, 14), showing +1 vs -1 flips the harmonic
   defect sign (+1/3 vs -1/3) while 5x+1 diverges linearly.
2. Exact Backward-Tree Kirchhoff Resistance: analytical branching conductance
   mu_q(alpha) = q^(alpha - 1) / (2^alpha - 1) (dipping below 1 on alpha in (1, 2)
   ONLY for q = 3 since q/4 < 1) and exact series-parallel Kirchhoff resistance
   R_eff(root <-> depth d) on truncated backward Syracuse trees (depth d = 2..10).
3. Functional Graph Components & Harmonic Multiplicity (Martin boundary proxy) across
   odd intervals [1, N] for N in {1000, 4000, 16000}, with Wall W2/W4 audit.

Compatible with Python 3.9.6 standard library only.
"""

import collections
import math
import time
from typing import Dict, List, Set, Tuple


def syracuse(x: int, q: int, c: int) -> int:
    val = q * x + c
    k = (val & -val).bit_length() - 1
    return val >> k


# ---------------------------------------------------------------------------
# Experiment 1: Critical theta* = 1 Harmonic Defect E[T(x) - x]
# ---------------------------------------------------------------------------

def exact_window_defect_theory(offset: int, m: int, q: int, c: int) -> Tuple[float, float]:
    """Return (naive_markov_defect, exact_deterministic_window_defect) over offset + {1,3,...,2^m-1}.

    Exact deterministic expectation decomposes into:
      (q/3 - 1) * x_mean + c/3 + tail_residual + Cov_m(q, c) + single_pole_atom(r_0)
    where r_0 is the unique odd class in (0, 2^m) with q*r_0 + c == 0 (mod 2^m).
    """
    step_size = 1 << m
    odd_count = step_size // 2
    x_mean = offset + step_size / 2.0
    markov = (q / 3.0 - 1.0) * x_mean + (c / 3.0)

    det_sum = 0.0
    r0 = None
    for k in range(1, m):
        mod = 1 << (k + 1)
        target = 1 << k
        rk = -1
        for r in range(1, mod, 2):
            if ((q * (offset + r) + c) & (mod - 1)) == target:
                rk = r
                break
        # Arithmetic progression rk + t * 2^(k+1) has mean x_block = offset + rk + 2^(m-1) - 2^k
        x_block_mean = offset + rk + odd_count - (1 << k)
        weight = 2.0 ** (-k)
        det_sum += weight * ((q / float(1 << k) - 1.0) * x_block_mean + (c / float(1 << k)))

    for r in range(1, step_size, 2):
        if ((q * (offset + r) + c) & (step_size - 1)) == 0:
            r0 = offset + r
            break
    assert r0 is not None
    pole_atom = (syracuse(r0, q, c) - r0) / float(odd_count)
    return (markov, det_sum + pole_atom)


def run_exp1() -> int:
    print("=== Experiment 1: Critical theta*=1 Harmonic Defect E[T_{q,c}(x) - x] ===")
    errors = 0
    offset = 1 << 16  # 65,536
    siblings = [("3x+1", 3, 1), ("3x-1", 3, -1), ("3x+5", 3, 5), ("5x+1", 5, 1)]

    for m in (10, 12, 14):
        step_size = 1 << m
        odd_count = step_size // 2
        parts = []
        for label, q, c in siblings:
            total_diff = 0
            for r in range(1, step_size, 2):
                x = offset + r
                total_diff += syracuse(x, q, c) - x
            emp = total_diff / float(odd_count)
            markov, det_exact = exact_window_defect_theory(offset, m, q, c)
            if abs(emp - det_exact) > 1e-9:
                errors += 1
            parts.append("%s: emp=%.4f (det=%.4f, rw=%.4f)" % (label, emp, det_exact, markov))
        print("  Window 2^16 + [1..2^%d] (N=%d odd): %s" % (m, odd_count, " | ".join(parts)))

    return errors


# ---------------------------------------------------------------------------
# Experiment 2: Exact Backward Branching Ratio & Kirchhoff Tree Resistance
# ---------------------------------------------------------------------------

def mu_analytical(q: int, alpha: float) -> float:
    """Mean backward branching conductance mu_q(alpha) = q^(alpha - 1) / (2^alpha - 1)."""
    return (q ** (alpha - 1.0)) / ((2.0 ** alpha) - 1.0)


def odd_parents(v: int, q: int, c: int, max_k: int = 12, max_x: int = 10 ** 9) -> List[int]:
    """Return odd positive integer parents x <= max_x with T_{q,c}(x) = v (k <= max_k)."""
    if v <= 0 or (v % 2 == 0):
        return []
    out = []  # type: List[int]
    for k in range(1, max_k + 1):
        num = (v << k) - c
        if num > 0 and (num % q == 0):
            x = num // q
            if (x & 1) == 1 and x <= max_x:
                out.append(x)
    return out


def tree_kirchhoff_resistance(
    roots: List[int],
    q: int,
    c: int,
    max_depth: int,
    alpha: float,
    max_k: int = 12,
    max_x: int = 10 ** 9,
) -> Tuple[float, int, int]:
    """Build exact truncated backward tree from cycle `roots` down to `max_depth` and solve Kirchhoff.

    Edges connect parent `x` -> child `v` with conductance max(x, v)^(-alpha).
    Depth-`max_depth` nodes are shorted to ground (V = 0); dead-end nodes (q | v) carry 0 current.
    Returns (R_eff, num_tree_nodes, num_frontier_leaves).
    """
    root_set = set(roots)
    visited = set(roots)
    # Build layers BFS outward up to max_depth
    children_map = {}  # type: Dict[int, List[int]]
    layers = [list(roots)]
    total_nodes = len(roots)
    node_cap = 25000

    for d in range(max_depth):
        next_layer = []  # type: List[int]
        for v in layers[d]:
            kids = []
            for px in odd_parents(v, q, c, max_k=max_k, max_x=max_x):
                if px not in root_set and px not in visited:
                    visited.add(px)
                    kids.append(px)
                    next_layer.append(px)
                    total_nodes += 1
                    if total_nodes >= node_cap:
                        break
            children_map[v] = kids
            if total_nodes >= node_cap:
                break
        layers.append(next_layer)
        if total_nodes >= node_cap:
            break

    actual_depth = len(layers) - 1
    if actual_depth == 0 or not layers[actual_depth]:
        return (float("inf"), total_nodes, 0)

    # Bottom-up series-parallel effective conductance G[u] to frontier layer[actual_depth]
    g_map = {}  # type: Dict[int, float]
    for u in layers[actual_depth]:
        g_map[u] = float("inf")  # shorted to ground V=0

    for d in range(actual_depth - 1, -1, -1):
        for u in layers[d]:
            g_total = 0.0
            for px in children_map.get(u, []):
                g_sub = g_map.get(px, 0.0)
                if g_sub == 0.0:
                    continue
                ce = float(max(u, px)) ** (-alpha)
                if math.isinf(g_sub):
                    g_total += ce
                else:
                    g_total += (ce * g_sub) / (ce + g_sub)
            g_map[u] = g_total

    g_root = sum(g_map.get(r, 0.0) for r in roots)
    r_eff = (1.0 / g_root) if g_root > 0.0 else float("inf")
    return (r_eff, total_nodes, len(layers[actual_depth]))


def run_exp2() -> int:
    print("\n=== Experiment 2: Analytical mu_q(alpha) & Backward-Tree Kirchhoff Resistance ===")
    errors = 0

    # Check exact analytical law mu_q(alpha) = q^(alpha - 1) / (2^alpha - 1)
    if abs(mu_analytical(3, 1.0) - 1.0) > 1e-15 or abs(mu_analytical(3, 2.0) - 1.0) > 1e-15:
        errors += 1
    if abs(mu_analytical(5, 1.0) - 1.0) > 1e-15:
        errors += 1
    print(
        "  Analytical mu_q(alpha): q=3 at alpha=(0.5, 1.0, 1.5, 2.0) = (%.4f, %.4f, %.4f, %.4f)"
        % tuple(mu_analytical(3, a) for a in (0.5, 1.0, 1.5, 2.0))
    )
    print(
        "  Analytical mu_q(alpha): q=5 at alpha=(0.5, 1.0, 1.5, 2.0) = (%.4f, %.4f, %.4f, %.4f)"
        % tuple(mu_analytical(5, a) for a in (0.5, 1.0, 1.5, 2.0))
    )

    configs = [
        ("3x+1 (cyc={1})", [1], 3, 1, 7),
        ("3x-1 (cyc={17..})", [17, 25, 37, 55, 41, 61, 91], 3, -1, 7),
        ("3x+5 (cyc={19..})", [19, 31, 49], 3, 5, 7),
        ("5x+1 (cyc={1})", [1], 5, 1, 5),
    ]

    for label, roots, q, c, max_d in configs:
        for alpha in (0.5, 1.0, 1.5, 2.0):
            r_seq = []
            for d in range(2, max_d + 1):
                reff, n_nodes, n_leaf = tree_kirchhoff_resistance(roots, q, c, d, alpha, max_k=10)
                r_seq.append((d, reff, n_nodes))
            if r_seq[0][1] <= 0 or math.isnan(r_seq[-1][1]):
                errors += 1
            ratio_str = "%.4f" % (r_seq[-1][1] / r_seq[0][1])
            vals_str = ", ".join("d%d:%.3e" % (d, r) for d, r, _ in (r_seq[0], r_seq[len(r_seq) // 2], r_seq[-1]))
            print(
                "  %-18s alpha=%.1f | R_eff(2..%d): [%s] | R(%d)/R(2)=%sx (nodes=%d)"
                % (label, alpha, max_d, vals_str, max_d, ratio_str, r_seq[-1][2])
            )

    return errors


# ---------------------------------------------------------------------------
# Experiment 3: Truncated Functional Graph Components & Harmonic Multiplicity
# ---------------------------------------------------------------------------

def analyze_functional_graph(N: int, q: int, c: int) -> Tuple[int, int, int, float, int]:
    """Partition odd integers [1, N] by fate (interior cycles vs BOUNDARY > N).

    Returns (num_interior_cycles, interior_nodes, boundary_nodes, boundary_frac, martin_dim).
    Here martin_dim = num_interior_cycles + (1 if boundary_nodes > 0 else 0), equal to the
    dimension of bounded harmonic functions on the truncated functional graph.
    """
    odds = list(range(1, N + 1, 2))
    fate = {}  # type: Dict[int, str]
    cycles = []  # type: List[Tuple[int, ...]]

    for x0 in odds:
        if x0 in fate:
            continue
        path = []  # type: List[int]
        pos = {}  # type: Dict[int, int]
        x = x0
        while True:
            if x > N:
                for u in path:
                    fate[u] = "BOUNDARY"
                break
            if x in fate:
                tag = fate[x]
                for u in path:
                    fate[u] = tag
                break
            if x in pos:
                c0 = pos[x]
                cyc = tuple(sorted(path[c0:]))
                cyc_tag = "CYC_%d" % cyc[0]
                cycles.append(cyc)
                for u in path:
                    fate[u] = cyc_tag
                break
            pos[x] = len(path)
            path.append(x)
            x = syracuse(x, q, c)

    b_cnt = sum(1 for u in odds if fate[u] == "BOUNDARY")
    i_cnt = len(odds) - b_cnt
    n_cyc = len(cycles)
    m_dim = n_cyc + (1 if b_cnt > 0 else 0)
    return (n_cyc, i_cnt, b_cnt, b_cnt / float(len(odds)), m_dim)


def run_exp3() -> int:
    print("\n=== Experiment 3: Functional Graph Components & Martin Multiplicity ===")
    errors = 0
    siblings = [("3x+1", 3, 1), ("3x-1", 3, -1), ("3x+5", 3, 5), ("5x+1", 5, 1)]

    for N in (1000, 4000, 16000):
        print("  Truncated odd domain [1, %d] (%d vertices):" % (N, N // 2))
        for label, q, c in siblings:
            n_cyc, i_cnt, b_cnt, b_frac, m_dim = analyze_functional_graph(N, q, c)
            if i_cnt + b_cnt != N // 2:
                errors += 1
            print(
                "    %-4s | interior_cycles=%d | martin_dim=%d | interior=%4d | boundary=%4d (%.4f)"
                % (label, n_cyc, m_dim, i_cnt, b_cnt, b_frac)
            )
    return errors


def main() -> int:
    t0 = time.perf_counter()
    e1 = run_exp1()
    e2 = run_exp2()
    e3 = run_exp3()
    elapsed = time.perf_counter() - t0
    total_errors = e1 + e2 + e3
    print("\nSummary: elapsed=%.3fs | total_errors=%d" % (elapsed, total_errors))
    return 0 if total_errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
