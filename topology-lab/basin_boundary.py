#!/usr/bin/env python3
"""
Basin-Boundary Geometry & Directional +1 Reach-Even Lab
=========================================================
Investigates what topological wall separates the three positive basins of
T_{-1} ({1}, {5,7,10}, {17..136}) in bit-space {0,1}^d, how the directional +1
"reach-even" law L_{+1}(n) = v_2(n+1) vs L_{-1}(n) = v_2(n-1) drives macro-block
flow, and how basin walls emerge and collapse across odd c in {-5,-3,-1,+1,+3,+5}.

Experiments:
  1: 2-adic cylinder purity & conditional entropy H(basin | n mod 2^k) for T_{-1}
  2: Bit-flip hypercube boundary crossing in {0,1}^15 (T_{-1} vs T_{+1})
  3: Directional +1 reach-even law L_c(n) and macro-block 1-circuits
  4: Basin wall formation & collapse across odd c in {-5, -3, -1, +1, +3, +5}

Requirements: Python 3.9+, standard library only.
"""

import math
import statistics
import sys
import time
from typing import Dict, FrozenSet, List, Optional, Set, Tuple


# =============================================================================
# Shared Primitives
# =============================================================================

def accelerated_step(n: int, c: int = 1) -> int:
    """Single accelerated Collatz step T_c(n): n/2 if even, (3n+c)/2 if odd."""
    if n % 2 == 0:
        return n // 2
    return (3 * n + c) // 2


def v2(n: int) -> int:
    """Exact 2-adic valuation of positive integer n > 0."""
    assert n > 0, f"v2 requires positive integer, got {n}"
    return (n & -n).bit_length() - 1


def trace_cycle(
    n: int,
    c: int,
    basin_cache: Dict[int, Optional[int]],
    cycle_info: Dict[int, Tuple[FrozenSet[int], int, int]],
    max_steps: int = 5000,
) -> Optional[int]:
    """
    Follow T_c from n until hitting a cycle (positive, zero, or negative) or max_steps.

    Returns canonical cycle ID = min(cycle_elements), or None if unresolved within max_steps.
    Updates basin_cache for all visited nodes and cycle_info[cycle_id] = (elements, a, b).
    """
    if n in basin_cache:
        return basin_cache[n]

    path: List[int] = []
    seen_at: Dict[int, int] = {}
    cur = n

    for _ in range(max_steps):
        if cur in basin_cache:
            cid = basin_cache[cur]
            for node in path:
                basin_cache[node] = cid
            return cid

        if cur in seen_at:
            start_idx = seen_at[cur]
            cyc_list = path[start_idx:]
            cyc_set = frozenset(cyc_list)
            cid = min(cyc_set)
            if cid not in cycle_info:
                a = sum(1 for x in cyc_list if x % 2 != 0)
                b = len(cyc_list)
                cycle_info[cid] = (cyc_set, a, b)
            for node in path:
                basin_cache[node] = cid
            return cid

        seen_at[cur] = len(path)
        path.append(cur)
        cur = accelerated_step(cur, c)

    return None


def stopping_time_to_1(n: int, cache: Dict[int, int], max_steps: int = 5000) -> int:
    """Return accelerated steps for n > 0 to reach {1, 2} (specifically 1) under T_{+1}."""
    if n in cache:
        return cache[n]
    path: List[int] = []
    cur = n
    steps = 0
    while cur != 1 and cur not in cache:
        if steps >= max_steps:
            raise RuntimeError(f"Exceeded max_steps={max_steps} for n={n}")
        path.append(cur)
        cur = accelerated_step(cur, 1)
        steps += 1
    base = 0 if cur == 1 else cache[cur]
    for idx, node in enumerate(reversed(path), start=1):
        cache[node] = base + idx
    return cache[n]


def shannon_entropy(counts: List[int]) -> float:
    """Compute Shannon entropy in bits for a list of non-negative counts."""
    total = sum(counts)
    if total == 0:
        return 0.0
    ent = 0.0
    for cnt in counts:
        if cnt > 0:
            p = cnt / total
            ent -= p * math.log2(p)
    return ent


# =============================================================================
# Experiment 1: 2-Adic Cylinder Purity & Conditional Entropy for T_{-1}
# =============================================================================

def exp_1_2adic_cylinder_walls() -> None:
    """
    Test whether the boundaries between T_{-1}'s three positive basins
    ({1}, {5,7,10}, {17..136}) form clean 2-adic cuts or dense fractal walls.
    """
    print("=" * 78)
    print("Experiment 1: 2-Adic Cylinder Purity & Entropy for T_{-1} (odd n in [3, 2^16))")
    print("=" * 78)

    upper = 1 << 16
    basin_cache: Dict[int, Optional[int]] = {}
    cycle_info: Dict[int, Tuple[FrozenSet[int], int, int]] = {}

    odds = list(range(3, upper, 2))
    basins: List[int] = []
    for n in odds:
        cid = trace_cycle(n, -1, basin_cache, cycle_info)
        assert cid in (1, 5, 17), f"Unexpected T_-1 basin {cid} at n={n}"
        basins.append(cid)

    total = len(odds)
    g1 = basins.count(1)
    g5 = basins.count(5)
    g17 = basins.count(17)
    h_uncond = shannon_entropy([g1, g5, g17])

    print(f"Total odd inputs: {total} | Basins: B1={g1} ({100*g1/total:.2f}%), "
          f"B5={g5} ({100*g5/total:.2f}%), B17={g17} ({100*g17/total:.2f}%)")
    print(f"Unconditional basin entropy H(basin) = {h_uncond:.4f} bits\n")

    print(f"  {'k':>2} {'OddCyls':>8} {'Pure%':>8} {'2-Basin%':>9} {'3-Basin%':>9} "
          f"{'H(B|mod 2^k)':>13} {'InfoGain':>10}")
    print("  " + "-" * 68)

    for k in range(1, 13):
        mask = (1 << k) - 1
        num_cyls = 1 << (k - 1)
        # Map odd residue r (1, 3, ..., 2^k - 1) to [c1, c5, c17]
        cyl_counts: Dict[int, List[int]] = {r: [0, 0, 0] for r in range(1, 1 << k, 2)}
        for n, b in zip(odds, basins):
            idx = 0 if b == 1 else (1 if b == 5 else 2)
            cyl_counts[n & mask][idx] += 1

        pure = 0
        two = 0
        three = 0
        cond_ent = 0.0

        for counts in cyl_counts.values():
            nonzero = sum(1 for c in counts if c > 0)
            if nonzero == 1:
                pure += 1
            elif nonzero == 2:
                two += 1
            elif nonzero == 3:
                three += 1
            c_tot = sum(counts)
            if c_tot > 0:
                cond_ent += (c_tot / total) * shannon_entropy(counts)

        info_gain = h_uncond - cond_ent
        print(f"  {k:2d} {num_cyls:8d} {100*pure/num_cyls:7.2f}% {100*two/num_cyls:8.2f}% "
              f"{100*three/num_cyls:8.2f}% {cond_ent:13.4f} {info_gain:10.4f}")

    print()


# =============================================================================
# Experiment 2: Bit-Flip Boundary Crossing in {0,1}^15
# =============================================================================

def exp_2_bitflip_hypercube_wall() -> None:
    """
    Measure boundary crossing along single-bit hypercube edges n <-> n ^ 2^j
    for odd n in [3, 2^15) under T_{-1} and stopping-time sensitivity under T_{+1}.
    """
    print("=" * 78)
    print("Experiment 2: Bit-Flip Hypercube Wall in {0,1}^15 (odd n in [3, 2^15))")
    print("=" * 78)

    upper = 1 << 15
    odds = list(range(3, upper, 2))

    # T_{-1} basins (include n=1 so flips from 2^j + 1 to 1 stay defined)
    basin_cache: Dict[int, Optional[int]] = {1: 1}
    cycle_info: Dict[int, Tuple[FrozenSet[int], int, int]] = {}
    basin_of: Dict[int, int] = {1: 1}
    for n in odds:
        cid = trace_cycle(n, -1, basin_cache, cycle_info)
        assert cid in (1, 5, 17)
        basin_of[n] = cid

    # Empirical random-pair baseline for T_{-1}
    vals = [basin_of[n] for n in odds]
    tot = len(vals)
    p1 = vals.count(1) / tot
    p5 = vals.count(5) / tot
    p17 = vals.count(17) / tot
    random_cross = 1.0 - (p1 * p1 + p5 * p5 + p17 * p17)

    # T_{+1} accelerated stopping times to 1
    st_cache: Dict[int, int] = {1: 0}
    st_of: Dict[int, int] = {1: 0}
    for n in odds:
        st_of[n] = stopping_time_to_1(n, st_cache)

    print(f"T_-1 random-draw crossing baseline: {100 * random_cross:.2f}%\n")
    print(f"  {'Bit j':>5} {'P(cross) T_-1':>14} {'Mean |dSigma| T_+1':>19} {'ExactCoal% T_+1':>16}")
    print("  " + "-" * 60)

    for j in range(1, 15):
        bit = 1 << j
        crosses = 0
        deltas: List[int] = []
        exact_coal = 0

        for n in odds:
            m = n ^ bit
            if basin_of[n] != basin_of[m]:
                crosses += 1
            d_sig = abs(st_of[n] - st_of[m])
            deltas.append(d_sig)
            if d_sig == 0:
                exact_coal += 1

        p_cross = 100.0 * crosses / tot
        mean_delta = statistics.mean(deltas)
        coal_pct = 100.0 * exact_coal / tot
        print(f"  {j:5d} {p_cross:13.2f}% {mean_delta:19.3f} {coal_pct:15.2f}%")

    print()


# =============================================================================
# Experiment 3: Directional +1 Reach-Even Law & Macro-Block Flow
# =============================================================================

def odd_run_length(n: int, c: int) -> int:
    """Count consecutive odd steps under T_c starting at odd n > 0."""
    steps = 0
    cur = n
    while cur % 2 != 0:
        cur = accelerated_step(cur, c)
        steps += 1
    return steps


def macro_block_step(n: int, c: int) -> Tuple[int, int, int]:
    """
    Execute one macro-block from odd n > 0 with n + c > 0:
      - k odd steps until hitting even E = T_c^k(n)
      - r = v_2(E) halvings back to odd n' = E // 2^r
    Returns (k, r, n_prime).
    """
    cur = n
    k = 0
    while cur % 2 != 0:
        cur = accelerated_step(cur, c)
        k += 1
    r = v2(cur)
    n_prime = cur >> r
    return k, r, n_prime


def exp_3_reach_even_directionality() -> None:
    """
    Verify L_{+1}(n) = v_2(n+1) vs L_{-1}(n) = v_2(n-1) and inspect macro-block
    contraction and 1-circuits on odd n in [3, 2^14).
    """
    print("=" * 78)
    print("Experiment 3: Directional +1 Reach-Even Law & Macro-Block Flow")
    print("=" * 78)

    upper = 1 << 14
    odds = list(range(3, upper, 2))

    for c_val in (1, -1):
        ks: List[int] = []
        rs: List[int] = []
        log_ratios: List[float] = []
        contracts = 0

        for n in odds:
            expected_k = v2(n + c_val)
            actual_k = odd_run_length(n, c_val)
            assert actual_k == expected_k, (
                f"Reach-even law failed for c={c_val}, n={n}: "
                f"actual={actual_k} != v2(n+c)={expected_k}"
            )
            k, r, n_prime = macro_block_step(n, c_val)
            assert k == expected_k
            ks.append(k)
            rs.append(r)
            log_ratios.append(math.log2(n_prime / n))
            if n_prime < n:
                contracts += 1

        label = "+1" if c_val == 1 else "-1"
        print(f"Map c = {label} (odd n in [3, {upper}), count={len(odds)}):")
        print(f"  Verified L_{label}(n) == v_2(n {'+' if c_val > 0 else '-'} 1) on all {len(odds)} inputs.")
        print(f"  Mean odd-run k:        {statistics.mean(ks):.4f} (max={max(ks)})")
        print(f"  Mean even-halvings r:  {statistics.mean(rs):.4f} (max={max(rs)})")
        print(f"  Mean log2(n'/n):       {statistics.mean(log_ratios):+.4f} bits/macro-block")
        print(f"  Single-block P(n'<n):  {100 * contracts / len(odds):.2f}%")

    # Macro-block 1-circuits (n' == n) in odd n in [1, 5000]
    fixed_plus: List[int] = []
    for n in range(1, 5000, 2):
        k, r, n_prime = macro_block_step(n, 1)
        if n_prime == n:
            fixed_plus.append(n)
            # Verify 1-circuit identity: m*(2^(k+r) - 3^k) == 2^r - 1
            m = (n + 1) >> k
            assert m * ((1 << (k + r)) - (3 ** k)) == (1 << r) - 1

    fixed_minus: List[int] = []
    # Note: n=1 has L_{-1}(1) = inf (T_{-1}(1) = 1 directly without ever hitting even)
    for n in range(3, 5000, 2):
        k, r, n_prime = macro_block_step(n, -1)
        if n_prime == n:
            fixed_minus.append(n)
            m = (n - 1) >> k
            assert m * ((3 ** k) - (1 << (k + r))) == (1 << r) - 1

    assert fixed_plus == [1], f"Expected macro fixed points +1 == [1], got {fixed_plus}"
    assert fixed_minus == [5], f"Expected macro fixed points -1 == [5], got {fixed_minus}"

    print("\nMacro-block 1-circuits (odd n in [1, 5000]):")
    print(f"  c = +1: {fixed_plus}  (n=1: k=1, r=1, 2^2 - 3^1 = 2^1 - 1)")
    print(f"  c = -1: {fixed_minus}  (plus n=1 where L_-1(1)=inf; n=5: k=2, r=1, 3^2 - 2^3 = 2^1 - 1)\n")


# =============================================================================
# Experiment 4: Basin Wall Formation & Collapse Across Odd c
# =============================================================================

def exp_4_odd_c_wall_collapse() -> None:
    """
    Compare cycle spectra and basin partitions across odd c in {-5, -3, -1, +1, +3, +5}
    for all odd n in [1, 10000].
    """
    print("=" * 78)
    print("Experiment 4: Basin Wall Formation & Collapse Across Odd c (odd n in [1, 10000])")
    print("=" * 78)

    odds = list(range(1, 10000, 2))
    total = len(odds)
    c_values = [-5, -3, -1, 1, 3, 5]

    cycles_by_c: Dict[int, Set[FrozenSet[int]]] = {}

    for c in c_values:
        basin_cache: Dict[int, Optional[int]] = {}
        cycle_info: Dict[int, Tuple[FrozenSet[int], int, int]] = {}
        basin_counts: Dict[int, int] = {}
        unresolved = 0

        for n in odds:
            cid = trace_cycle(n, c, basin_cache, cycle_info, max_steps=5000)
            if cid is None:
                unresolved += 1
            else:
                basin_counts[cid] = basin_counts.get(cid, 0) + 1

        pos_cycles: List[Tuple[int, FrozenSet[int], int, int, int]] = []
        neg_cycles: List[Tuple[int, FrozenSet[int], int, int, int]] = []
        for cid, cnt in sorted(basin_counts.items()):
            elems, a, b = cycle_info[cid]
            if cid > 0:
                pos_cycles.append((cid, elems, a, b, cnt))
            else:
                neg_cycles.append((cid, elems, a, b, cnt))

        cycles_by_c[c] = {elems for _, elems, _, _, _ in pos_cycles}

        print(f"\nc = {c:+d}  (positive cycles: {len(pos_cycles)}, "
              f"non-pos sinks: {len(neg_cycles)}, unresolved: {unresolved})")
        for cid, elems, a, b, cnt in pos_cycles:
            denom = (1 << b) - (3 ** a)
            g = math.gcd(abs(c), abs(denom))
            share = 100.0 * cnt / total
            preview = sorted(elems)
            preview_str = str(preview) if len(preview) <= 6 else f"[{preview[0]}, {preview[1]}, ..., {preview[-1]}] (len={len(preview)})"
            print(f"  min={cid:4d}  (a={a:2d}, b={b:2d})  2^b-3^a={denom:7d}  "
                  f"gcd(|c|,|D|)={g:2d}  share={share:6.2f}%  {preview_str}")
        for cid, elems, a, b, cnt in neg_cycles:
            share = 100.0 * cnt / total
            print(f"  [non-pos sink] min={cid} (len={len(elems)}, share={share:6.2f}%)")

    # Assertions matching expected spectra
    assert cycles_by_c[1] == {frozenset({1, 2})}, f"Unexpected +1 cycles: {cycles_by_c[1]}"
    assert cycles_by_c[-1] == {
        frozenset({1}),
        frozenset({5, 7, 10}),
        frozenset({17, 25, 37, 55, 82, 41, 61, 91, 136, 68, 34}),
    }, f"Unexpected -1 cycles: {cycles_by_c[-1]}"
    cyc_19 = frozenset({19, 31, 49, 76, 38})
    assert cyc_19 in cycles_by_c[5], f"Expected 19-cycle for c=+5, got {cycles_by_c[5]}"

    print("\nAssertions passed: c=+1 collapses to {1,2}; c=-1 splits into 3 basins; "
          "c=+5 unlocks the 19-cycle via gcd(5, 2^5 - 3^3) = 5.\n")


# =============================================================================
# CLI Entry Point
# =============================================================================

def main() -> None:
    experiments = {
        "1": exp_1_2adic_cylinder_walls,
        "2": exp_2_bitflip_hypercube_wall,
        "3": exp_3_reach_even_directionality,
        "4": exp_4_odd_c_wall_collapse,
    }

    selected = sys.argv[1:] if len(sys.argv) > 1 else ["1", "2", "3", "4"]
    t0 = time.perf_counter()

    for key in selected:
        if key not in experiments:
            print(f"Unknown experiment '{key}'. Choose from 1, 2, 3, 4.")
            sys.exit(1)
        experiments[key]()

    elapsed = time.perf_counter() - t0
    print(f"Completed experiments {selected} in {elapsed:.3f}s.")


if __name__ == "__main__":
    main()
