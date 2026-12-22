#!/usr/bin/env python3
"""
2-Adic Topology & Directional +1 Lab for the Collatz Conjecture
=================================================================
Explores the accelerated 3x + c map on Z_2 and N+:

    T_c(n) = n / 2           if n is even
           = (3n + c) / 2    if n is odd

for odd integers c (primarily c = +1 vs c = -1).

Experiments:
  A: Exact 2-adic isomorphism Q_k(c*x; c) = Q_k(x; 1) and inverse Q_k^{-1}
  B: Directional half-space flip in Bernstein's periodic-point formula (b <= 12)
  C: Carry-chain / sticky-odd duality and +c/(2n) multiplicative drift
  D: Joint (Z_2 x R_{>0}) basin & 2-adic bridge probe for odd n in [3, 5000]

Requirements: Python 3.9+, standard library only.
"""

from fractions import Fraction
import math
import statistics
import sys
import time
from typing import Dict, FrozenSet, List, Optional, Set, Tuple


# =============================================================================
# Core 2-Adic & Accelerated Collatz Primitives
# =============================================================================

def accelerated_step(n: int, c: int = 1) -> int:
    """Single accelerated Collatz step T_c(n): n/2 if even, (3n+c)/2 if odd."""
    if n % 2 == 0:
        return n // 2
    return (3 * n + c) // 2


def parity_vector(x: int, k: int, c: int = 1) -> Tuple[int, ...]:
    """
    Compute the k-step parity vector Q_k(x; c) in {0, 1}^k.

    Because the j-th parity bit depends only on x mod 2^(j+1), evaluating
    on r = x % (1 << k) with integer steps gives the exact 2-adic result.
    """
    if k <= 0:
        return ()
    cur = x % (1 << k)
    bits: List[int] = []
    for _ in range(k):
        bit = cur & 1
        bits.append(bit)
        cur = accelerated_step(cur, c)
    return tuple(bits)


def bernstein_numerator(bits: Tuple[int, ...]) -> int:
    """
    Compute N(p) = sum_{j=0}^{a-1} 2^{d_j} * 3^{a - 1 - j},
    where d_0 < d_1 < ... < d_{a-1} are the positions of 1s in bits.
    """
    ones = [idx for idx, b in enumerate(bits) if b == 1]
    a = len(ones)
    total = 0
    for j, d_j in enumerate(ones):
        total += (1 << d_j) * (3 ** (a - 1 - j))
    return total


def inverse_parity_mod(bits: Tuple[int, ...], c: int = 1) -> int:
    """
    Compute the unique residue x in [0, 2^k) such that Q_k(x; c) == bits:

        x === -c * N(bits) * (3^a)^{-1}  (mod 2^k)
    """
    k = len(bits)
    if k == 0:
        return 0
    mod = 1 << k
    a = sum(bits)
    num = bernstein_numerator(bits)
    inv_3a = pow(3 ** a, -1, mod)
    return (-c * num * inv_3a) % mod


def periodic_point(bits: Tuple[int, ...], c: int = 1) -> Optional[Fraction]:
    """
    Compute the exact rational periodic point x_0 in Z_{(2)} for bits^infty:

        x_0(p, c) = c * N(p) / (2^b - 3^a)

    Returns None if bits is empty or 2^b == 3^a.
    """
    b = len(bits)
    if b == 0:
        return None
    a = sum(bits)
    denom = (1 << b) - (3 ** a)
    if denom == 0:
        return None
    num = c * bernstein_numerator(bits)
    return Fraction(num, denom)


def is_primitive_canonical(bits: Tuple[int, ...]) -> bool:
    """
    Return True iff bits is aperiodic (minimal period == len(bits))
    and lexicographically minimal among its cyclic rotations.
    """
    b = len(bits)
    if b == 0:
        return False
    for d in range(1, b):
        if b % d == 0 and bits[:d] * (b // d) == bits:
            return False
    for shift in range(1, b):
        if bits[shift:] + bits[:shift] < bits:
            return False
    return True


def integer_orbit_cycle(x0: int, b: int, c: int) -> FrozenSet[int]:
    """Collect the b elements of an integer cycle starting at x0."""
    cur = x0
    elems: Set[int] = set()
    for _ in range(b):
        elems.add(cur)
        cur = accelerated_step(cur, c)
    assert cur == x0, f"Orbit starting at {x0} did not close after {b} steps"
    return frozenset(elems)


def common_prefix_len(u: Tuple[int, ...], v: Tuple[int, ...]) -> int:
    """Count matching leading bits between two equal-or-different-length tuples."""
    limit = min(len(u), len(v))
    for i in range(limit):
        if u[i] != v[i]:
            return i
    return limit


# =============================================================================
# Experiment A: Pure 2-Adic Isomorphism
# =============================================================================

def exp_a_2adic_isomorphism() -> None:
    """
    Verify that inside Z_2 alone, T_c and T_1 are topologically conjugate via x -> c*x:
        Q_k(c * x; c) == Q_k(x; 1)
    and that Q_k^{-1}(.; c) is an exact bijection {0,1}^k <-> Z / 2^k Z.
    """
    print("=" * 74)
    print("Experiment A: Pure 2-Adic Isomorphism & Inverse Conjugacy")
    print("=" * 74)

    k_iso = 10
    mod_iso = 1 << k_iso
    c_values = [1, -1, 3, 5]

    for c in c_values:
        for x in range(mod_iso):
            lhs = parity_vector(c * x, k_iso, c)
            rhs = parity_vector(x, k_iso, 1)
            assert lhs == rhs, f"Isomorphism failed at c={c}, x={x}: {lhs} != {rhs}"

    k_inv = 8
    mod_inv = 1 << k_inv
    for c in c_values:
        recovered_residues: Set[int] = set()
        for mask in range(mod_inv):
            bits = tuple((mask >> i) & 1 for i in range(k_inv))
            x = inverse_parity_mod(bits, c)
            assert 0 <= x < mod_inv
            assert parity_vector(x, k_inv, c) == bits, (
                f"Inverse conjugacy failed at c={c}, bits={bits}, got x={x}"
            )
            recovered_residues.add(x)
        assert len(recovered_residues) == mod_inv, f"Not a bijection for c={c}"

    print(f"Verified Q_{k_iso}(c*x; c) == Q_{k_iso}(x; 1) for all {mod_iso} residues "
          f"and c in {c_values}.")
    print(f"Verified Q_{k_inv}^(-1)(.; c) is an exact bijection {{0,1}}^{k_inv} <-> "
          f"Z/{mod_inv}Z for all c in {c_values}.")
    print("Conclusion: Pure 2-adic topology cannot tell +1 apart from -1.\n")


# =============================================================================
# Experiment B: Directional Half-Space Flip in Periodic Points
# =============================================================================

def exp_b_directional_cycles() -> None:
    """
    Enumerate all primitive non-zero parity words of length b = 1..12 and compute
    their exact periodic points x_0(p, c) = c * N(p) / (2^b - 3^a) for c = +1, -1.
    """
    print("=" * 74)
    print("Experiment B: Directional Cycle Spectrum (b = 1..12)")
    print("=" * 74)

    max_b = 12
    primitive_words: List[Tuple[int, ...]] = []
    for b in range(1, max_b + 1):
        for mask in range(1, 1 << b):  # skip all-zero word (0,...,0) -> x_0 = 0
            bits = tuple((mask >> i) & 1 for i in range(b))
            if is_primitive_canonical(bits):
                primitive_words.append(bits)

    print(f"Total primitive non-zero parity cycles (1 <= b <= {max_b}): {len(primitive_words)}")

    found_pos_cycles: Dict[int, List[Tuple[int, int, int, int, FrozenSet[int]]]] = {1: [], -1: []}

    for c in (1, -1):
        z_pos = 0
        z_neg = 0
        q_pos = 0
        q_neg = 0
        contractive_pos = 0
        expansive_pos = 0

        for bits in primitive_words:
            b = len(bits)
            a = sum(bits)
            x0 = periodic_point(bits, c)
            assert x0 is not None
            denom = (1 << b) - (3 ** a)
            num = bernstein_numerator(bits)

            if x0 > 0:
                if denom > 0:
                    contractive_pos += 1
                else:
                    expansive_pos += 1
                if x0.denominator == 1:
                    z_pos += 1
                    cyc = integer_orbit_cycle(x0.numerator, b, c)
                    found_pos_cycles[c].append((a, b, denom, num, cyc))
                else:
                    q_pos += 1
            else:
                if x0.denominator == 1:
                    z_neg += 1
                else:
                    q_neg += 1

        label = "+1 (3n+1)" if c == 1 else "-1 (3n-1)"
        print(f"\nMap c = {label}:")
        print(f"  Periodic points in Z^+:           {z_pos}")
        print(f"  Periodic points in Z^-:           {z_neg}")
        print(f"  Periodic points in Q_+ \\ Z:       {q_pos} "
              f"(contractive 2^b>3^a: {contractive_pos}, expansive 2^b<3^a: {expansive_pos})")
        print(f"  Periodic points in Q_- \\ Z:       {q_neg}")
        print(f"  Positive-integer cycles found (b <= {max_b}):")
        for a, b, denom, num, cyc in found_pos_cycles[c]:
            elems_sorted = sorted(cyc)
            print(f"    (a={a:2d}, b={b:2d})  2^b - 3^a = {denom:5d}  N(p) = {num:<6d}  "
                  f"cycle = {elems_sorted}")

    # Assertions against known cycle catalogs up to period b = 12
    pos_sets_plus = {entry[4] for entry in found_pos_cycles[1]}
    pos_sets_minus = {entry[4] for entry in found_pos_cycles[-1]}

    assert pos_sets_plus == {frozenset({1, 2})}, f"Unexpected +1 cycles: {pos_sets_plus}"
    expected_minus = {
        frozenset({1}),
        frozenset({5, 7, 10}),
        frozenset({17, 25, 37, 55, 82, 41, 61, 91, 136, 68, 34}),
    }
    assert pos_sets_minus == expected_minus, f"Unexpected -1 cycles: {pos_sets_minus}"
    print("\nAssertions passed: +1 admits only {1,2} (contractive side 2^b > 3^a), "
          "while -1 admits {1}, {5,7,10}, {17..136} (expansive side 2^b < 3^a).\n")


# =============================================================================
# Experiment C: Carry-Chain Duality & Multiplicative Drift
# =============================================================================

def consecutive_odd_steps(n: int, c: int) -> int:
    """Count how many consecutive odd steps occur starting from n before hitting even."""
    steps = 0
    cur = n
    while cur % 2 == 1:
        cur = accelerated_step(cur, c)
        steps += 1
    return steps


def exp_c_carry_chain_duality() -> None:
    """
    Verify carry-chain / sticky-odd duality:
      - T_{+1}^k(2^k - 1) = 3^k - 1 (even) after k consecutive odd steps
      - T_{-1}^k(2^k + 1) = 3^k + 1 (even) after k consecutive odd steps
    and measure the directional +c/(2n) drift over odd integers in [3, 2^14).
    """
    print("=" * 74)
    print("Experiment C: Carry-Chain Duality & Directional +c/(2n) Drift")
    print("=" * 74)

    print("\nCarry-chain identities (k = 2..12):")
    print(f"  {'k':>2} | {'2^k-1':>6} -> {'T_+1^k':>8} (odd_run) | "
          f"{'2^k+1':>6} -> {'T_-1^k':>8} (odd_run)")
    print("  " + "-" * 58)

    for k in range(2, 13):
        n_ones = (1 << k) - 1
        cur_p = n_ones
        for step in range(k):
            assert cur_p % 2 == 1, f"Expected odd at step {step} for 2^{k}-1 under T_+1"
            cur_p = accelerated_step(cur_p, 1)
        assert cur_p == (3 ** k) - 1 and cur_p % 2 == 0
        run_p = consecutive_odd_steps(n_ones, 1)
        assert run_p == k

        n_sparse = (1 << k) + 1
        cur_m = n_sparse
        for step in range(k):
            assert cur_m % 2 == 1, f"Expected odd at step {step} for 2^{k}+1 under T_-1"
            cur_m = accelerated_step(cur_m, -1)
        assert cur_m == (3 ** k) + 1 and cur_m % 2 == 0
        run_m = consecutive_odd_steps(n_sparse, -1)
        assert run_m == k

        if k in (2, 3, 4, 6, 8, 10, 12):
            print(f"  {k:2d} | {n_ones:6d} -> {cur_p:8d} ({run_p:2d}     ) | "
                  f"{n_sparse:6d} -> {cur_m:8d} ({run_m:2d}     )")

    # Empirical odd-run lengths and multiplicative drift on odd n in [3, 2^14)
    upper = 1 << 14
    odds = range(3, upper, 2)
    runs_plus: List[int] = []
    runs_minus: List[int] = []
    delta_log_plus: List[float] = []
    delta_log_minus: List[float] = []

    base_log = math.log2(1.5)
    for n in odds:
        runs_plus.append(consecutive_odd_steps(n, 1))
        runs_minus.append(consecutive_odd_steps(n, -1))
        delta_log_plus.append(math.log2(accelerated_step(n, 1) / n) - base_log)
        delta_log_minus.append(math.log2(accelerated_step(n, -1) / n) - base_log)

    print(f"\nOdd integers in [3, {upper}) (count = {len(runs_plus)}):")
    print(f"  Mean initial odd-run length:  T_+1 = {statistics.mean(runs_plus):.4f}, "
          f"T_-1 = {statistics.mean(runs_minus):.4f} (both match geometric mean 2.0)")
    print(f"  Max initial odd-run length:   T_+1 = {max(runs_plus)}, T_-1 = {max(runs_minus)}")
    print(f"  Mean directional log2 shift [log2(T_c(n)/n) - log2(3/2)]:")
    print(f"    c = +1: {statistics.mean(delta_log_plus):+.6e}  (strictly > 0)")
    print(f"    c = -1: {statistics.mean(delta_log_minus):+.6e}  (strictly < 0)\n")


# =============================================================================
# Experiment D: Joint (Z_2 x R_{>0}) Basin & Bridge Probe
# =============================================================================

def exp_d_bridge_probe() -> None:
    """
    Track odd n in [3, 5000] under T_{+1} and T_{-1} in the joint space (Z_2 x R_{>0}):
      - basin membership (which cycle the orbit enters),
      - accelerated steps to cycle entry,
      - maximum Archimedean excursion log2(mu(n) / n),
      - 2-adic prefix alignment (common prefix length of Q_32(n; c) with cycle tail).
    """
    print("=" * 74)
    print("Experiment D: Joint (Z_2 x R_{>0}) Basin & Bridge Probe (odd n in [3, 5000])")
    print("=" * 74)

    max_n = 5000
    max_steps = 5000
    k_probe = 32

    # Known cycle lookup maps: element -> (basin_name, canonical_cycle_parity_32)
    # Under T_+1: {1, 2}
    plus_cycle_elems = {1, 2}
    # Under T_-1: {1}, {5, 7, 10}, {17, ..., 136}
    minus_cycles = {
        "C1 {1}": {1},
        "C5 {5,7,10}": {5, 7, 10},
        "C17 {17..136}": {17, 25, 37, 55, 82, 41, 61, 91, 136, 68, 34},
    }

    # Precompute parity vectors of cycle starting points for 2-adic alignment probe
    plus_cycle_q = {e: parity_vector(e, k_probe, 1) for e in plus_cycle_elems}
    minus_cycle_q: Dict[str, List[Tuple[int, ...]]] = {
        name: [parity_vector(e, k_probe, -1) for e in elems]
        for name, elems in minus_cycles.items()
    }

    def analyze_map(c: int) -> Dict[str, Dict[str, List[float]]]:
        stats_by_basin: Dict[str, Dict[str, List[float]]] = {}
        mod8_counts: Dict[str, Dict[int, int]] = {}

        for n in range(3, max_n + 1, 2):
            cur = n
            peak = n
            steps = 0
            basin = "UNRESOLVED"

            while steps < max_steps:
                if c == 1 and cur in plus_cycle_elems:
                    basin = "C1 {1,2}"
                    break
                if c == -1:
                    hit = False
                    for name, elems in minus_cycles.items():
                        if cur in elems:
                            basin = name
                            hit = True
                            break
                    if hit:
                        break
                cur = accelerated_step(cur, c)
                if cur > peak:
                    peak = cur
                steps += 1

            assert basin != "UNRESOLVED", f"Orbit did not hit known cycle for c={c}, n={n}"

            if basin not in stats_by_basin:
                stats_by_basin[basin] = {
                    "steps": [],
                    "exc": [],
                    "q_align": [],
                }
                mod8_counts[basin] = {1: 0, 3: 0, 5: 0, 7: 0}

            qn = parity_vector(n, k_probe, c)
            if c == 1:
                max_align = max(common_prefix_len(qn, cq) for cq in plus_cycle_q.values())
            else:
                max_align = max(common_prefix_len(qn, cq) for cq in minus_cycle_q[basin])

            stats_by_basin[basin]["steps"].append(float(steps))
            stats_by_basin[basin]["exc"].append(math.log2(peak / n))
            stats_by_basin[basin]["q_align"].append(float(max_align))
            mod8_counts[basin][n % 8] += 1

        label = "+1 (3n+1)" if c == 1 else "-1 (3n-1)"
        print(f"\nBasins for c = {label} (odd n in [3, {max_n}], total = {(max_n - 1) // 2}):")
        print(f"  {'Basin':<16} {'Count':>6} {'Share':>7} {'MeanSteps':>10} "
              f"{'MeanLog2Exc':>12} {'MeanQAlign':>11}  mod 8 (1,3,5,7)")
        print("  " + "-" * 86)

        total = (max_n - 1) // 2
        for basin in sorted(stats_by_basin.keys()):
            d = stats_by_basin[basin]
            cnt = len(d["steps"])
            share = 100.0 * cnt / total
            m_steps = statistics.mean(d["steps"])
            m_exc = statistics.mean(d["exc"])
            m_align = statistics.mean(d["q_align"])
            mc = mod8_counts[basin]
            mod_str = f"({mc[1]}, {mc[3]}, {mc[5]}, {mc[7]})"
            print(f"  {basin:<16} {cnt:6d} {share:6.1f}% {m_steps:10.2f} "
                  f"{m_exc:12.3f} {m_align:11.2f}  {mod_str}")

        return stats_by_basin

    analyze_map(1)
    analyze_map(-1)
    print()


# =============================================================================
# CLI Entry Point
# =============================================================================

def main() -> None:
    experiments = {
        "A": exp_a_2adic_isomorphism,
        "B": exp_b_directional_cycles,
        "C": exp_c_carry_chain_duality,
        "D": exp_d_bridge_probe,
    }

    selected = [arg.upper() for arg in sys.argv[1:]] if len(sys.argv) > 1 else ["A", "B", "C", "D"]
    t0 = time.perf_counter()

    for key in selected:
        if key not in experiments:
            print(f"Unknown experiment '{key}'. Choose from A, B, C, D.")
            sys.exit(1)
        experiments[key]()

    elapsed = time.perf_counter() - t0
    print(f"Completed selected experiments {selected} in {elapsed:.3f}s.")


if __name__ == "__main__":
    main()
