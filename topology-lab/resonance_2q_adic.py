#!/usr/bin/env python3
"""
Direction 1 Lab: Simultaneous (2, q)-Adic Resonance Trap (q in {3, 5, 7}, c in {+1, -1})
=========================================================================================
Tests the (2, q)-adic resonance trap against sustained climbs across:
  - 3n + 1 vs 3n - 1
  - 5n + 1 vs 5n - 1
  - 7n + 1 vs 7n - 1

Experiments:
  1: Universal (q - 2) reach-even & (2, q)-adic compression laws
  2: Exact CRT solver for double-climb resonance (k1, r1=1) -> (k2 >= k2_min)
  3: Empirical sustained expanding streaks across q in {3, 5, 7}, c in {+1, -1}
  4: Exact exponential periodic-climb barrier 2^{bT+1} - |x0| under +1 vs O(1) under -1

Requirements: Python 3.9+, standard library only.
"""

from fractions import Fraction
import math
import statistics
import sys
import time
from typing import Dict, List, Optional, Set, Tuple


# =============================================================================
# Core Primitives
# =============================================================================

def accelerated_step(n: int, q: int = 3, c: int = 1) -> int:
    """Single accelerated q*n + c step: n/2 if even, (q*n + c)/2 if odd."""
    if n % 2 == 0:
        return n // 2
    return (q * n + c) // 2


def v2(n: int) -> int:
    """Exact 2-adic valuation of positive integer n > 0."""
    assert n > 0, f"v2 requires positive integer, got {n}"
    return (n & -n).bit_length() - 1


def macro_block_step(n: int, q: int = 3, c: int = 1) -> Tuple[int, int, int]:
    """
    Execute one macro-block from odd n > 0 with (q - 2)*n + c > 0:
      - k odd accelerated steps until hitting even E = T_{q,c}^k(n)
      - r = v2(E) halvings back to odd n' = E // 2^r
    Returns (k, r, n_prime).
    """
    assert n > 0 and n % 2 == 1
    assert (q - 2) * n + c > 0, f"Infinite odd run at n={n}, q={q}, c={c}"
    cur = n
    k = 0
    while cur % 2 != 0:
        cur = accelerated_step(cur, q, c)
        k += 1
    r = v2(cur)
    n_prime = cur >> r
    return k, r, n_prime


def crt_two(a1: int, m1: int, a2: int, m2: int) -> Tuple[int, int]:
    """
    Solve x === a1 (mod m1), x === a2 (mod m2) for coprime m1, m2 >= 1.
    Returns (x, m1 * m2) with 0 <= x < m1 * m2.
    """
    if m2 == 1:
        return a1 % m1, m1
    if m1 == 1:
        return a2 % m2, m2
    inv_m1 = pow(m1, -1, m2)
    t = ((a2 - a1) * inv_m1) % m2
    x = a1 + m1 * t
    mod = m1 * m2
    return x % mod, mod


# =============================================================================
# Experiment 1: Universal (q - 2) Reach-Even & (2, q)-Adic Compression Laws
# =============================================================================

def exp_1_general_2q_laws() -> None:
    """
    Verify across q in {3, 5, 7} and c in {+1, -1} for odd n in [3, 2^13):
      - Reach-Even Law: k == v_2((q - 2)*n + c)
      - (2, q)-Adic Compression: ((q - 2) * 2^r * n' + c) === 0 (mod q^k)
    and compare single-block drift & sticky-odd fixed point x^* = -c / (q - 2).
    """
    print("=" * 80)
    print("Experiment 1: Universal (q - 2) Reach-Even & (2, q)-Adic Compression Laws")
    print("=" * 80)

    odds = list(range(3, 1 << 13, 2))
    print(f"Testing {len(odds)} odd integers in [3, {1 << 13}) per (q, c) pair...\n")
    h_lr = "Mean log2(n'/n)"
    h_pc = "P(n' < n)"
    print(f"  {'(q, c)':>8} {'x*=-c/(q-2)':>12} {'(1,1) mult q/4':>15} "
          f"{h_lr:>16} {h_pc:>10}")
    print("  " + "-" * 70)

    for q in (3, 5, 7):
        for c in (1, -1):
            log_ratios: List[float] = []
            contracts = 0

            for n in odds:
                k, r, n_prime = macro_block_step(n, q, c)
                expected_k = v2((q - 2) * n + c)
                assert k == expected_k, (
                    f"Reach-even mismatch at q={q}, c={c}, n={n}: {k} != {expected_k}"
                )
                comp_lhs = (q - 2) * (1 << r) * n_prime + c
                assert comp_lhs % (q ** k) == 0, (
                    f"Compression mismatch at q={q}, c={c}, n={n}, k={k}"
                )
                log_ratios.append(math.log2(n_prime / n))
                if n_prime < n:
                    contracts += 1

            x_star = Fraction(-c, q - 2)
            mult_11 = q / 4.0
            mean_lr = statistics.mean(log_ratios)
            p_con = 100.0 * contracts / len(odds)
            lbl = f"({q}, {c:+d})"
            print(f"  {lbl:>8} {str(x_star):>12} {mult_11:15.2f} {mean_lr:+16.4f} {p_con:9.2f}%")

    print("\nVerified all 6 (q, c) laws. Only q=3 has integer x* in Z and q/4 = 0.75 < 1.\n")


# =============================================================================
# Experiment 2: Exact CRT Solver for Double-Climb Resonance
# =============================================================================

def smallest_double_climb_n(q: int, c: int, k1: int, r1: int, k2: int) -> int:
    """
    Compute the smallest odd positive integer n >= 1 whose first macro-block has
    (k, r) == (k1, r1) and whose second macro-block has k_next >= k2.
    """
    mod_2 = 1 << (k2 + r1)
    inv_qk1 = pow(q ** k1, -1, mod_2)
    a2 = (-c * ((1 << r1) - 1) * inv_qk1) % mod_2

    mod_q2 = q - 2
    if mod_q2 == 1:
        m_mod, mod_total = a2, mod_2
    else:
        inv_2k1 = pow(1 << k1, -1, mod_q2)
        aq = (c * inv_2k1) % mod_q2
        m_mod, mod_total = crt_two(a2, mod_2, aq, mod_q2)

    m = m_mod if m_mod > 0 else mod_total
    while True:
        num = m * (1 << k1) - c
        if num > 0 and num % mod_q2 == 0:
            n = num // mod_q2
            if n >= 1 and n % 2 == 1 and (q - 2) * n + c > 0:
                return n
        m += mod_total


def exp_2_crt_resonance_double_climb() -> None:
    """
    Solve the exact (2, q)-adic CRT congruence for double-climb resonance
    (k1, r1=1) -> (k_next >= k2) across q in {3, 5, 7}, c in {+1, -1}.
    """
    print("=" * 80)
    print("Experiment 2: Exact CRT Double-Climb Resonance n_min(q, c; k1, r1=1, k2)")
    print("=" * 80)

    patterns = [(2, 2), (2, 3), (3, 2), (3, 3), (4, 4)]
    header = "  (q, c)   | " + "  ".join(f"({k1},1)->k>={k2}" for k1, k2 in patterns)
    print("\n" + header)
    print("  " + "-" * (len(header) - 2))

    for q in (3, 5, 7):
        for c in (1, -1):
            cells: List[str] = []
            for k1, k2 in patterns:
                n_min = smallest_double_climb_n(q, c, k1, 1, k2)
                # Verify by direct simulation
                ak1, ar1, n_next = macro_block_step(n_min, q, c)
                ak2, _, _ = macro_block_step(n_next, q, c)
                assert (ak1, ar1) == (k1, 1) and ak2 >= k2, (
                    f"CRT verification failed at q={q}, c={c}, ({k1},1)->{k2}: "
                    f"n_min={n_min} gave ({ak1},{ar1})->{ak2}"
                )

                if q == 3 and c == 1 and (k1, k2) == (2, 2):
                    assert n_min == 27 and ak2 == 5, f"Expected n_min=27, k2=5; got {n_min}, {ak2}"
                if q == 3 and c == -1 and (k1, k2) == (2, 2):
                    assert n_min == 5 and n_next == 5, f"Expected n_min=5, n'=5; got {n_min}, {n_next}"

                cells.append(f"{n_min:5d} (k2={ak2:2d})")
            lbl = f"({q}, {c:+d})"
            print(f"  {lbl:<8} | " + " ".join(cells))

    print("\nVerified: CRT resonance recovers n=27 (k2=5) for (3,+1) and n=5 (fixed) for (3,-1).\n")


# =============================================================================
# Experiment 3: Empirical Sustained Expanding Streaks (q=3 vs q=5,7)
# =============================================================================

def exp_3_sustained_climb_scaling() -> None:
    """
    Over odd n in [3, 2^16), trace up to 25 macro-blocks for all 6 (q, c) pairs
    to measure consecutive expanding streaks and divergence/runaway fractions.
    """
    print("=" * 80)
    print("Experiment 3: Empirical Sustained Expanding Streaks (odd n in [3, 2^16))")
    print("=" * 80)

    upper = 1 << 16
    odds = list(range(3, upper, 2))
    total = len(odds)
    max_t = 25
    overflow_cap = 10 ** 60
    checkpoints = (1, 5, 10, 20)

    streak_rows: List[str] = []
    growth_rows: List[str] = []

    for q in (3, 5, 7):
        for c in (1, -1):
            max_streak_seen = 0
            n_min_streak: Dict[int, Optional[int]] = {s: None for s in range(1, 7)}
            above_counts: Dict[int, int] = {t: 0 for t in checkpoints}

            for n in odds:
                cur = n
                streak = 0
                streak_broken = False
                seen_small: Set[int] = {cur}
                overflowed = False

                for t in range(1, max_t + 1):
                    if cur <= 1 and (q - 2) * cur + c <= 0:
                        # Fixed point (e.g., q=3, c=-1 at cur=1)
                        streak_broken = True
                        nxt = cur
                    else:
                        _, _, nxt = macro_block_step(cur, q, c)

                    if not streak_broken:
                        if nxt > cur:
                            streak += 1
                            if streak > max_streak_seen:
                                max_streak_seen = streak
                            for s in range(1, min(streak, 6) + 1):
                                if n_min_streak[s] is None:
                                    n_min_streak[s] = n
                        else:
                            streak_broken = True

                    cur = nxt
                    if cur > overflow_cap:
                        overflowed = True
                        for tc in checkpoints:
                            if tc >= t:
                                above_counts[tc] += 1
                        break

                    if t in checkpoints and cur > n:
                        above_counts[t] += 1

                    # Fast cycle short-circuit for tiny trapped values
                    if cur in seen_small:
                        for tc in checkpoints:
                            if tc > t and cur > n:
                                above_counts[tc] += 1
                        break
                    if cur < 10000:
                        seen_small.add(cur)

                _ = overflowed

            lbl = f"({q}, {c:+d})"
            s_cells = "  ".join(
                f"{(str(n_min_streak[s]) if n_min_streak[s] is not None else '-'):>6}"
                for s in range(1, 7)
            )
            streak_rows.append(f"  {lbl:<8} {max_streak_seen:9d}  {s_cells}")

            g_cells = "  ".join(f"{100.0 * above_counts[t] / total:7.2f}%" for t in checkpoints)
            growth_rows.append(f"  {lbl:<8}  {g_cells}")

    print("\nMinimum odd n in [3, 65536) achieving S consecutive expanding macro-blocks from t=0:")
    print(f"  {'(q, c)':<8} {'MaxStreak':>9}  " + "  ".join(f"{'S=' + str(s):>6}" for s in range(1, 7)))
    print("  " + "-" * 66)
    for row in streak_rows:
        print(row)

    print("\nFraction of odd n in [3, 65536) with cur_t > n at macro-block step t:")
    print(f"  {'(q, c)':<8}  " + "  ".join(f"{'t=' + str(t):>8}" for t in checkpoints))
    print("  " + "-" * 48)
    for row in growth_rows:
        print(row)

    print()


# =============================================================================
# Experiment 4: Exact Periodic Expanding-Pattern Exponential Barrier (q = 3)
# =============================================================================

def verify_pattern_prefix(n: int, pattern: List[Tuple[int, int]], repeats: int, c: int) -> bool:
    """Verify by simulation that n executes `pattern * repeats` macro-blocks under T_{3, c}."""
    cur = n
    for _ in range(repeats):
        for exp_k, exp_r in pattern:
            k, r, cur = macro_block_step(cur, 3, c)
            if (k, r) != (exp_k, exp_r):
                return False
    return True


def exp_4_periodic_climb_exponential_barrier() -> None:
    """
    Compare minimum starting odd integer for T repeats of expanding macro-block words:
      - W_1 = [(2, 1)]           (b = 3, |x_0| = 5)
      - W_2 = [(4, 1), (3, 3)]   (b = 11, |x_0| = 17)
    under c = +1 (exponential 2^{bT+1} - |x_0| barrier) vs c = -1 (constant |x_0|).
    """
    print("=" * 80)
    print("Experiment 4: Periodic Expanding-Pattern Barrier (+1 Exponential vs -1 Constant)")
    print("=" * 80)

    w1 = [(2, 1)]
    print("\nPattern W_1 = [(2, 1)]  (b=3, growth (9/8)^T, x_0(+1) = -5):")
    print(f"  {'T':>2} {'n_min(+1) = 2^(3T+1)-5':>24} {'n_min(-1)':>11} {'Growth (9/8)^T':>16}")
    print("  " + "-" * 58)

    for T in range(1, 9):
        n_plus = (1 << (3 * T + 1)) - 5
        assert verify_pattern_prefix(n_plus, w1, T, 1), f"W_1^{T} failed at n={n_plus}"
        # Also confirm 2^(3T) - 5 fails the exact final r=1 condition
        n_too_small = (1 << (3 * T)) - 5
        assert not verify_pattern_prefix(n_too_small, w1, T, 1)

        # Brute-force minimality check for T <= 4
        if T <= 4:
            for cand in range(3, n_plus, 2):
                assert not verify_pattern_prefix(cand, w1, T, 1), (
                    f"Found smaller W_1^{T} at n={cand} < {n_plus}"
                )

        assert verify_pattern_prefix(5, w1, T, -1), f"W_1^{T} failed at n=5 under c=-1"
        print(f"  {T:2d} {n_plus:24d} {5:11d} {(9.0 / 8.0) ** T:16.4f}")

    w2 = [(4, 1), (3, 3)]
    print("\nPattern W_2 = [(4, 1), (3, 3)]  (b=11, growth (2187/2048)^T, x_0(+1) = -17):")
    print(f"  {'T':>2} {'n_min(+1) = 2^(11T+1)-17':>26} {'n_min(-1)':>11} {'Growth (2187/2048)^T':>22}")
    print("  " + "-" * 66)

    for T in range(1, 4):
        n_plus = (1 << (11 * T + 1)) - 17
        assert verify_pattern_prefix(n_plus, w2, T, 1), f"W_2^{T} failed at n={n_plus}"
        n_too_small = (1 << (11 * T)) - 17
        assert not verify_pattern_prefix(n_too_small, w2, T, 1)
        assert verify_pattern_prefix(17, w2, T, -1), f"W_2^{T} failed at n=17 under c=-1"
        print(f"  {T:2d} {n_plus:26d} {17:11d} {(2187.0 / 2048.0) ** T:22.4f}")

    print("\nAssertions passed: repeating any expanding cycle word T times under +1 costs")
    print("O(2^(bT+1)) input bits while the orbit grows only (3^a/2^b)^T, vs O(1) under -1.\n")


# =============================================================================
# CLI Entry Point
# =============================================================================

def main() -> None:
    experiments = {
        "1": exp_1_general_2q_laws,
        "2": exp_2_crt_resonance_double_climb,
        "3": exp_3_sustained_climb_scaling,
        "4": exp_4_periodic_climb_exponential_barrier,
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
