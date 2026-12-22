#!/usr/bin/env python3
"""
Beast A Lab: Deterministic Elimination of L-Circuits (L >= 1)
=============================================================
Proves a self-contained deterministic elimination of positive 3n + 1 2-circuits
(L = 2) using:
  1. Exact L x L odd-integer cyclic matrix:
         3^{k_i} m_i - 2^{k_{i+1} + r_i} m_{i+1} = -c * (2^{r_i} - 1)
  2. Exact ordered height recurrence:
         x_{i+1} + 1 < (x_i + 1)^{log2(3)}  =>  a <= C_L * log2(x_min + 1)
  3. Legendre's CF theorem + Laurent-Mignotte-Nesterenko (1995) lower bound
  4. Barina's verification x_min > 2^68 extending the kill to larger L,
     and diagnosis of the extremal "one-giant-drop r_L" obstruction behind C_L.

Experiments:
  1: Exact L = 2 Cramer matrix scan (a in [2, 60]) & rational 3n + q near-misses
  2: Complete self-contained deterministic proof of no positive L = 2 circuits
  3: Exact L x L matrix verification & C_L + LMN + Barina frontier (L = 1..12)
  4: Diagnosing the "one-giant-drop r_L" extremal obstruction behind C_L

Requirements: Python 3.9+, standard library only.
"""

from decimal import Decimal, getcontext
from fractions import Fraction
import math
import sys
import time
from typing import Dict, List, Optional, Tuple


# =============================================================================
# Core Primitives & Exact Matrix Solver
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


def macro_block_step(n: int, c: int = 1) -> Tuple[int, int, int]:
    """One macro-block: k odd steps until even E, then r = v2(E) halvings to n'."""
    cur = n
    k = 0
    while cur % 2 != 0:
        cur = accelerated_step(cur, c)
        k += 1
    r = v2(cur)
    return k, r, cur >> r


def extract_macro_cycle(
    start_odd: int, c: int
) -> Tuple[List[int], List[Tuple[int, int]], int, int]:
    """Trace an odd cycle under T_c back to start_odd, returning (x_mins, blocks, a, b)."""
    cur = start_odd
    x_mins: List[int] = []
    blocks: List[Tuple[int, int]] = []
    a = 0
    b = 0
    while True:
        k_i, r_i, nxt = macro_block_step(cur, c)
        x_mins.append(cur)
        blocks.append((k_i, r_i))
        a += k_i
        b += k_i + r_i
        cur = nxt
        if cur == start_odd:
            break
        assert len(x_mins) < 1000, f"Cycle did not close from {start_odd}, c={c}"
    return x_mins, blocks, a, b


def upper_cf_convergents_log2_3(max_a: int) -> List[Tuple[int, int, int, Decimal]]:
    """
    Compute all odd-index upper CF convergents (m, a_m, b_m, delta_m) of log2(3)
    with 2^{b_m} > 3^{a_m} until a_m > max_a, using 100-digit Decimal precision.
    """
    getcontext().prec = 100
    ln2 = Decimal(2).ln()
    ln3 = Decimal(3).ln()
    rem = ln3 / ln2

    p_prev2, p_prev1 = 0, 1
    q_prev2, q_prev1 = 1, 0
    out: List[Tuple[int, int, int, Decimal]] = []

    for m in range(120):
        cf_a = int(rem)
        p_m = cf_a * p_prev1 + p_prev2
        q_m = cf_a * q_prev1 + q_prev2
        p_prev2, p_prev1 = p_prev1, p_m
        q_prev2, q_prev1 = q_prev1, q_m

        if m % 2 == 1:
            delta = Decimal(p_m) * ln2 - Decimal(q_m) * ln3
            assert delta > 0
            out.append((m, q_m, p_m, delta))
            if q_m > max_a:
                break

        frac = rem - cf_a
        if frac == 0:
            break
        rem = Decimal(1) / frac

    return out


def lmn_lower_log_delta(a: int, b: int) -> float:
    """
    Conservative Laurent-Mignotte-Nesterenko (1995, Cor. 2) lower bound on
    ln |b * ln(2) - a * ln(3)|.
    """
    h_val = max(math.log(b / math.log(3.0) + a) + 0.14, 21.0)
    return -25.2 * (h_val ** 2) * math.log(3.0)


def solve_l_circuit_m(blocks: List[Tuple[int, int]], c: int) -> List[Fraction]:
    """
    Solve the exact L x L cyclic linear system in Fraction arithmetic:
        3^{k_i} m_i - 2^{k_{i+1} + r_i} m_{i+1} = -c * (2^{r_i} - 1)   (mod L)
    """
    num_l = len(blocks)
    a_coeffs = [3 ** k_i for k_i, _ in blocks]
    b_coeffs = [1 << (blocks[(i + 1) % num_l][0] + blocks[i][1]) for i in range(num_l)]
    rhs_vals = [-c * ((1 << r_i) - 1) for _, r_i in blocks]

    # Express m_i = alpha_i * m_0 + beta_i around the cycle
    alpha = Fraction(1, 1)
    beta = Fraction(0, 1)
    alphas: List[Fraction] = [alpha]
    betas: List[Fraction] = [beta]

    for i in range(num_l):
        alpha = (a_coeffs[i] * alpha) / b_coeffs[i]
        beta = (a_coeffs[i] * beta - rhs_vals[i]) / b_coeffs[i]
        if i < num_l - 1:
            alphas.append(alpha)
            betas.append(beta)

    # Closing at i = num_l - 1 gives m_0 = alpha * m_0 + beta
    assert alpha != 1, "Singular cycle matrix (2^b == 3^a)"
    m0 = beta / (1 - alpha)
    m_vals = [alphas[i] * m0 + betas[i] for i in range(num_l)]

    for i in range(num_l):
        nxt_i = (i + 1) % num_l
        lhs = a_coeffs[i] * m_vals[i] - b_coeffs[i] * m_vals[nxt_i]
        assert lhs == rhs_vals[i], f"Matrix row {i} mismatch: {lhs} != {rhs_vals[i]}"

    return m_vals


# =============================================================================
# Experiment 1: Exact L = 2 Cramer Matrix Scan & Rational 3n + q Near-Misses
# =============================================================================

def cramer_l2(k1: int, r1: int, k2: int, r2: int) -> Tuple[int, int, int]:
    """Return exact (M_1, M_2, D) for an L=2 circuit."""
    a = k1 + k2
    b = a + r1 + r2
    m1_num = (3 ** k2) * ((1 << r1) - 1) + (1 << (k2 + r1)) * ((1 << r2) - 1)
    m2_num = (3 ** k1) * ((1 << r2) - 1) + (1 << (k1 + r2)) * ((1 << r1) - 1)
    denom = (1 << b) - (3 ** a)
    return m1_num, m2_num, denom


def exp_1_l2_cramer_scan() -> None:
    """
    Exhaustively scan all primitive 2-circuits with a in [2, 60] via the exact
    Cramer matrix for c = +1 and c = -1, and collect closest 3n + q near-misses.
    """
    print("=" * 84)
    print("Experiment 1: Exact L = 2 Cramer Matrix Scan (a in [2, 60]) & 3n+q Near-Misses")
    print("=" * 84)

    # Self-test on T_{-1}'s 17-cycle [(4, 1), (3, 3)]
    m1_num, m2_num, d_17 = cramer_l2(4, 1, 3, 3)
    assert d_17 == -139
    m1_val = Fraction(-m1_num, d_17)
    m2_val = Fraction(-m2_num, d_17)
    assert m1_val == 1 and m2_val == 5
    assert int(m1_val) * (1 << 4) - (-1) == 17
    assert int(m2_val) * (1 << 3) - (-1) == 41

    log2_3 = math.log(3.0) / math.log(2.0)
    plus_int_cycles: List[Tuple[int, int, int, int, int, int]] = []
    minus_int_cycles: List[Tuple[int, int, int, int, int, int]] = []
    near_misses: List[Tuple[int, int, int, int, int, int, int, int]] = []

    for a in range(2, 61):
        b_floor = int(a * log2_3)
        while (1 << b_floor) > (3 ** a):
            b_floor -= 1
        while (1 << (b_floor + 1)) <= (3 ** a):
            b_floor += 1

        for k1 in range(1, a // 2 + 1):
            k2 = a - k1

            # c = +1 requires 2^b > 3^a; test b_floor + 1 and b_floor + 2
            for b in (b_floor + 1, b_floor + 2):
                s_r = b - a
                if s_r < 2:
                    continue
                for r1 in range(1, s_r):
                    r2 = s_r - r1
                    m1_n, m2_n, denom = cramer_l2(k1, r1, k2, r2)
                    assert denom > 0
                    f1 = Fraction(m1_n, denom)
                    f2 = Fraction(m2_n, denom)
                    x1 = f1 * (1 << k1) - 1
                    x2 = f2 * (1 << k2) - 1
                    if x1 == x2:
                        continue  # Degenerate 1-circuit repeat

                    if f1.denominator == 1 and f2.denominator == 1:
                        plus_int_cycles.append((a, b, k1, r1, int(x1), int(x2)))
                    elif f1.denominator == f2.denominator and f1.denominator > 1:
                        q_eff = f1.denominator
                        if q_eff % 2 == 1 and f1.numerator % 2 == 1 and f2.numerator % 2 == 1:
                            near_misses.append((q_eff, a, b, k1, r1, r2, int(x1 * q_eff), int(x2 * q_eff)))

            # c = -1 requires 2^b < 3^a; check b_floor
            b_neg = b_floor
            s_r_neg = b_neg - a
            if s_r_neg >= 2:
                for r1 in range(1, s_r_neg):
                    r2 = s_r_neg - r1
                    m1_n, m2_n, denom = cramer_l2(k1, r1, k2, r2)
                    assert denom < 0
                    f1 = Fraction(-m1_n, denom)
                    f2 = Fraction(-m2_n, denom)
                    x1 = f1 * (1 << k1) + 1
                    x2 = f2 * (1 << k2) + 1
                    if x1 == x2:
                        continue
                    if f1.denominator == 1 and f2.denominator == 1:
                        minus_int_cycles.append((a, b_neg, k1, r1, int(x1), int(x2)))

    assert len(plus_int_cycles) == 0, f"Unexpected c=+1 2-circuit: {plus_int_cycles}"
    assert len(minus_int_cycles) == 1 and set(minus_int_cycles[0][4:]) == {17, 41}, (
        f"Expected only {{17,41}} for c=-1 2-circuits in a<=60, got {minus_int_cycles}"
    )

    _, b_m, k1_m, r1_m, xm1, xm2 = minus_int_cycles[0]
    k2_m = 7 - k1_m
    r2_m = b_m - 7 - r1_m
    print("Verified exact Cramer scan over a in [2, 60]:")
    print("  c = +1 integer 2-circuits: 0")
    print(f"  c = -1 integer 2-circuits: 1  -> a=7, b={b_m}, "
          f"blocks=[({k1_m},{r1_m}),({k2_m},{r2_m})], x=({xm1}, {xm2})")

    near_misses.sort(key=lambda t: (t[0], t[1]))
    print("\nTop 5 smallest-q rational near-misses (genuine 2-circuits of 3n + q):")
    print(f"  {'q':>5} {'(a, b)':>9} {'Blocks':>18} {'3n+q x_mins':>16}")
    print("  " + "-" * 54)
    for q_eff, a, b, k1, r1, r2, x1_q, x2_q in near_misses[:5]:
        k2 = a - k1
        blk_str = f"[({k1},{r1}),({k2},{r2})]"
        print(f"  {q_eff:5d} ({a:2d},{b:2d}) {blk_str:>18} ({x1_q:5d}, {x2_q:5d})")

    print()


# =============================================================================
# Experiment 2: Complete Self-Contained Deterministic L = 2 Proof
# =============================================================================

def l_circuit_thresholds(num_l: int) -> Tuple[float, int, int]:
    """
    For a given L >= 1, compute:
      - C_L = ((log2(3))^L - 1) / (log2(3) - 1)
      - a_leg: smallest a >= 2 where 2 * a * L < ln(2) * (2^{a / C_L} - 1)
      - a_lmn: smallest a >= max(a_leg, 2) where
               ln(2^{a / C_L} - 1) - ln(L) > -lmn_lower_log_delta(a, ceil(a*log2(3)))
    """
    log2_3 = math.log(3.0) / math.log(2.0)
    ln2 = math.log(2.0)
    c_l = ((log2_3 ** num_l) - 1.0) / (log2_3 - 1.0)

    a_leg = 2
    while True:
        rhs = ln2 * (math.pow(2.0, a_leg / c_l) - 1.0) if (a_leg / c_l) < 900 else float("inf")
        if 2.0 * a_leg * num_l < rhs:
            break
        a_leg += 1

    # Binary search for a_lmn since LHS grows linearly in a while RHS grows as (ln a)^2
    lo = max(a_leg, 2)
    hi = lo + 1000
    while True:
        b_hi = math.ceil(hi * log2_3)
        lhs_hi = (hi / c_l) * ln2 - math.log(num_l)
        rhs_hi = -lmn_lower_log_delta(hi, b_hi)
        if lhs_hi > rhs_hi and hi > a_leg:
            break
        hi *= 2

    while lo < hi:
        mid = (lo + hi) // 2
        b_mid = math.ceil(mid * log2_3)
        # Exact log(2^(mid/c_l) - 1)
        if (mid / c_l) > 60:
            log_xmin_lb = (mid / c_l) * ln2
        else:
            val = math.pow(2.0, mid / c_l) - 1.0
            log_xmin_lb = math.log(val) if val > 0 else -1e9
        lhs = log_xmin_lb - math.log(num_l)
        rhs = -lmn_lower_log_delta(mid, b_mid)
        if lhs > rhs:
            hi = mid
        else:
            lo = mid + 1

    return c_l, a_leg, lo


def exp_2_self_contained_l2_proof() -> None:
    """
    Execute the complete self-contained deterministic proof of no positive L = 2
    cycles: exhaustive scan (a <= 60) + Legendre + LMN cutoff + CF convergent check.
    """
    print("=" * 84)
    print("Experiment 2: Complete Self-Contained Deterministic Proof for L = 2")
    print("=" * 84)

    c_2, a_leg, a_lmn = l_circuit_thresholds(2)
    assert a_leg <= 25 < 60, f"Expected a_leg <= 25, got {a_leg}"

    convergents = upper_cf_convergents_log2_3(a_lmn)
    in_window = [item for item in convergents if a_leg <= item[1] <= a_lmn]

    print(f"Ordered height constant C_2 = 1 + log2(3) = {c_2:.6f}")
    print(f"Legendre threshold a_Leg = {a_leg}  (< 60, so Exp 1 covers [2, {a_leg - 1}] exhaustively)")
    print(f"LMN upper cutoff   a_LMN = {a_lmn:,}")
    print(f"Upper CF convergents in [a_Leg, a_LMN] = [{a_leg}, {a_lmn:,}]: {len(in_window)}\n")

    print(f"  {'m':>3} {'a_m':>10} {'b_m':>10} {'delta_m (actual)':>18} "
          f"{'max_delta = 2/(2^(a/C2)-1)':>28} {'Status':>12}")
    print("  " + "-" * 86)

    for m, a_m, b_m, delta_m in in_window:
        max_delta = Decimal(2) / (Decimal(2) ** (Decimal(a_m) / Decimal(str(c_2))) - Decimal(1))
        assert delta_m > max_delta, f"Convergent m={m} survived L=2 sandwich!"
        print(f"  {m:3d} {a_m:10d} {b_m:10d} {float(delta_m):18.3e} "
              f"{float(max_delta):28.3e} {'KILLED':>12}")

    print("\nQ.E.D. (computer-verified): No positive integer 2-circuit exists for 3n + 1.\n")


# =============================================================================
# Experiment 3: General L x L Matrix & C_L + LMN + Barina Frontier (L = 1..12)
# =============================================================================

def exp_3_general_l_matrix_and_frontier() -> None:
    """
    Verify solve_l_circuit_m across all 8 known cycles and map the exact reach of
    the (C_L + LMN + Barina x_min > 2^68) bound across L = 1..12.
    """
    print("=" * 84)
    print("Experiment 3: Exact L x L Matrix Check & C_L + LMN + Barina Frontier (L = 1..12)")
    print("=" * 84)

    test_cycles = [
        (1, 1), (-1, 5), (-1, 17),
        (5, 1), (5, 19), (5, 23), (5, 187), (5, 347),
    ]
    for c_val, start_n in test_cycles:
        x_mins, blocks, _, _ = extract_macro_cycle(start_n, c_val)
        m_sols = solve_l_circuit_m(blocks, c_val)
        for x_i, (k_i, _), m_i in zip(x_mins, blocks, m_sols):
            assert m_i.denominator == 1
            assert int(m_i) == (x_i + c_val) >> k_i

    print(f"Verified exact L x L cyclic matrix solver on all {len(test_cycles)} cycles (L = 1, 2, 6, 7).\n")

    convergents = upper_cf_convergents_log2_3(10 ** 22)
    barina_x = Decimal(1 << 68)

    print(f"  {'L':>3} {'C_L':>9} {'a_Leg':>7} {'a_LMN':>11} {'a_Barina':>24} {'PureSurv':>9} {'BarinaKill?':>12}")
    print("  " + "-" * 83)

    for num_l in (1, 2, 3, 4, 5, 6, 7, 8, 10, 12):
        c_l, a_leg, a_lmn = l_circuit_thresholds(num_l)
        target_delta = Decimal(num_l) / barina_x
        barina_hit = next((item for item in convergents if item[3] < target_delta), None)
        assert barina_hit is not None
        a_barina = barina_hit[1]

        # Count pure survivors (without Barina) in [a_leg, a_lmn]
        pure_surv = 0
        for _, a_m, _, delta_m in convergents:
            if a_m < a_leg:
                continue
            if a_m > a_lmn:
                break
            exp_val = a_m / c_l
            if exp_val < 200:
                max_d = Decimal(num_l) / (Decimal(2) ** Decimal(str(exp_val)) - Decimal(1))
                if delta_m < max_d:
                    pure_surv += 1

        barina_kill = "YES (1-shot)" if a_barina > a_lmn else "no"
        print(f"  {num_l:3d} {c_l:9.2f} {a_leg:7d} {a_lmn:11,d} {a_barina:24,d} "
              f"{pure_surv:9d} {barina_kill:>12}")

    print("\nNote: Because a_Barina > a_LMN for ALL L <= 12, Barina's x_min > 2^68 + C_L + LMN")
    print("eliminates every L-circuit up to L = 12 in one stroke without small-a scans.\n")


# =============================================================================
# Experiment 4: Diagnosing the "One-Giant-Drop r_L" Obstruction Behind C_L
# =============================================================================

def exp_4_extremal_drop_obstruction() -> None:
    """
    Diagnose why C_L grows exponentially as (log2(3))^L: compare C_L against
    realized ratios a / log2(x_min + 1) and balanced-drop regimes.
    """
    print("=" * 84)
    print("Experiment 4: Diagnosing the 'One-Giant-Drop r_L' Obstruction Behind C_L")
    print("=" * 84)

    log2_3 = math.log(3.0) / math.log(2.0)

    print("\nExtremal saturation vs balanced-drop bound (where each r_i >= 0.5*(log2(3)-1)*k_i):")
    print(f"  {'L':>3} {'C_L (worst-case r_L only)':>26} {'C_L_bal (half-balanced drops)':>30} "
          f"{'Linear L * 1.71':>17}")
    print("  " + "-" * 80)

    # Under balanced drop r_i >= 0.5*(log2(3)-1)*k_i, each step scales log2(x_i+1) by ~1.292 instead of 1.585
    rho_bal = 1.0 + 0.5 * (log2_3 - 1.0)
    for num_l in (2, 3, 4, 5, 6, 8, 10):
        c_l = ((log2_3 ** num_l) - 1.0) / (log2_3 - 1.0)
        c_bal = ((rho_bal ** num_l) - 1.0) / (rho_bal - 1.0)
        c_lin = num_l / (log2_3 - 1.0)
        print(f"  {num_l:3d} {c_l:26.2f} {c_bal:30.2f} {c_lin:17.2f}")

    print("\nRealized a / log2(x_min + 1) on actual cycles vs worst-case C_L:")
    print(f"  {'Cycle':<18} {'L':>2} {'a':>3} {'x_min':>6} {'a/log2(x_min+1)':>17} {'C_L':>10} {'Drops r_i':>24}")
    print("  " + "-" * 84)

    for c_val, start_n, label in [
        (1, 1, "T_+1 1-cycle"),
        (-1, 5, "T_-1 5-cycle"),
        (-1, 17, "T_-1 17-cycle"),
        (5, 19, "T_+5 19-cycle"),
        (5, 23, "T_+5 23-cycle"),
        (5, 187, "T_+5 187-cycle"),
        (5, 347, "T_+5 347-cycle"),
    ]:
        x_mins, blocks, a, _ = extract_macro_cycle(start_n, c_val)
        x_min = min(x_mins)
        num_l = len(blocks)
        c_l = ((log2_3 ** num_l) - 1.0) / (log2_3 - 1.0)
        ratio = a / math.log2(x_min + 1)
        r_list = [r_i for _, r_i in blocks]
        r_str = str(r_list) if len(r_list) <= 6 else f"{r_list[:5]}..."
        print(f"  {label:<18} {num_l:2d} {a:3d} {x_min:6d} {ratio:17.2f} {c_l:10.2f} {r_str:>24}")

    print("\nDiagnosis: C_L explodes like (log2(3))^L solely because the recurrence allows")
    print("r_1 = ... = r_{L-1} = 1 while dumping all halvings into one giant r_L at the end.\n")


# =============================================================================
# CLI Entry Point
# =============================================================================

def main() -> None:
    experiments = {
        "1": exp_1_l2_cramer_scan,
        "2": exp_2_self_contained_l2_proof,
        "3": exp_3_general_l_matrix_and_frontier,
        "4": exp_4_extremal_drop_obstruction,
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
