#!/usr/bin/env python3
"""
2-Adic Entropy Tangent & Directional +1 Bias Lab
================================================
Tests the information-theoretic & 2-adic entropy tangent barrier:
    max_alpha [ (alpha * log2(q) - 1) - (1 - H_2(alpha)) ] = log2((q + 1) / 4)

which vanishes uniquely at q = 3, alpha* = 3/4 (giving gamma_cap = 2.0),
probes whether Q_b^{-1}(p; +1) has a directional repulsion bias relative to -1
on expanding parity words, and dissects the exact macro-block ascent & crash
of record climbers n = 159487 and n = 27.

Experiments:
  1: Exact 2-adic entropy tangent identity & record-climber overlay
  2: Directional +1 vs -1 bias test in Q_b^{-1}(p; c) on expanding words
  3: Full macro-block ascent & crash anatomy of n = 159487 and n = 27
  4: Observed vs theta = 1 climber counts across dyadic shells (b = 8..18)

Requirements: Python 3.9+, standard library only.
"""

import itertools
import math
import sys
import time
from typing import Dict, List, Optional, Tuple


# =============================================================================
# Core Primitives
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


def binary_entropy(alpha: float) -> float:
    """Binary Shannon entropy H_2(alpha) in bits."""
    if alpha <= 0.0 or alpha >= 1.0:
        return 0.0
    return -alpha * math.log2(alpha) - (1.0 - alpha) * math.log2(1.0 - alpha)


def parity_vector(x: int, k: int, c: int = 1) -> Tuple[int, ...]:
    """Compute k-step parity vector Q_k(x; c) in {0, 1}^k."""
    cur = x % (1 << k)
    bits: List[int] = []
    for _ in range(k):
        bits.append(cur & 1)
        cur = accelerated_step(cur, c)
    return tuple(bits)


def inverse_parity_from_ones(ones: Tuple[int, ...], b: int, c: int = 1) -> int:
    """
    Compute Q_b^{-1}(p; c) mod 2^b directly from sorted 1-positions `ones` in [0, b).
    """
    a = len(ones)
    mod = 1 << b
    num = 0
    for j, d_j in enumerate(ones):
        num += (1 << d_j) * (3 ** (a - 1 - j))
    inv_3a = pow(3 ** a, -1, mod)
    return (-c * num * inv_3a) % mod


def compute_peaks_up_to(limit: int, c: int, max_steps: int = 5000) -> Dict[int, int]:
    """Memoized exact peak excursion mu_c(n) for all odd integers in [1, limit)."""
    if c == 1:
        peak_cache: Dict[int, int] = {1: 2, 2: 2}
    elif c == -1:
        peak_cache = {1: 1, 5: 10, 7: 10, 10: 10}
        for e in (17, 25, 37, 55, 82, 41, 61, 91, 136, 68, 34):
            peak_cache[e] = 136
    else:
        raise ValueError(f"Unsupported c={c}; expected +1 or -1")

    for n in range(3, limit, 2):
        if n in peak_cache:
            continue
        path: List[int] = []
        cur = n
        steps = 0
        while cur not in peak_cache:
            if steps >= max_steps:
                raise RuntimeError(f"Exceeded max_steps={max_steps} at n={n}, c={c}")
            path.append(cur)
            cur = accelerated_step(cur, c)
            steps += 1
        running = peak_cache[cur]
        for node in reversed(path):
            if node > running:
                running = node
            peak_cache[node] = running

    return peak_cache


# =============================================================================
# Experiment 1: Exact 2-Adic Entropy Tangent Identity & Record-Climber Overlay
# =============================================================================

def climb_peak_details(n: int) -> Tuple[int, int, int]:
    """Return (peak, a_peak, b_peak) for odd n under T_{+1}."""
    cur = n
    peak = n
    a_peak = 0
    b_peak = 0
    a_now = 0
    b_now = 0
    for _ in range(5000):
        if cur == 1:
            break
        if cur % 2 == 1:
            a_now += 1
        cur = accelerated_step(cur, 1)
        b_now += 1
        if cur > peak:
            peak = cur
            a_peak = a_now
            b_peak = b_now
    return peak, a_peak, b_peak


def exp_1_entropy_tangent_law() -> None:
    """
    Verify the exact entropy tangent identity max_alpha[(alpha*log2(q)-1)-(1-H_2(alpha))]
    = log2((q+1)/4) across q in {3, 5, 7} and overlay actual record climbers.
    """
    print("=" * 80)
    print("Experiment 1: 2-Adic Entropy Tangent Identity & Record-Climber Overlay")
    print("=" * 80)

    for q in (3, 5, 7):
        alpha_star = q / (q + 1.0)
        lhs = (alpha_star * math.log2(q) - 1.0) - (1.0 - binary_entropy(alpha_star))
        rhs = math.log2((q + 1.0) / 4.0)
        assert abs(lhs - rhs) < 1e-12, f"Tangent identity failed for q={q}: {lhs} != {rhs}"

    # Verify q=3 tangent globally over 1000 points in (log_3(2), 1]
    a_crit = math.log(2.0) / math.log(3.0)
    for i in range(1, 1001):
        alpha = a_crit + (1.0 - a_crit) * (i / 1000.0)
        gap = (alpha * math.log2(3.0) - 1.0) - (1.0 - binary_entropy(alpha))
        assert gap <= 1e-12, f"Tangent inequality violated at alpha={alpha}: gap={gap}"

    alpha_3 = 0.75
    burn_3 = 1.0 - binary_entropy(alpha_3)
    gain_3 = alpha_3 * math.log2(3.0) - 1.0
    assert abs(burn_3 - gain_3) < 1e-12
    assert abs((1.0 + gain_3 / burn_3) - 2.0) < 1e-12

    print("Verified exact identity max_alpha[(alpha*log2(q)-1)-(1-H_2(alpha))] = log2((q+1)/4):")
    print(f"  q = 3: alpha* = 0.7500, gap =  0.0000 (tangent!), b_max/B0 = {1/burn_3:.4f}, gamma_cap = 2.0000")
    print(f"  q = 5: alpha* = 0.8333, gap = {math.log2(6/4):+.4f} bits/step (entropy surplus)")
    print(f"  q = 7: alpha* = 0.8750, gap = {math.log2(8/4):+.4f} bits/step (entropy surplus)\n")

    print("Entropy curve for q = 3 across odd-step density alpha = a/b:")
    print(f"  {'alpha':>7} {'gain/step':>11} {'burn/step':>11} {'b_max/B0':>10} {'gamma_cap':>11}")
    print("  " + "-" * 56)
    for alpha in (0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00):
        g_rate = alpha * math.log2(3.0) - 1.0
        b_rate = 1.0 - binary_entropy(alpha)
        b_ratio = 1.0 / b_rate
        g_cap = 1.0 + g_rate / b_rate
        tag = "  <-- tangent" if abs(alpha - 0.75) < 1e-9 else ""
        print(f"  {alpha:7.2f} {g_rate:11.4f} {b_rate:11.4f} {b_ratio:10.3f} {g_cap:11.4f}{tag}")

    print("\nActual record climbers vs entropy cap at their realized alpha_peak:")
    print(f"  {'n':>8} {'B0':>6} {'alpha_pk':>9} {'b_pk/B0':>8} {'b_max/B0':>9} "
          f"{'gamma':>7} {'gamma_cap':>10}")
    print("  " + "-" * 66)
    for n in (27, 703, 77671, 113383, 159487, 65535):
        peak, a_pk, b_pk = climb_peak_details(n)
        b0 = math.log2(n)
        alpha_pk = a_pk / b_pk
        b_rate = 1.0 - binary_entropy(alpha_pk)
        g_rate = alpha_pk * math.log2(3.0) - 1.0
        b_max_r = 1.0 / b_rate
        g_cap = 1.0 + g_rate / b_rate
        gamma = math.log2(peak) / b0
        print(f"  {n:8d} {b0:6.2f} {alpha_pk:9.4f} {b_pk/b0:8.2f} {b_max_r:9.2f} "
              f"{gamma:7.3f} {g_cap:10.3f}")

    print()


# =============================================================================
# Experiment 2: Directional +1 vs -1 Bias in Q_b^{-1}(p; c) on Expanding Words
# =============================================================================

def run_qinv_family(b: int, a_min: int) -> Tuple[int, float, float, int, int, float, int, int]:
    """
    Enumerate all binary words of length b with a >= a_min ones and compute
    Q_b^{-1}(p; +1) vs Q_b^{-1}(p; -1) statistics.
    """
    mod = 1 << b
    half = 1 << (b - 1)
    sqrt_cut = int(math.isqrt(mod))  # 2^(b/2) for even b

    sum_pos_plus = 0.0
    bottom_plus = 0
    small_plus = 0
    small_minus = 0
    min_plus = mod
    min_minus = mod
    count = 0

    for a in range(a_min, b + 1):
        for ones in itertools.combinations(range(b), a):
            xp = inverse_parity_from_ones(ones, b, 1)
            xm = (mod - xp) % mod
            # Quick spot check on first few words
            if count < 5 and b <= 12:
                assert xm == inverse_parity_from_ones(ones, b, -1)
                bits_expected = tuple(1 if idx in ones else 0 for idx in range(b))
                assert parity_vector(xp, b, 1) == bits_expected
                assert parity_vector(xm, b, -1) == bits_expected

            count += 1
            sum_pos_plus += xp / mod
            if xp < half:
                bottom_plus += 1
            if 1 <= xp < sqrt_cut:
                small_plus += 1
            if 1 <= xm < sqrt_cut:
                small_minus += 1
            if xp < min_plus:
                min_plus = xp
            if xm < min_minus:
                min_minus = xm

    exp_unif = count * (sqrt_cut - 1) / mod
    return (
        count,
        sum_pos_plus / count,
        100.0 * bottom_plus / count,
        small_plus,
        small_minus,
        exp_unif,
        min_plus,
        min_minus,
    )


def exp_2_qinv_directional_bias() -> None:
    """
    Test whether Q_b^{-1}(p; +1) exhibits directional repulsion away from small
    positive integers compared to Q_b^{-1}(p; -1) across expanding word sets.
    """
    print("=" * 80)
    print("Experiment 2: Directional +1 vs -1 Bias in Q_b^{-1}(p; c) on Expanding Words")
    print("=" * 80)

    print("\nFamily I: High-density expanding words (a >= ceil(0.75 * b)):")
    print(f"  {'b':>3} {'a_min':>5} {'Words':>7} {'Mean(x+/2^b)':>13} {'BotHalf+':>9} "
          f"{'Small+':>7} {'Small-':>7} {'ExpUnif':>8} {'min+':>7} {'min-':>7}")
    print("  " + "-" * 82)
    for b in (10, 12, 14, 16, 18):
        a_min = math.ceil(0.75 * b)
        cnt, mean_p, bot_p, sm_p, sm_m, exp_u, mn_p, mn_m = run_qinv_family(b, a_min)
        print(f"  {b:3d} {a_min:5d} {cnt:7d} {mean_p:13.4f} {bot_p:8.2f}% "
              f"{sm_p:7d} {sm_m:7d} {exp_u:8.2f} {mn_p:7d} {mn_m:7d}")

    print("\nFamily II: All expanding words (a > b * log_3(2)):")
    print(f"  {'b':>3} {'a_min':>5} {'Words':>7} {'Mean(x+/2^b)':>13} {'BotHalf+':>9} "
          f"{'Small+':>7} {'Small-':>7} {'ExpUnif':>8} {'min+':>7} {'min-':>7}")
    print("  " + "-" * 82)
    log3_2 = math.log(2.0) / math.log(3.0)
    for b in (10, 12, 14, 16):
        a_min = math.floor(b * log3_2) + 1
        cnt, mean_p, bot_p, sm_p, sm_m, exp_u, mn_p, mn_m = run_qinv_family(b, a_min)
        print(f"  {b:3d} {a_min:5d} {cnt:7d} {mean_p:13.4f} {bot_p:8.2f}% "
              f"{sm_p:7d} {sm_m:7d} {exp_u:8.2f} {mn_p:7d} {mn_m:7d}")

    print("\nNote: Mean(x+/2^b) ~ 0.50 and Small+ ~ Small- ~ ExpUnif on full expanding sets,")
    print("showing Q_b^{-1} mixes uniformly over [1, 2^b) except for extreme a ~ b edge words.\n")


# =============================================================================
# Experiment 3: Macro-Block Ascent & Crash Dissection of 159487 and 27
# =============================================================================

def dissect_climber(n: int) -> None:
    """Print full macro-block ascent and post-peak crash for odd n under T_{+1}."""
    # First find peak step
    peak, _, b_peak = climb_peak_details(n)
    print(f"\nAnatomy of n = {n}  (B0 = {math.log2(n):.2f} bits, peak = {peak} = {math.log2(peak):.2f} bits, b_peak = {b_peak}):")
    print(f"  {'Blk':>3} {'cur_odd':>12} {'k':>3} {'r':>3} {'E_even':>14} "
          f"{'next_odd':>12} {'log2(E)':>8} {'cum_alpha':>10}")
    print("  " + "-" * 74)

    cur = n
    a_cum = 0
    b_cum = 0
    blk_idx = 0
    post_peak_left: Optional[int] = None

    while True:
        k, r, nxt = macro_block_step(cur, 1)
        m = (cur + 1) >> k
        e_even = m * (3 ** k) - 1
        assert e_even == (nxt << r)
        assert ((1 << r) * nxt + 1) % (3 ** k) == 0

        a_cum += k
        b_cum += k + r
        cum_alpha = a_cum / b_cum

        tag = ""
        if e_even == peak:
            tag = "  <-- PEAK!"
            post_peak_left = 3
        elif post_peak_left is not None:
            post_peak_left -= 1
            tag = "  (crash)" if r >= 3 else ""

        print(f"  {blk_idx:3d} {cur:12d} {k:3d} {r:3d} {e_even:14d} "
              f"{nxt:12d} {math.log2(e_even):8.2f} {cum_alpha:10.4f}{tag}")

        cur = nxt
        blk_idx += 1
        if post_peak_left is not None and post_peak_left <= 0:
            break
        if cur == 1 or blk_idx > 40:
            break


def exp_3_record_climber_anatomy() -> None:
    """Dissect the exact macro-block climb and crash of n = 159487 and n = 27."""
    print("=" * 80)
    print("Experiment 3: Macro-Block Ascent & Crash Anatomy (n = 159487 and n = 27)")
    print("=" * 80)

    dissect_climber(159487)
    dissect_climber(27)
    print()


# =============================================================================
# Experiment 4: Observed vs theta = 1 Climber Counts Across Dyadic Shells
# =============================================================================

def exp_4_shell_climber_counts(
    peaks_plus: Dict[int, int] = None,
    peaks_minus: Dict[int, int] = None,
) -> None:
    """
    Compare observed counts of strong climbers (mu/n >= 2^(0.5*b) and 2^(0.75*b))
    for c = +1 and c = -1 against the theta = 1 tail expectation ~ 1.1 * N_b / K.
    """
    print("=" * 80)
    print("Experiment 4: Dyadic Shell Climber Counts vs theta = 1 Tail (b = 8..18)")
    print("=" * 80)

    limit = 1 << 18
    if peaks_plus is None:
        peaks_plus = compute_peaks_up_to(limit, 1)
    if peaks_minus is None:
        peaks_minus = compute_peaks_up_to(limit, -1)

    print(f"\n  {'b':>3} {'N_shell':>8} | {'mu/n>=2^(b/2) (+1 / -1 / exp)':>30} | "
          f"{'mu/n>=2^(3b/4) (+1 / -1 / exp)':>31}")
    print("  " + "-" * 79)

    for b in (8, 10, 12, 14, 16, 18):
        lo = (1 << (b - 1)) + 1
        hi = 1 << b
        odds = range(lo, hi, 2)
        n_shell = 1 << (b - 2)

        k_half = 2.0 ** (0.5 * b)
        k_three_q = 2.0 ** (0.75 * b)

        c50_p = sum(1 for n in odds if peaks_plus[n] / n >= k_half)
        c50_m = sum(1 for n in odds if peaks_minus[n] / n >= k_half)
        exp50 = 1.1 * n_shell / k_half

        c75_p = sum(1 for n in odds if peaks_plus[n] / n >= k_three_q)
        c75_m = sum(1 for n in odds if peaks_minus[n] / n >= k_three_q)
        exp75 = 1.1 * n_shell / k_three_q

        s50 = f"{c50_p:5d} / {c50_m:5d} / {exp50:7.1f}"
        s75 = f"{c75_p:5d} / {c75_m:5d} / {exp75:7.1f}"
        print(f"  {b:3d} {n_shell:8d} | {s50:>30} | {s75:>31}")

    print()


# =============================================================================
# CLI Entry Point
# =============================================================================

def main() -> None:
    selected = sys.argv[1:] if len(sys.argv) > 1 else ["1", "2", "3", "4"]
    t0 = time.perf_counter()

    peaks_plus: Optional[Dict[int, int]] = None
    peaks_minus: Optional[Dict[int, int]] = None

    for key in selected:
        if key == "1":
            exp_1_entropy_tangent_law()
        elif key == "2":
            exp_2_qinv_directional_bias()
        elif key == "3":
            exp_3_record_climber_anatomy()
        elif key == "4":
            if peaks_plus is None:
                peaks_plus = compute_peaks_up_to(1 << 18, 1)
            if peaks_minus is None:
                peaks_minus = compute_peaks_up_to(1 << 18, -1)
            exp_4_shell_climber_counts(peaks_plus, peaks_minus)
        else:
            print(f"Unknown experiment '{key}'. Choose from 1, 2, 3, 4.")
            sys.exit(1)

    elapsed = time.perf_counter() - t0
    print(f"Completed experiments {selected} in {elapsed:.3f}s.")


if __name__ == "__main__":
    main()
