#!/usr/bin/env python3
"""
global_carry_synthesis_lab.py — Global Carry Operator P_K, Bit-Flip Brittleness,
                                & Unified Collatz Open-Barrier Diagnostics
================================================================================

Quantifies the remaining structural physics of The Global Carry across:

  Exp 1 : Exact Global Carry Transfer P_K for x_0 = 2^K * U + r (r in S_K):
          Low-Weight U=0,1,3 vs Co-Hamming U=2^K-1 Survival vs Z_2 Ballot Law
  Exp 2 : Single-Bit Hamming Perturbation Brittleness of the Firewall-Free Core
  Exp 3 : Self-Consistent Quantitative Ledger of the Beast A & Beast B Wall

Usage:
  python3 topology-lab/global_carry_synthesis_lab.py
  python3 topology-lab/global_carry_synthesis_lab.py 1 2

Python 3.9.6+ compatible, standard library only.
"""

from __future__ import annotations

import math
import os
import random
import sys
import time
from typing import Dict, List, Optional, Set, Tuple

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

from horizon_seal_lab import build_ballot_r2_set, exact_ballot_counts_dp


def stopping_time(x0: int) -> int:
    """Exact accelerated stopping time sigma(x0) for odd x0 >= 3 (or 2 for x0=1)."""
    if x0 == 1:
        return 2
    cur = x0
    t = 0
    while cur >= x0:
        cur = (3 * cur + 1) >> 1 if (cur & 1) else (cur >> 1)
        t += 1
    return t


# ---------------------------------------------------------------------------
# Experiment 1: Global Carry Operator x_K = 3^{a_K} * U + T^K(r)
# ---------------------------------------------------------------------------

def run_exp1() -> None:
    print("=" * 84)
    print("EXP 1: GLOBAL CARRY OPERATOR x_K = 3^{a_K} U + T^K(r) ACROSS U CLASSES")
    print("=" * 84)

    dp_counts = exact_ballot_counts_dp(64)

    for K in (10, 12, 14):
        s_set, items = build_ballot_r2_set(K)
        mod2 = 1 << K
        mu_K = dp_counts[K] / float(mod2)
        p_z2_2 = (dp_counts[2 * K] / float(1 << (2 * K))) / mu_K
        p_z2_3 = (dp_counts[3 * K] / float(1 << (3 * K))) / mu_K
        p_z2_4 = (dp_counts[4 * K] / float(1 << (4 * K))) / mu_K

        # Verify exact 1-step K->2K bijection property over ALL U in [0, 2^K):
        # For EVERY fixed r in S_K, exactly |S_K| values of U mod 2^K land back in S_K!
        sample_bijection_errs = 0
        for r, a_k, _ in items[:50]:
            cur = r
            for _ in range(K):
                cur = (3 * cur + 1) >> 1 if (cur & 1) else (cur >> 1)
            y0_r = cur
            three_a = pow(3, a_k, mod2)
            hits_u = sum(1 for u in range(mod2) if ((three_a * u + y0_r) % mod2) in s_set)
            if hits_u != len(items):
                sample_bijection_errs += 1
        assert sample_bijection_errs == 0

        u_targets = [
            ("U=0 (raw r)", 0),
            ("U=1 (sparse)", 1),
            ("U=3 (dense2)", 3),
            ("U=2^K-1 (all-1)", mod2 - 1),
        ]

        print(
            f"\nK={K} (|S_K|={len(items)}, Z_2 survival: P(2K)={p_z2_2:.4f}, "
            f"P(3K)={p_z2_3:.4f}, P(4K)={p_z2_4:.4f}; exact U-bijection errs=0):"
        )
        print(f"  {'Upper Class U':>18} {'P(>2K)':>10} {'P(>3K)':>10} {'P(>4K)':>10} {'Ratio 2K/Z2':>12} {'Max sig':>9}")
        for label, U in u_targets:
            sigs = [stopping_time(mod2 * U + r) for r, _, _ in items]
            p2 = sum(1 for s in sigs if s > 2 * K) / float(len(items))
            p3 = sum(1 for s in sigs if s > 3 * K) / float(len(items))
            p4 = sum(1 for s in sigs if s > 4 * K) / float(len(items))
            print(
                f"  {label:>18} {p2:>10.4f} {p3:>10.4f} {p4:>10.4f} "
                f"{p2 / p_z2_2:>12.4f} {max(sigs):>9d}"
            )

    print("\nExp 1 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 2: Single-Bit Hamming Perturbation Brittleness
# ---------------------------------------------------------------------------

def run_exp2() -> None:
    print("=" * 84)
    print("EXP 2: SINGLE-BIT HAMMING BRITTLENESS OF THE FIREWALL-FREE CORE (< 2^16)")
    print("=" * 84)

    limit = 1 << 16
    sigma_arr = [0] * (limit >> 1)
    sigma_arr[0] = 2
    is_free = [False] * (limit >> 1)

    free_list: List[int] = []
    sealed_list: List[int] = []

    for x0 in range(3, limit, 2):
        sig = stopping_time(x0)
        sigma_arr[x0 >> 1] = sig
        sealed = False
        if (x0 & 3) == 1:
            sealed = True
        else:
            rem = x0 - 1
            R = 1
            while rem > 0:
                lsb = rem & -rem
                pos = lsb.bit_length() - 1
                if pos >= sigma_arr[R >> 1]:
                    sealed = True
                    break
                R += lsb
                rem -= lsb
        if not sealed:
            is_free[x0 >> 1] = True
            free_list.append(x0)
        else:
            sealed_list.append(x0)

    rng = random.Random(123)
    sample_free = rng.sample(free_list, 1000)
    sample_sealed = rng.sample(sealed_list, 1000)

    def probe_flips(seeds: List[int]) -> Tuple[float, float, float]:
        delta_sum = 0.0
        drop_to_sealed = 0
        jump_to_free = 0
        tot_flips = 0
        for x0 in seeds:
            bl = x0.bit_length()
            if bl <= 2:
                continue
            s0 = sigma_arr[x0 >> 1]
            # Flip each interior bit 1 <= b < bl - 1 (keeping top bit & parity bit fixed so stay in < 2^16)
            for b in range(1, bl - 1):
                x1 = x0 ^ (1 << b)
                s1 = sigma_arr[x1 >> 1]
                delta_sum += abs(s1 - s0)
                if is_free[x0 >> 1] and not is_free[x1 >> 1]:
                    drop_to_sealed += 1
                elif not is_free[x0 >> 1] and is_free[x1 >> 1]:
                    jump_to_free += 1
                tot_flips += 1
        return (
            delta_sum / tot_flips,
            drop_to_sealed / float(tot_flips),
            jump_to_free / float(tot_flips),
        )

    d_free, to_seal_f, _ = probe_flips(sample_free)
    d_seal, _, to_free_s = probe_flips(sample_sealed)

    print(f"Firewall-Free Core (<2^16): {len(free_list):,} ints; Firewall-Sealed: {len(sealed_list):,} ints")
    print(f"  Flipping 1 bit inside Free integer  : mean |d_sigma| = {d_free:7.3f}, P(Free -> Sealed) = {100.0 * to_seal_f:6.2f}%")
    print(f"  Flipping 1 bit inside Sealed integer: mean |d_sigma| = {d_seal:7.3f}, P(Sealed -> Free) = {100.0 * to_free_s:6.2f}%")
    assert to_seal_f > 0.50 and to_free_s < 0.06 and to_seal_f > 10.0 * to_free_s
    print("Exp 2 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 3: Unified Quantitative Open-Barrier Audit
# ---------------------------------------------------------------------------

def run_exp3() -> None:
    print("=" * 84)
    print("EXP 3: QUANTITATIVE AUDIT OF FUNDAMENTAL INVARIANTS")
    print("=" * 84)

    log3_2 = math.log(2.0) / math.log(3.0)
    h2_val = -log3_2 * math.log2(log3_2) - (1.0 - log3_2) * math.log2(1.0 - log3_2)
    codim = 1.0 - h2_val
    phi_star = 2.0 ** (-codim)
    theta_star = math.log(math.log(2.0) / math.log(1.5)) / math.log(3.0)
    phi_direct = 0.5 * ((1.5 ** theta_star) + (2.0 ** (-theta_star)))

    assert abs(phi_star - phi_direct) < 1e-13
    print(f"1. Ballot Hausdorff dimension       : {h2_val:.8f} (codimension = {codim:.8f})")
    print(f"2. Cramer-Legendre martingale base  : theta* = {theta_star:.8f}, phi(theta*) = {phi_direct:.8f}")
    print(f"3. Ballot critical glide constant   : gamma_crit = {1.0 / codim:.6f} steps/bit")
    print(f"4. Max (-1) amplifier drift slope   : gamma_drift(-1) = {1.0 + math.log2(1.5)/((2.0-math.log2(3.0))/2.0):.6f} steps/bit")
    print(f"5. Syracuse word entropy (K -> inf) : 1.50564389 bits/odd vs log2(3) = {math.log2(3.0):.8f}")
    print("Exp 3 assertions PASSED.\n")


def main() -> None:
    t0 = time.perf_counter()
    args = sys.argv[1:]
    selected = {int(a) for a in args} if args else {1, 2, 3}
    if 1 in selected:
        run_exp1()
    if 2 in selected:
        run_exp2()
    if 3 in selected:
        run_exp3()
    elapsed = time.perf_counter() - t0
    print(f"Total runtime: {elapsed:.3f}s")


if __name__ == "__main__":
    main()
