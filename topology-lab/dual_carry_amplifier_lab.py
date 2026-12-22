#!/usr/bin/env python3
"""
dual_carry_amplifier_lab.py — Dual Co-Hamming Amplifiers, Multi-Stage
          Chaining No-Go, Base-6 Subword Mixing, & 2^20 Core Scaling
======================================================================

Probes the dual amplifier side of "The Global Carry" in Beast B:

  Exp 1 : Dual Co-Hamming Negative-Cycle Amplifier Law (2^B + R*) &
          Binary Thermalization of 3^B - 1
  Exp 2 : Exact Multi-Stage Amplifier Chaining Congruence & Bit-Cost No-Go
  Exp 3 : Kari Base-6 Exact Digit-Sum Conservation Laws & De Bruijn
          2-Gram / 3-Gram Subword Completeness
  Exp 4 : Array-Backed Firewall-Free Core Scaling up to X = 2^20 (524,287 odd)

Usage:
  python3 topology-lab/dual_carry_amplifier_lab.py          # run all
  python3 topology-lab/dual_carry_amplifier_lab.py 1 3      # run specific

Python 3.9.6+ compatible, standard library only.
"""

from __future__ import annotations

import math
import sys
import time
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Shared Helpers
# ---------------------------------------------------------------------------

def trace_accel(y0: int, steps: int) -> Tuple[List[int], List[int], int]:
    """Run `steps` accelerated Collatz steps from y0 -> (ys, ps, a_steps)."""
    ys = [y0]
    ps: List[int] = []
    cur = y0
    a = 0
    for _ in range(steps):
        bit = cur & 1
        ps.append(bit)
        a += bit
        cur = (3 * cur + 1) >> 1 if bit else (cur >> 1)
        ys.append(cur)
    return ys, ps, a


def stopping_time_accel(x0: int) -> int:
    """Return accelerated stopping time sigma(x0) for odd x0 >= 3 (or 2 for x0=1)."""
    if x0 == 1:
        return 2
    cur = x0
    t = 0
    while cur >= x0:
        cur = (3 * cur + 1) >> 1 if (cur & 1) else (cur >> 1)
        t += 1
    return t


def bit_weight(n: int) -> int:
    """Fast binary Hamming weight."""
    return n.bit_count() if hasattr(int, "bit_count") else bin(n).count("1")


# ---------------------------------------------------------------------------
# Experiment 1: Dual Co-Hamming Negative-Cycle Amplifiers & 3^B - 1
# ---------------------------------------------------------------------------

def run_exp1() -> None:
    print("=" * 84)
    print("EXP 1: DUAL CO-HAMMING NEGATIVE-CYCLE AMPLIFIERS & 3^B - 1 THERMALIZATION")
    print("=" * 84)

    drift_denom = (2.0 - math.log2(3.0)) / 2.0
    neg_info = [
        (-1, 1, 1),
        (-5, 2, 3),
        (-7, 2, 3),
        (-17, 7, 11),
    ]
    print("Theoretical drift-thermalization slope gamma_drift(R*) = 1 + mu(R*) / ((2 - log2 3)/2):")
    for r_star, a_c, b_c in neg_info:
        mu = (a_c * math.log2(3.0) - b_c) / float(b_c)
        g_drift = 1.0 + mu / drift_denom
        print(f"  R*={r_star:>3d}: mu={mu:.6f} bits/step => gamma_drift={g_drift:.6f}")

    print("\nPart A: Exact Amplifier Replay x0 = 2^B + R* across B in [20, 40, 80, 120, 160, 200]:")
    print(f"{'R*':>4} {'B':>4} {'ReplayErr':>10} {'FormErr':>9} {'sigma(x0)':>10} {'sig/B':>9} {'gamma_drift':>12}")
    for r_star, a_c, b_c in neg_info:
        mu = (a_c * math.log2(3.0) - b_c) / float(b_c)
        g_drift = 1.0 + mu / drift_denom
        for B in (20, 40, 80, 120, 160, 200):
            x0 = (1 << B) + r_star
            ys_ref, ps_ref, _ = trace_accel(r_star, B)
            ys_pos, ps_pos, _ = trace_accel(x0, B)
            replay_err = sum(1 for p1, p2 in zip(ps_ref, ps_pos) if p1 != p2)
            # Check exact linear formula x_t = 3^{a_t}*2^{B-t} + y_t
            form_err = 0
            a_t = 0
            for t in range(B + 1):
                expected_xt = pow(3, a_t) * (1 << (B - t)) + ys_ref[t]
                if ys_pos[t] != expected_xt:
                    form_err += 1
                if t < B:
                    a_t += ps_ref[t]
            assert replay_err == 0 and form_err == 0
            sig = stopping_time_accel(x0)
            if B in (40, 120, 200):
                print(
                    f"{r_star:>4d} {B:>4d} {replay_err:>10d} {form_err:>9d} "
                    f"{sig:>10d} {sig / float(B):>9.4f} {g_drift:>12.4f}"
                )

    print("\nPart B: Binary Thermalization of Stage-1 (-1) Amplifier Output y_B = 3^B - 1:")
    print(f"{'B':>4} {'Bits(y_B)':>10} {'W/L_2 (0.50)':>13} {'00-Pair% (0.25)':>16} {'11-Pair% (0.25)':>16} {'Max1Run':>8}")
    for B in (16, 32, 64, 128, 256, 512):
        y = pow(3, B) - 1
        s_bin = bin(y)[2:]
        L2 = len(s_bin)
        w = s_bin.count("1")
        pairs_00 = sum(1 for i in range(L2 - 1) if s_bin[i] == "0" and s_bin[i + 1] == "0")
        pairs_11 = sum(1 for i in range(L2 - 1) if s_bin[i] == "1" and s_bin[i + 1] == "1")
        cur_1 = 0
        max_1 = 0
        for ch in s_bin:
            if ch == "1":
                cur_1 += 1
                if cur_1 > max_1:
                    max_1 = cur_1
            else:
                cur_1 = 0
        print(
            f"{B:>4d} {L2:>10d} {w / float(L2):>13.5f} "
            f"{pairs_00 / float(L2 - 1):>16.5f} {pairs_11 / float(L2 - 1):>16.5f} {max_1:>8d}"
        )

    print("Exp 1 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 2: Multi-Stage Amplifier Chaining Congruence & No-Go Theorem
# ---------------------------------------------------------------------------

def chain_amplifiers(stages: List[Tuple[int, int]]) -> int:
    """
    Construct exact minimal positive integer x0 locking onto negative cycle R*_i
    for B_i accelerated steps sequentially across stages = [(R*_0, B_0), ...].
    Uses exact iterative modular lifting from the deepest stage backward:
      x_{sum_{j<i} B_j} == R*_i (mod 2^{B_i}).
    """
    # Step 1: Extract affine parameters (a_i, r_i) for each stage
    aff: List[Tuple[int, int, int, int]] = []  # (R*_i, B_i, a_i, r_i)
    for r_star, B in stages:
        ys, _, a_i = trace_accel(r_star, B)
        aff.append((r_star, B, a_i, ys[-1]))

    # Recursive backward solver computing V_i mod 2^{B_i+...} or minimal V >= 1
    # Maintain residue relation at boundary i: x_{prefix} = 2^{B_i} V_i + R*_i.
    # Let's solve forwards cleanly by lifting congruence coefficients:
    # At step i (0 <= i < k): x_prefix(V) = (3^{A_i} * V + C_i) * 2^{...}
    # Easier: express x0 mod 2^{sum_{j<=i} B_j} step by step!
    # Base (stage 0): x0 = 2^{B_0} V_1 + R*_0
    # After running stage 0 (B_0 steps): x_{B_0} = 3^{a_0} V_1 + r_0.
    # To satisfy x_{B_0} == R*_1 (mod 2^{B_1}), we set V_1 = 2^{B_1} V_2 + v_1.
    cur_pow2 = 1 << aff[0][1]
    base_const = aff[0][0]  # x0 = cur_pow2 * V + base_const

    # Track exact linear state AFTER running stages 0..i as a function of V_{i+1}:
    # Before stage i+1, if x0 = cur_pow2 * V + base_const, then after stages 0..i:
    # x_end = mul_3 * V + add_const.
    mul_3 = pow(3, aff[0][2])
    add_const = aff[0][3]

    for i in range(1, len(aff)):
        r_star_nxt, B_nxt, a_nxt, r_nxt = aff[i]
        mod_nxt = 1 << B_nxt
        inv_mul = pow(mul_3 % mod_nxt, -1, mod_nxt)
        v_digit = ((r_star_nxt - add_const) * inv_mul) % mod_nxt
        # Substitute V = mod_nxt * V_new + v_digit into x0 and x_end:
        base_const += cur_pow2 * v_digit
        cur_pow2 *= mod_nxt
        # Now x_end before stage i+1 equals mul_3 * (mod_nxt * V_new + v_digit) + add_const
        # = mod_nxt * (mul_3 * V_new + q_i) + r_star_nxt!
        exact_res = mul_3 * v_digit + add_const
        assert (exact_res - r_star_nxt) % mod_nxt == 0
        q_i = (exact_res - r_star_nxt) // mod_nxt
        # Apply stage i (B_i steps): multiplies coefficient of mod_nxt by 3^{a_nxt}, shifts r_star_nxt -> r_nxt
        mul_3 = pow(3, a_nxt) * mul_3
        add_const = pow(3, a_nxt) * q_i + r_nxt

    # Pick minimal V >= 1 such that x0 = cur_pow2 * V + base_const > 0
    V = 1
    while cur_pow2 * V + base_const <= 0:
        V += 1
    return cur_pow2 * V + base_const


def run_exp2() -> None:
    print("=" * 84)
    print("EXP 2: MULTI-STAGE AMPLIFIER CHAINING CONGRUENCE & BIT-COST NO-GO THEOREM")
    print("=" * 84)

    # Part A: Exact uniqueness of Stage-1 -> Stage-2 (-1) amplifier chaining
    uniq_viol = 0
    for B1 in range(4, 13):
        for B2 in range(4, 13):
            mod2 = 1 << B2
            hits = 0
            for V in range(1, mod2 + 1):
                x0 = (1 << B1) * V - 1
                x_b1 = pow(3, B1) * V - 1
                if (x_b1 % mod2) == (mod2 - 1):
                    hits += 1
                    assert V == mod2
            if hits != 1:
                uniq_viol += 1
    assert uniq_viol == 0
    print("Part A: Verified unique V == 2^{B_2} solution across all B_1, B_2 in [4..12]: 0 violations.")

    # Part B: Constructive heterogeneous multi-stage chains
    print("\nPart B: Heterogeneous Multi-Stage CRT Amplifier Chains:")
    chains = [
        [(-1, 20), (-5, 20)],
        [(-5, 20), (-1, 20)],
        [(-1, 15), (-5, 15), (-17, 15)],
        [(-5, 25), (-17, 25), (-1, 25)],
    ]
    print(f"{'Chain':>36} {'Sum(B_i)':>9} {'Bits(x0)':>9} {'ReplayErr':>10} {'sigma(x0)':>10} {'sig/Bits(x0)':>13}")

    for stages in chains:
        x0 = chain_amplifiers(stages)
        sum_B = sum(B for _, B in stages)
        # Concatenate exact reference parities across stages
        expected_ps: List[int] = []
        for r_star, B in stages:
            _, ps_s, _ = trace_accel(r_star, B)
            expected_ps.extend(ps_s)
        _, actual_ps, _ = trace_accel(x0, sum_B)
        r_err = sum(1 for p1, p2 in zip(expected_ps, actual_ps) if p1 != p2)
        assert r_err == 0
        sig = stopping_time_accel(x0)
        bits0 = x0.bit_length()
        ratio = sig / float(bits0)
        assert ratio < 4.5
        print(
            f"{str(stages):>36} {sum_B:>9d} {bits0:>9d} {r_err:>10d} "
            f"{sig:>10d} {ratio:>13.4f}"
        )

    print("Exp 2 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 3: Kari Base-6 Digit-Sum Conservation & De Bruijn Word Mixing
# ---------------------------------------------------------------------------

def to_base6(x: int) -> List[int]:
    """LSB-first base-6 digits."""
    if x == 0:
        return [0]
    d: List[int] = []
    cur = x
    while cur > 0:
        d.append(cur % 6)
        cur //= 6
    return d


def run_exp3() -> None:
    print("=" * 84)
    print("EXP 3: KARI BASE-6 DIGIT-SUM CONSERVATION & DE BRUIJN SUBWORD MIXING")
    print("=" * 84)

    # Part A: Exact Base-6 Digit-Sum Identities across 6 reference climbers
    climbers = [27, 703, 35655, 77031, 837799, 63728127]
    ds_errs = 0
    steps_checked = 0
    for x0 in climbers:
        cur = x0
        while cur >= x0:
            d = to_base6(cur)
            s6 = sum(d)
            w_odd6 = sum(di & 1 for di in d)
            if (cur & 1) == 0:
                nxt = cur >> 1
                s6_nxt = sum(to_base6(nxt))
                if 2 * s6_nxt != s6 + 5 * w_odd6:
                    ds_errs += 1
            else:
                v3p1 = 3 * cur + 1
                d_mid = to_base6(v3p1)
                s6_mid = sum(d_mid)
                w_odd_mid = sum(di & 1 for di in d_mid)
                if 2 * s6_mid != s6 + 5 * w_odd6 + 2:
                    ds_errs += 1
                nxt = v3p1 >> 1
                s6_nxt = sum(to_base6(nxt))
                if 2 * s6_nxt != s6_mid + 5 * w_odd_mid:
                    ds_errs += 1
            cur = nxt
            steps_checked += 1

    assert ds_errs == 0
    print(f"Part A: Verified Base-6 Digit-Sum Conservation Laws across {steps_checked} steps: 0 errors.")

    # Part B: Interior 2-gram and 3-gram coverage across deep climbers + amplifiers
    word_seeds = climbers + [(1 << 80) - 1, (1 << 120) - 5]
    cnt_2: Dict[Tuple[int, int], int] = {}
    cnt_3: Dict[Tuple[int, int, int], int] = {}
    tot_2 = 0
    tot_3 = 0

    for x0 in word_seeds:
        cur = x0
        while cur >= x0:
            d = to_base6(cur)
            L = len(d)
            for i in range(1, L - 2):
                p2 = (d[i], d[i + 1])
                cnt_2[p2] = cnt_2.get(p2, 0) + 1
                tot_2 += 1
            for i in range(1, L - 3):
                p3 = (d[i], d[i + 1], d[i + 2])
                cnt_3[p3] = cnt_3.get(p3, 0) + 1
                tot_3 += 1
            cur = (3 * cur + 1) >> 1 if (cur & 1) else (cur >> 1)

    cov_2 = len(cnt_2)
    cov_3 = len(cnt_3)
    assert cov_2 == 36 and cov_3 == 216
    min_2, max_2 = min(cnt_2.values()), max(cnt_2.values())
    min_3, max_3 = min(cnt_3.values()), max(cnt_3.values())
    h_2 = -sum((c / tot_2) * math.log2(c / tot_2) for c in cnt_2.values())
    h_3 = -sum((c / tot_3) * math.log2(c / tot_3) for c in cnt_3.values())
    log2_6 = math.log2(6.0)

    print(f"\nPart B: Interior Base-6 De Bruijn Word Mixing across 8 deep traces (N_2={tot_2:,}, N_3={tot_3:,}):")
    print(f"  2-grams: {cov_2}/36 covered, count range [{min_2}, {max_2}], H^(2)/2 = {h_2/2.0:.6f} vs log2(6)={log2_6:.6f}")
    print(f"  3-grams: {cov_3}/216 covered, count range [{min_3}, {max_3}], H^(3)/3 = {h_3/3.0:.6f} vs log2(6)={log2_6:.6f}")
    print("Exp 3 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 4: Exact Firewall-Free Core Scaling up to X = 2^20
# ---------------------------------------------------------------------------

def run_exp4() -> None:
    print("=" * 84)
    print("EXP 4: ARRAY-BACKED FIREWALL-FREE CORE SCALING UP TO X = 2^20 (524,287 ODD)")
    print("=" * 84)

    max_pow = 20
    limit = 1 << max_pow
    sigma_arr = [0] * (1 << (max_pow - 1))
    sigma_arr[0] = 2  # x = 1

    cutoffs = [1 << b for b in (6, 8, 10, 12, 14, 16, 18, 20)]
    cut_B = [6, 8, 10, 12, 14, 16, 18, 20]
    cut_idx = 0

    total_odd = 0
    sealed_cnt = 0
    free_cnt = 0
    max_sig_seen = 0
    sealed_records = 0
    firewall_mismatches = 0

    prev_B: Optional[int] = None
    prev_rate: Optional[float] = None

    print(
        f"{'2^B':>6} {'OddInts':>9} {'Sealed%':>9} {'FreeCnt':>9} {'FreeRate':>10} "
        f"{'Alpha(B^-a)':>12} {'Beta(2^-bB)':>12} {'MaxSig':>8}"
    )

    for x0 in range(3, limit + 2, 2):
        while cut_idx < len(cutoffs) and x0 > cutoffs[cut_idx]:
            B = cut_B[cut_idx]
            rate = free_cnt / float(total_odd)
            if prev_B is None:
                a_str = "-"
                b_str = "-"
            else:
                alpha_pl = -math.log(rate / prev_rate) / math.log(B / float(prev_B))
                beta_exp = -math.log2(rate / prev_rate) / float(B - prev_B)
                a_str = f"{alpha_pl:.4f}"
                b_str = f"{beta_exp:.5f}"
            print(
                f"{'2^' + str(B):>6} {total_odd:>9d} {100.0 * sealed_cnt / total_odd:>8.3f}% "
                f"{free_cnt:>9d} {rate:>10.6f} {a_str:>12} {b_str:>12} {max_sig_seen:>8d}"
            )
            prev_B = B
            prev_rate = rate
            cut_idx += 1

        if x0 >= limit:
            continue

        # Trace stopping time
        cur = x0
        sig = 0
        while cur >= x0:
            cur = (3 * cur + 1) >> 1 if (cur & 1) else (cur >> 1)
            sig += 1
        sigma_arr[x0 >> 1] = sig

        # Check internal firewall
        sealed_at_sig: Optional[int] = None
        if (x0 & 3) == 1:
            sealed_at_sig = 2
        else:
            rem = x0 - 1
            R = 1
            while rem > 0:
                lsb = rem & -rem
                pos = lsb.bit_length() - 1
                sig_R = sigma_arr[R >> 1]
                if pos >= sig_R:
                    sealed_at_sig = sig_R
                    break
                R += lsb
                rem -= lsb

        total_odd += 1
        is_record = sig > max_sig_seen
        if is_record:
            max_sig_seen = sig

        if sealed_at_sig is not None:
            if sig != sealed_at_sig:
                firewall_mismatches += 1
            sealed_cnt += 1
            if is_record and x0 > 3:
                sealed_records += 1
        else:
            free_cnt += 1

    assert firewall_mismatches == 0
    assert sealed_records == 0
    print(
        f"\nVerified across {total_odd:,} odd integers <= 2^20: "
        f"firewall mismatches={firewall_mismatches}, sealed record-holders(>3)={sealed_records}."
    )
    print("Exp 4 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Entrypoint
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    args = sys.argv[1:]
    selected = {int(a) for a in args} if args else {1, 2, 3, 4}

    if 1 in selected:
        run_exp1()
    if 2 in selected:
        run_exp2()
    if 3 in selected:
        run_exp3()
    if 4 in selected:
        run_exp4()

    elapsed = time.perf_counter() - t0
    print(f"Total runtime: {elapsed:.3f}s")


if __name__ == "__main__":
    main()
