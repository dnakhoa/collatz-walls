#!/usr/bin/env python3
"""
global_carry_lab.py — Attacking "The Global Carry" of Beast B
===============================================================

Explores four exact structural fronts on global binary carry propagation:

  Exp 1 : Exact Global Carry-Firewall Induction Theorem — Universal
          Stopping-Time Ceilings Sigma(w) for ALL Odd Integers of Hamming
          Weight w in {1, 2, 3, 4, 5, 6, 7}, plus 200-Bit Adversarial Tests
  Exp 2 : Exact Binary Carry Conservation Law W(x') = 2W(x) - C(x),
          4-State Markov Carry-Wave Physics (E[run] = 6), & Climber Carries
  Exp 3 : Kari (2012) Zero-Carry Base-6 Cellular Automaton Cross-Check &
          Base-6 Interior Digit Entropy / Length-Drift Kinematics
  Exp 4 : Internal Carry-Firewall Anatomy of [3, 200001] (Firewall-Sealed
          vs. Firewall-Free Core of N^+)

Usage:
  python3 topology-lab/global_carry_lab.py          # run all experiments
  python3 topology-lab/global_carry_lab.py 1 3      # run specific experiments

Python 3.9.6+ compatible, standard library only.
"""

from __future__ import annotations

import math
import random
import sys
import time
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Shared Helpers
# ---------------------------------------------------------------------------

def accel_stopping_times(x0: int) -> Tuple[int, int]:
    """
    Return (sigma(x0), sigma_coeff(x0)) for odd x0 >= 3 under T_acc:
      - sigma(x0) = first t >= 1 with x_t < x0
      - sigma_coeff(x0) = first t >= 1 with 2^t > 3^{a_t}
    For x0 == 1, returns (2, 2).
    """
    if x0 == 1:
        return 2, 2
    x = x0
    a_t = 0
    t = 0
    sig_c: Optional[int] = None
    while x >= x0:
        t += 1
        if x & 1:
            a_t += 1
            x = (3 * x + 1) >> 1
        else:
            x >>= 1
        if sig_c is None and (1 << t) > pow(3, a_t):
            sig_c = t
    assert sig_c is not None
    return t, sig_c


def pearson_corr(xs: List[float], ys: List[float]) -> float:
    """Exact sample Pearson correlation coefficient."""
    n = len(xs)
    if n < 2:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    if dx == 0.0 or dy == 0.0:
        return 0.0
    return num / (dx * dy)


# ---------------------------------------------------------------------------
# Experiment 1: Exact Global Carry-Firewall Induction Theorem (w = 1..6)
# ---------------------------------------------------------------------------

def run_exp1() -> None:
    print("=" * 84)
    print("EXP 1: GLOBAL CARRY-FIREWALL INDUCTION — UNIVERSAL CEILINGS Sigma(w), w=1..7")
    print("=" * 84)

    # Core(w) stores (R, max_bit_idx, sig_R) for all firewall-free odd integers of weight w
    core: List[Tuple[int, int, int]] = [(1, 0, 2)]
    sigma_bound: Dict[int, int] = {1: 2}
    print(f"{'w':>3} {'|Core(w)|':>11} {'Sigma(w)':>10} {'Extremal x*':>22} {'Bits(x*)':>10} {'CoeffMismatches':>16}")
    print(f"{1:>3d} {1:>11d} {2:>10d} {1:>22d} {1:>10d} {0:>16d}")

    best_sig_so_far = 2
    best_x_so_far = 1

    for w in range(2, 8):
        nxt_core: List[Tuple[int, int, int]] = []
        mismatches = 0
        for R, max_bit, sig_R in core:
            # By Carry-Firewall Lemma, any bit position A >= sig_R forces sigma(R + 2^A) == sig_R
            for A in range(max_bit + 1, sig_R):
                x = R + (1 << A)
                sig, sig_c = accel_stopping_times(x)
                if sig != sig_c:
                    mismatches += 1
                nxt_core.append((x, A, sig))
                if sig > best_sig_so_far:
                    best_sig_so_far = sig
                    best_x_so_far = x
        assert mismatches == 0, f"Coefficient stopping time mismatch at w={w}"
        core = nxt_core
        sigma_bound[w] = best_sig_so_far
        print(
            f"{w:>3d} {len(core):>11,d} {best_sig_so_far:>10d} {best_x_so_far:>22,d} "
            f"{best_x_so_far.bit_length():>10d} {mismatches:>16d}"
        )

    # Independent adversarial 200-bit test (1,000 odd ints per weight w=2..7, half low-clustered)
    rng = random.Random(42)
    print("\nAdversarial 200-Bit Stress Test (1,000 odd integers per weight w=2..7, half low-clustered):")
    print(f"{'w':>3} {'Tested':>8} {'MaxObservedSig':>16} {'Proved Sigma(w)':>17} {'Violations':>12}")
    for w in range(2, 8):
        max_obs = 0
        viol = 0
        bound = sigma_bound[w]
        for idx in range(1000):
            if idx < 500:
                # Clustered low bits in [1, 35] + 1 top bit at 199 (200-bit number!)
                low_choices = rng.sample(range(1, 35), max(0, w - 2))
                bits = [0, 199] + low_choices
            else:
                bits = [0, 199] + rng.sample(range(1, 199), max(0, w - 2))
            x = sum(1 << b for b in bits)
            sig, sig_c = accel_stopping_times(x)
            assert sig == sig_c
            if sig > max_obs:
                max_obs = sig
            if sig > bound:
                viol += 1
        assert viol == 0
        print(f"{w:>3d} {1000:>8d} {max_obs:>16d} {bound:>17d} {viol:>12d}")

    print("Exp 1 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 2: Binary Carry Conservation Law & Carry-Wave Markov Chain
# ---------------------------------------------------------------------------

def carry_step_exact(x: int) -> Tuple[int, int, int]:
    """
    Simulate exact bit-by-bit addition step:
      - If x even: x_next = x >> 1, C_t = 0, max_run = 0
      - If x odd : b_i + b_{i+1} + c_i = b'_i + 2*c_{i+1} (c_0 = 1),
        returning (x_next, C_t = sum_{i>=1} c_i, max contiguous run of c_i == 1 for i >= 1).
    """
    if (x & 1) == 0:
        return x >> 1, 0, 0
    total_bits = x.bit_length() + 3
    c = 1
    out = 0
    C_t = 0
    cur_run = 0
    max_run = 0
    for i in range(total_bits):
        bi = (x >> i) & 1
        bi1 = (x >> (i + 1)) & 1
        s = bi + bi1 + c
        out |= (s & 1) << i
        c = s >> 1
        if c:
            C_t += 1
            cur_run += 1
            if cur_run > max_run:
                max_run = cur_run
        else:
            cur_run = 0
    return out, C_t, max_run


def verify_4state_carry_markov() -> Tuple[float, float, float]:
    """
    Exact 4-state Markov chain on (b_i, c_i) in {(0,0), (0,1), (1,0), (1,1)}
    for i.i.d. Bernoulli(1/2) bits:
    Returns (P_stat(c=1), E[C/W], E[carry_run_from_(1,1)]).
    """
    # States: 0=(0,0), 1=(0,1), 2=(1,0), 3=(1,1)
    T = [[0.0] * 4 for _ in range(4)]
    states = [(0, 0), (0, 1), (1, 0), (1, 1)]
    idx = {s: i for i, s in enumerate(states)}
    for i, (bi, ci) in enumerate(states):
        for b_nxt in (0, 1):
            c_nxt = (bi + b_nxt + ci) >> 1
            T[i][idx[(b_nxt, c_nxt)]] += 0.5

    pi = [0.25] * 4
    for _ in range(120):
        npi = [0.0] * 4
        for i in range(4):
            for j in range(4):
                npi[j] += pi[i] * T[i][j]
        pi = npi

    p_c1 = pi[1] + pi[3]
    e_cw = p_c1 / (pi[2] + pi[3])
    # Verify exact stationary vector [1/3, 1/6, 1/6, 1/3]
    assert abs(pi[0] - 1.0 / 3.0) < 1e-12 and abs(pi[1] - 1.0 / 6.0) < 1e-12
    assert abs(pi[2] - 1.0 / 6.0) < 1e-12 and abs(pi[3] - 1.0 / 3.0) < 1e-12

    # Compute exact expected carry-wave length starting at (1,1)
    # Absorbing chain: L_{11} = 1 + 0.5*L_{01} + 0.5*L_{11}, L_{01} = 1 + 0.5*L_{11}
    L11, L01 = 1.0, 1.0
    for _ in range(300):
        nL11 = 1.0 + 0.5 * L01 + 0.5 * L11
        nL01 = 1.0 + 0.5 * L11
        L11, L01 = nL11, nL01
    assert abs(L11 - 6.0) < 1e-12
    return p_c1, e_cw, L11


def run_exp2() -> None:
    print("=" * 84)
    print("EXP 2: BINARY CARRY CONSERVATION LAW W(x') = 2W(x) - C(x) & CARRY-WAVE PHYSICS")
    print("=" * 84)

    p_c1, e_cw, exp_run = verify_4state_carry_markov()
    print(
        f"Exact i.i.d. Bernoulli(1/2) 4-State Carry Markov Theory: "
        f"P(c=1)={p_c1:.6f}, E[C/W]={e_cw:.6f}, E[run]={exp_run:.6f}\n"
    )

    climbers = [27, 703, 35655, 77031, 837799, 63728127]
    print("Reference Climber Bit-Carry Conservation & Physics (until x_t < x0):")
    print(
        f"{'x0':>10} {'sig':>5} {'ConsErr':>8} {'Mean(W/B)':>10} {'Mean(C/W)':>10} "
        f"{'MaxRun':>7} {'corr(W/B,C/W)':>14} {'corr(C/W,NextEven)':>19}"
    )

    for x0 in climbers:
        cur = x0
        cons_errs = 0
        wb_list: List[float] = []
        cw_list: List[float] = []
        cw_for_even: List[float] = []
        next_even_runs: List[float] = []
        max_run_all = 0
        steps = 0

        # Track step trajectory first
        traj: List[Tuple[int, int, int]] = []  # (x_t, C_t, max_run)
        while cur >= x0:
            nxt, ct, mrun = carry_step_exact(cur)
            expected_nxt = ((3 * cur + 1) >> 1) if (cur & 1) else (cur >> 1)
            assert nxt == expected_nxt
            w_cur = cur.bit_count() if hasattr(int, "bit_count") else bin(cur).count("1")
            w_nxt = nxt.bit_count() if hasattr(int, "bit_count") else bin(nxt).count("1")
            expected_w = (2 * w_cur - ct) if (cur & 1) else w_cur
            if w_nxt != expected_w:
                cons_errs += 1
            traj.append((cur, ct, mrun))
            if cur & 1:
                wb_list.append(w_cur / float(cur.bit_length()))
                cw_list.append(ct / float(w_cur))
                if mrun > max_run_all:
                    max_run_all = mrun
            cur = nxt
            steps += 1

        # Compute next even run after each odd step
        for idx_t, (xt, ct, _) in enumerate(traj):
            if xt & 1:
                w_cur = bin(xt).count("1")
                ev = 0
                j = idx_t + 1
                while j < len(traj) and (traj[j][0] & 1) == 0:
                    ev += 1
                    j += 1
                cw_for_even.append(ct / float(w_cur))
                next_even_runs.append(float(ev))

        assert cons_errs == 0
        print(
            f"{x0:>10d} {steps:>5d} {cons_errs:>8d} {sum(wb_list)/len(wb_list):>10.5f} "
            f"{sum(cw_list)/len(cw_list):>10.5f} {max_run_all:>7d} "
            f"{pearson_corr(wb_list, cw_list):>+14.5f} {pearson_corr(cw_for_even, next_even_runs):>+19.5f}"
        )

    # Top-25 record-stopping-time climbers in [3, 2^16)
    all_climbers: List[Tuple[int, int]] = []
    for n in range(3, 1 << 16, 2):
        sig, _ = accel_stopping_times(n)
        all_climbers.append((sig, n))
    all_climbers.sort(reverse=True)
    top25 = [n for _, n in all_climbers[:25]]

    t25_wb: List[float] = []
    t25_cw: List[float] = []
    t25_cw_ev: List[float] = []
    t25_ev: List[float] = []
    t25_max_run = 0
    for x0 in top25:
        cur = x0
        traj_2: List[Tuple[int, int]] = []
        while cur >= x0:
            nxt, ct, mrun = carry_step_exact(cur)
            w_cur = bin(cur).count("1")
            assert bin(nxt).count("1") == ((2 * w_cur - ct) if (cur & 1) else w_cur)
            traj_2.append((cur, ct))
            if cur & 1:
                t25_wb.append(w_cur / float(cur.bit_length()))
                t25_cw.append(ct / float(w_cur))
                if mrun > t25_max_run:
                    t25_max_run = mrun
            cur = nxt
        for idx_t, (xt, ct) in enumerate(traj_2):
            if xt & 1:
                ev = 0
                j = idx_t + 1
                while j < len(traj_2) and (traj_2[j][0] & 1) == 0:
                    ev += 1
                    j += 1
                t25_cw_ev.append(ct / float(bin(xt).count("1")))
                t25_ev.append(float(ev))

    print(
        f"\nTop-25 Climbers <= 2^16 ({len(t25_wb)} odd steps): "
        f"Mean(W/B)={sum(t25_wb)/len(t25_wb):.5f}, Mean(C/W)={sum(t25_cw)/len(t25_cw):.5f}, "
        f"MaxRun={t25_max_run}, corr(W/B,C/W)={pearson_corr(t25_wb, t25_cw):+.5f}, "
        f"corr(C/W,NextEven)={pearson_corr(t25_cw_ev, t25_ev):+.5f}"
    )
    print("Exp 2 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 3: Kari (2012) Zero-Carry Base-6 Cellular Automaton
# ---------------------------------------------------------------------------

def to_base6(x: int) -> List[int]:
    """Convert non-negative integer x to LSB-first base-6 digit list."""
    if x == 0:
        return [0]
    d: List[int] = []
    cur = x
    while cur > 0:
        d.append(cur % 6)
        cur //= 6
    return d


def from_base6(digits: List[int]) -> int:
    """Convert LSB-first base-6 digit list back to integer."""
    val = 0
    for d in reversed(digits):
        val = val * 6 + d
    return val


def kari_base6_step(digits: List[int]) -> List[int]:
    """
    Exact local zero-carry Kari (2012) base-6 cellular automaton step
    implementing accelerated Collatz T_acc(x).
    """
    L = len(digits)
    if (digits[0] & 1) == 0:
        # Even branch: x / 2 in one radius-1 local sweep
        out = [0] * L
        for i in range(L):
            q_i = digits[i] >> 1
            r_next = (digits[i + 1] & 1) if (i + 1 < L) else 0
            out[i] = q_i + 3 * r_next
    else:
        # Odd branch: 3x+1 in one radius-1 local sweep (zero carry), then /2 sweep
        e = [0] * (L + 1)
        e[0] = 4
        for i in range(1, L + 1):
            r_i = (digits[i] & 1) if (i < L) else 0
            q_prev = digits[i - 1] >> 1
            e[i] = 3 * r_i + q_prev
        Le = len(e)
        out = [0] * Le
        for i in range(Le):
            q_i = e[i] >> 1
            r_next = (e[i + 1] & 1) if (i + 1 < Le) else 0
            out[i] = q_i + 3 * r_next

    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def run_exp3() -> None:
    print("=" * 84)
    print("EXP 3: KARI (2012) ZERO-CARRY BASE-6 CELLULAR AUTOMATON & KINEMATICS")
    print("=" * 84)

    climbers = [27, 703, 35655, 77031, 837799, 63728127]
    ca_errors = 0
    total_steps = 0
    bottom_counts = [0] * 6
    interior_counts = [0] * 6
    odd_dl: List[int] = []
    even_dl: List[int] = []

    for x0 in climbers:
        cur = x0
        digits = to_base6(x0)
        step = 0
        while cur >= x0:
            nxt_digits = kari_base6_step(digits)
            nxt_int = from_base6(nxt_digits)
            expected = ((3 * cur + 1) >> 1) if (cur & 1) else (cur >> 1)
            if nxt_int != expected:
                ca_errors += 1
            dl = len(nxt_digits) - len(digits)
            if cur & 1:
                odd_dl.append(dl)
            else:
                even_dl.append(dl)
            if step >= 1:
                # For t >= 1, 3 \nmid x_t => d[0] cannot be 0 or 3!
                assert nxt_digits[0] not in (0, 3)
            bottom_counts[nxt_digits[0]] += 1
            for d in nxt_digits[1:-1]:
                interior_counts[d] += 1
            cur = expected
            digits = nxt_digits
            total_steps += 1
            step += 1

    assert ca_errors == 0
    assert bottom_counts[0] == 0 and bottom_counts[3] == 0
    tot_int = sum(interior_counts)
    probs = [c / float(tot_int) for c in interior_counts]
    h6 = -sum(p * math.log2(p) for p in probs if p > 0.0)
    log2_6 = math.log2(6.0)
    mean_odd_dl = sum(odd_dl) / float(len(odd_dl))
    mean_even_dl = sum(even_dl) / float(len(even_dl))

    print(f"Verified Kari Base-6 CA across {total_steps} climber steps: CA Errors = {ca_errors}")
    print(f"Bottom digit d[0] distribution (0..5) on t>=1: {bottom_counts}  (d[0] in {{1,2,4,5}} only!)")
    print(f"Interior digit counts (0..5, N={tot_int}): {interior_counts}")
    print("Interior frequencies (0..5): [" + ", ".join(f"{p:.4f}" for p in probs) + "]")
    print(f"Interior Shannon entropy H_6 = {h6:.6f} bits/digit (uniform max log2(6) = {log2_6:.6f}, ratio={h6/log2_6:.5f})")
    print(
        f"Top-boundary base-6 length drift: "
        f"odd mean dL = {mean_odd_dl:+.5f} (theory +log6(1.5)={math.log(1.5)/math.log(6):+.5f}), "
        f"even mean dL = {mean_even_dl:+.5f} (theory -log6(2)={-math.log(2.0)/math.log(6):+.5f})"
    )
    print("Exp 3 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 4: Internal Carry-Firewall Anatomy of [3, 200001]
# ---------------------------------------------------------------------------

def run_exp4() -> None:
    print("=" * 84)
    print("EXP 4: INTERNAL CARRY-FIREWALL ANATOMY OF [3, 200001]")
    print("=" * 84)

    sigma_cache: Dict[int, int] = {1: 2}
    firewall_mismatches = 0

    cutoffs = [1 << b for b in (8, 10, 12, 14, 16, 17)] + [200002]
    cut_labels = ["<= 2^8", "<= 2^10", "<= 2^12", "<= 2^14", "<= 2^16", "<= 2^17", "<= 200001"]
    cut_idx = 0

    total_odd = 0
    sealed_cnt = 0
    sealed_sig_sum = 0
    sealed_sig_max = 0
    free_cnt = 0
    free_sig_sum = 0
    free_sig_max = 0

    print(
        f"{'Range':>12} {'OddInts':>9} {'Sealed%':>9} {'FreeCnt':>9} {'FreeRate':>10} "
        f"{'SealedMean':>11} {'FreeMean':>10} {'FreeMax':>8}"
    )

    for x0 in range(3, 200003, 2):
        while cut_idx < len(cutoffs) and x0 > cutoffs[cut_idx]:
            lbl = cut_labels[cut_idx]
            print(
                f"{lbl:>12} {total_odd:>9d} {100.0 * sealed_cnt / total_odd:>8.3f}% "
                f"{free_cnt:>9d} {free_cnt / total_odd:>10.6f} "
                f"{sealed_sig_sum / max(1, sealed_cnt):>11.4f} "
                f"{free_sig_sum / max(1, free_cnt):>10.4f} {free_sig_max:>8d}"
            )
            cut_idx += 1
        if x0 > 200001:
            break

        sig, _ = accel_stopping_times(x0)
        sigma_cache[x0] = sig

        # Scan strict non-empty proper 1-bit prefixes R_m (1 <= m < w)
        # First check prefix R_1 = 1 (sig=2): lowest bit index >= 2 is a_1 >= 2
        sealed_at_sig: Optional[int] = None
        if (x0 & 3) == 1:
            # Bit 1 is 0 -> R_1 = 1 is followed by next 1-bit at a_1 >= 2 == sig(1)
            sealed_at_sig = 2
        else:
            # Walk bit positions of x0 incrementally
            rem = x0 - 1
            R = 1
            while rem > 0:
                lsb = rem & -rem
                pos = lsb.bit_length() - 1
                sig_R = sigma_cache[R]
                if pos >= sig_R:
                    sealed_at_sig = sig_R
                    break
                R += lsb
                rem -= lsb

        total_odd += 1
        if sealed_at_sig is not None:
            if sig != sealed_at_sig:
                firewall_mismatches += 1
            sealed_cnt += 1
            sealed_sig_sum += sig
            if sig > sealed_sig_max:
                sealed_sig_max = sig
        else:
            free_cnt += 1
            free_sig_sum += sig
            if sig > free_sig_max:
                free_sig_max = sig

    # Flush final cutoff
    if cut_idx < len(cutoffs):
        lbl = cut_labels[cut_idx]
        print(
            f"{lbl:>12} {total_odd:>9d} {100.0 * sealed_cnt / total_odd:>8.3f}% "
            f"{free_cnt:>9d} {free_cnt / total_odd:>10.6f} "
            f"{sealed_sig_sum / max(1, sealed_cnt):>11.4f} "
            f"{free_sig_sum / max(1, free_cnt):>10.4f} {free_sig_max:>8d}"
        )

    assert firewall_mismatches == 0, f"Firewall theorem violated {firewall_mismatches} times!"
    print(f"\nVerified Internal Carry-Firewall Theorem across all {total_odd} odd integers: 0 mismatches.")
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
