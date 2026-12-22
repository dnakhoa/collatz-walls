#!/usr/bin/env python3
"""
Stage 199: Wild-Axiom Stress Lab (Assume, Derive, Sibling-Test, Attack).

Tests three concrete, non-parity-word axioms across 3x+1 and siblings
(3x-1, 3x+5, 5x+1):
  1. Axiom FD (First-Dip Cone Avoidance): exhaustive j* = 12, 13 + 5x+1 sibling
  2. Axiom 2B-Mid (Quantitative 2-Body Coalescence of x and x+2 on 64-bit seeds)
  3. Axiom PS (Cycle Prime-Support Closure |P(A)|/|A| & adjacent coprimality)
"""

import math
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cone_lattice_lab as cl


def v2(n: int) -> int:
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1


def Tqc(x: int, q: int, c: int) -> int:
    y = q * x + c
    return y >> v2(y)


# ---------------------------------------------------------------------------
# Fast Exact Integer Factorization (Deterministic Miller-Rabin < 3.3e24 + Rho)
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = v2(d)
    d >>= s
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            break
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_rho(n: int, rng: random.Random) -> int:
    if (n & 1) == 0:
        return 2
    while True:
        c = rng.randrange(1, n)
        x = rng.randrange(2, n)
        y = x
        d = 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
        if d != n:
            return d


def odd_prime_factors(n: int, rng: random.Random) -> set:
    """Return exact set of odd prime divisors of positive integer n."""
    res = set()
    n >>= v2(n)
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        if n % p == 0:
            res.add(p)
            while n % p == 0:
                n //= p
    if n == 1:
        return res
    stack = [n]
    while stack:
        cur = stack.pop()
        if cur == 1:
            continue
        if is_prime(cur):
            res.add(cur)
        else:
            d = _pollard_rho(cur, rng)
            stack.append(d)
            stack.append(cur // d)
    return res


# ---------------------------------------------------------------------------
# Experiment 1: Axiom FD at j* = 12, 13 & 5x + 1 Sibling Test
# ---------------------------------------------------------------------------

def run_experiment_1() -> None:
    print("=" * 80)
    print("EXPERIMENT 1: Axiom FD (First-Dip Avoidance) j*=12,13 & 5x+1 Sibling Test")
    print("=" * 80)
    print("  [1A] Exhaustive tight first-dip ballot extension for 3x + 1:")
    print(f"    {'j*':>3} {'S':>3} {'D=2^S-3^j*':>12} {'Words':>8} {'max U':>10} {'Surv':>6} {'min(x0/max(1,U))':>18}")

    for j_star, S in ((12, 20), (13, 21)):
        p3 = pow(3, j_star)
        D = (1 << S) - p3
        assert D > 0 and (1 << (S - 1)) < p3
        words = cl.tight_first_dip_words(j_star, S)
        max_U = 0
        surv = 0
        min_ratio = None
        for v_seq in words:
            x0, W_pref, _ = cl.solve_x0_mod(v_seq, 1)
            Uj = W_pref[-1] // D
            if Uj > max_U:
                max_U = Uj
            if x0 <= Uj:
                surv += 1
            ratio = x0 / float(max(1, Uj))
            if min_ratio is None or ratio < min_ratio:
                min_ratio = ratio
        print(f"    {j_star:>3} {S:>3} {D:>12} {len(words):>8} {max_U:>10} {surv:>6} {min_ratio:>18.2f}")

    # 1B. 5x + 1 Sibling Test
    print("\n  [1B] 5x + 1 Sibling Test (odd x0 in [3, 5001], capped at 200 odd steps):")
    found_cycles = {}
    for x0 in range(3, 5002, 2):
        path = []
        idx_map = {}
        cur = x0
        for _ in range(200):
            if cur in idx_map:
                cyc = path[idx_map[cur]:]
                mval = min(cyc)
                if mval not in found_cycles:
                    found_cycles[mval] = cyc
                break
            if cur.bit_length() > 500:
                break
            idx_map[cur] = len(path)
            path.append(cur)
            cur = Tqc(cur, 5, 1)

    assert len(found_cycles) >= 2, "Expected nontrivial 5x+1 cycles (e.g. 13, 17)"
    for mval, cyc in sorted(found_cycles.items()):
        # Verify mval violates Axiom FD at its first dip under q=5, c=1
        cur = mval
        j = 0
        S_acc = 0
        W_acc = 0
        p5 = 1
        while True:
            j += 1
            y = 5 * cur + 1
            v = v2(y)
            W_acc = 5 * W_acc + (1 << S_acc)
            S_acc += v
            p5 *= 5
            cur = y >> v
            D = (1 << S_acc) - p5
            if D > 0:
                U5 = W_acc // D
                assert cur >= mval and mval <= U5
                print(
                    f"    5x+1 cycle min={mval} (L={len(cyc)}, cyc={cyc}): "
                    f"VIOLATES Axiom FD at first dip j*={j}, S={S_acc} "
                    f"(x_j*={cur} >= {mval}, U_5={U5})"
                )
                break


# ---------------------------------------------------------------------------
# Experiment 2: Wild Axiom 2B-Mid (x, x+2) 64-bit Coalescence
# ---------------------------------------------------------------------------

def _splitmix64(state: int) -> int:
    state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    z = state
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return z ^ (z >> 31)


def run_experiment_2() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 2: Axiom 2B-Mid (x, x+2) 64-bit Asynchronous Coalescence")
    print("=" * 80)
    n_seeds = 2000
    st = 0xCAFEBABE12345678
    seeds = []
    for _ in range(n_seeds):
        st = _splitmix64(st)
        x = (st | (1 << 63) | 1) & 0xFFFFFFFFFFFFFFFB  # ensure x+2 is also 64-bit
        x |= 1
        seeds.append(x)

    thresh_mid = 1 << 20
    max_steps = 300
    print(
        f"  Seeds={n_seeds} x 64-bit pairs (x, x+2), horizon={max_steps} odd steps, mid_thresh=2^20:"
    )
    print(
        f"    {'Map':<7} {'Merged':>10} {'MidFlight(>2^20)':>18} "
        f"{'Quick(<=10)':>13} {'MeanStep(merged)':>17}"
    )

    for q, c, label in ((3, 1, "3x+1"), (3, -1, "3x-1"), (5, 1, "5x+1")):
        merged_cnt = 0
        mid_cnt = 0
        quick_cnt = 0
        step_sum = 0

        for x0 in seeds:
            a = x0
            b = x0 + 2
            hist_a = {a: 0}
            hist_b = {b: 0}
            merge_val = None
            merge_step = None

            for step in range(1, max_steps + 1):
                a = Tqc(a, q, c)
                b = Tqc(b, q, c)
                if a not in hist_a:
                    hist_a[a] = step
                if b not in hist_b:
                    hist_b[b] = step
                if a in hist_b:
                    merge_val = a
                    merge_step = max(step, hist_b[a])
                    break
                if b in hist_a:
                    merge_val = b
                    merge_step = max(step, hist_a[b])
                    break
                if a.bit_length() > 400 or b.bit_length() > 400:
                    break

            if merge_val is not None:
                merged_cnt += 1
                step_sum += merge_step
                if merge_val > thresh_mid:
                    mid_cnt += 1
                if merge_step <= 10:
                    quick_cnt += 1

        mean_st = (step_sum / float(merged_cnt)) if merged_cnt > 0 else 0.0
        print(
            f"    {label:<7} {merged_cnt:>4}/{n_seeds:<5} "
            f"{mid_cnt:>6}/{n_seeds} ({100.0*mid_cnt/n_seeds:5.2f}%) "
            f"{quick_cnt:>5}/{n_seeds:<6} {mean_st:>17.2f}"
        )


# ---------------------------------------------------------------------------
# Experiment 3: Axiom PS (Cycle Prime-Support Closure & Adjacent Coprimality)
# ---------------------------------------------------------------------------

def trace_segment(x0: int, T: int, q: int, c: int) -> list:
    seq = [x0]
    cur = x0
    for _ in range(T - 1):
        cur = Tqc(cur, q, c)
        seq.append(cur)
    return seq


def find_cycle(x0: int, q: int, c: int) -> list:
    path = []
    idx = {}
    cur = x0
    while cur not in idx:
        idx[cur] = len(path)
        path.append(cur)
        cur = Tqc(cur, q, c)
    return path[idx[cur]:]


def run_experiment_3() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 3: Axiom PS (Odd Prime-Support Ratio |P(A)|/|A| & Coprimality)")
    print("=" * 80)
    rng = random.Random(20261213)

    # Verify gcd(x_j, x_{j+1}) == 1 for |c| == 1 on open 3x+1 climb & cycles
    coprime_checks = 0
    coprime_errs = 0
    for seed in (27, 703, 10087):
        seg = trace_segment(seed, 60, 3, 1)
        for j in range(len(seg) - 1):
            coprime_checks += 1
            if math.gcd(seg[j], seg[j + 1]) != 1:
                coprime_errs += 1
    assert coprime_errs == 0
    print(f"  [3A] Verified gcd(x_j, x_{{j+1}}) == 1 across {coprime_checks} 3x+1 steps: 0 errors")

    print("\n  [3B] Odd Prime Support |P(A)| vs Length |A| (Closed Cycles vs Open 3x+1 Climbs):")
    print(f"    {'Label':<30} {'|A|':>4} {'|P(A)|':>7} {'|P(A)|/|A|':>11} {'max(A)':>14} {'First 6 odd primes'}")

    cases = [
        ("3x-1 cycle {5,7}", find_cycle(5, 3, -1), 1),
        ("3x-1 cycle {17..91}", find_cycle(17, 3, -1), 1),
        ("3x+5 cycle {19,31,49}", find_cycle(19, 3, 5), 5),
        ("3x+5 cycle {187..}", find_cycle(187, 3, 5), 5),
        ("3x+5 cycle {347..}", find_cycle(347, 3, 5), 5),
        ("5x+1 cycle {13,33,83}", find_cycle(13, 5, 1), 1),
        ("5x+1 cycle {17,43,27}", find_cycle(17, 5, 1), 1),
        ("3x+1 climb x0=27 (T=20)", trace_segment(27, 20, 3, 1), 1),
        ("3x+1 climb x0=27 (T=37)", trace_segment(27, 37, 3, 1), 1),
        ("3x+1 climb x0=703 (T=40)", trace_segment(703, 40, 3, 1), 1),
        ("3x+1 climb x0=10087 (T=60)", trace_segment(10087, 60, 3, 1), 1),
    ]

    for label, elems, c_val in cases:
        if abs(c_val) == 1:
            for j in range(len(elems) - 1):
                assert math.gcd(elems[j], elems[j + 1]) == 1
        pset = set()
        for v in elems:
            pset.update(odd_prime_factors(v, rng))
        ps_sorted = sorted(pset)
        ratio = len(ps_sorted) / float(len(elems))
        print(
            f"    {label:<30} {len(elems):>4} {len(ps_sorted):>7} {ratio:>11.4f} "
            f"{max(elems):>14}   {ps_sorted[:6]}"
        )


def main() -> None:
    t0 = time.time()
    run_experiment_1()
    run_experiment_2()
    run_experiment_3()
    print("\n" + "=" * 80)
    print(f"ALL 3 WILD-AXIOM EXPERIMENTS COMPLETED IN {time.time() - t0:.3f}s")
    print("=" * 80)


if __name__ == "__main__":
    main()
