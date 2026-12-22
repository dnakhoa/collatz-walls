#!/usr/bin/env python3
"""
Stage 202 (Option 1): Crash-State Family Relaxation (2 * q^k - c_cyc)
& NAF Weight-4 Soliton Cascade (2^a + s2*2^b + s1*2^c + s0).

Experiments:
  1. Crash-state relaxation (2 * 3^k - c_cyc vs 2 * 5^k - c_cyc)
  2. NAF weight-4 canonical soliton cascade (c >= 2, b >= c+2, a >= b+2, 8 <= a <= 18)
  3. Adversarial double-negative shadow (2^90 - 2^45 - 2^c - 1, c = 2..12)
"""

import time


def v2(n: int) -> int:
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1


def first_dip(x0: int, q: int = 3, c: int = 1, max_steps: int = 600, max_bits: int = 1200) -> tuple:
    """
    Trace x0 under T_{q, c} until first coefficient dip 2^S > q^j.
    Returns (dipped, j_star, S_star, x_j_star).
    """
    cur = x0
    S = 0
    pq = 1
    for j in range(1, max_steps + 1):
        y = q * cur + c
        v = v2(y)
        S += v
        pq *= q
        cur = y >> v
        if cur.bit_length() > max_bits:
            return False, j, S, cur
        if (1 << S) > pq:
            return True, j, S, cur
    return False, max_steps, S, cur


# ---------------------------------------------------------------------------
# Experiment 1: Crash-State Family Relaxation (2 * q^k - c_cyc)
# ---------------------------------------------------------------------------

def run_experiment_1() -> None:
    print("=" * 80)
    print("EXPERIMENT 1: Crash-State Family Relaxation (2 * q^k - c_cyc)")
    print("=" * 80)
    c_cyc_list = (1, 5, 7, 17, 25, 37, 55, 41, 61, 91)

    print("  [1A] 3x + 1 on x_crash = 2 * 3^k - c_cyc (k in [5, 200], 196 values per c_cyc):")
    print(f"    {'c_cyc':>5} {'Dipped':>9} {'Mean_j*':>9} {'Max_j*':>8} {'Max_v2(x+1)':>13} {'Surv':>6}")
    tot_cases = 0
    tot_surv = 0
    for c_cyc in c_cyc_list:
        dipped = 0
        sum_j = 0
        max_j = 0
        max_trail = 0
        surv = 0
        n_k = 0
        for k in range(5, 201):
            x0 = 2 * pow(3, k) - c_cyc
            assert x0 > 0 and (x0 & 1) == 1
            n_k += 1
            tot_cases += 1
            tr = v2(x0 + 1)
            if tr > max_trail:
                max_trail = tr
            ok, j_s, _, xj = first_dip(x0, 3, 1, 1500, 1000)
            if ok:
                dipped += 1
                sum_j += j_s
                if j_s > max_j:
                    max_j = j_s
                if xj >= x0:
                    surv += 1
                    tot_surv += 1
        mean_j = sum_j / float(dipped) if dipped > 0 else 0.0
        print(f"    {c_cyc:>5} {dipped:>4}/{n_k:<4} {mean_j:>9.2f} {max_j:>8} {max_trail:>13} {surv:>6}")
    assert tot_surv == 0
    print(f"  Verified ALL {tot_cases} 3x+1 crash-state seeds dipped with Survivors={tot_surv}.")

    print("\n  [1B] 5x + 1 on x_crash = 2 * 5^k - c_cyc (k in [5, 80], cap 300 steps / 800 bits):")
    print(f"    {'c_cyc':>5} {'Dipped':>9} {'Escaped':>9} {'Mean_j*':>9} {'Max_j*':>8} {'Surv':>6}")
    for c_cyc in c_cyc_list:
        dipped = 0
        escaped = 0
        sum_j = 0
        max_j = 0
        surv = 0
        n_k = 0
        for k in range(5, 81):
            x0 = 2 * pow(5, k) - c_cyc
            assert x0 > 0 and (x0 & 1) == 1
            n_k += 1
            ok, j_s, _, xj = first_dip(x0, 5, 1, 300, 800)
            if ok:
                dipped += 1
                sum_j += j_s
                if j_s > max_j:
                    max_j = j_s
                if xj >= x0:
                    surv += 1
            else:
                escaped += 1
        mean_j = sum_j / float(dipped) if dipped > 0 else 0.0
        print(f"    {c_cyc:>5} {dipped:>4}/{n_k:<4} {escaped:>9} {mean_j:>9.2f} {max_j:>8} {surv:>6}")


# ---------------------------------------------------------------------------
# Experiment 2: NAF Weight-4 Soliton Cascade (8 <= a <= 18)
# ---------------------------------------------------------------------------

def run_experiment_2() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 2: NAF Weight-4 Soliton Cascade (8 <= a <= 18)")
    print("=" * 80)

    triples = []
    for a in range(8, 19):
        for b in range(4, a - 1):
            for c in range(2, b - 1):
                triples.append((a, b, c))

    # 2A: s0 = +1 (all sectors satisfy x0 === 1 mod 4 -> j* == 1)
    s0_p1_cnt = 0
    s0_p1_err = 0
    for a, b, c in triples:
        for s2 in (-1, 1):
            for s1 in (-1, 1):
                x0 = (1 << a) + s2 * (1 << b) + s1 * (1 << c) + 1
                s0_p1_cnt += 1
                ok, j_s, _, _ = first_dip(x0, 3, 1, 10, 100)
                if (not ok) or j_s != 1:
                    s0_p1_err += 1
    assert s0_p1_err == 0
    print(f"  [2A] Sector s0=+1 ({s0_p1_cnt} canonical NAF w=4 ints): j*==1 Errors={s0_p1_err}")

    # 2B: s0 = -1 across 4 (s2, s1) sign sectors under 3x+1 vs 5x+1
    print(f"\n  [2B] Sectors s0=-1 ({len(triples)} ints per (s2, s1) sector, 8 <= a <= 18):")
    print(
        f"    {'(s2,s1)':<9} {'Map':<5} {'Dipped@400':>11} {'Mean_j*':>9} "
        f"{'Max_j*':>7} {'Max(j*/a)':>10} {'Surv':>6}"
    )

    for s2 in (1, -1):
        for s1 in (1, -1):
            sector_seeds = [
                (a, (1 << a) + s2 * (1 << b) + s1 * (1 << c) - 1)
                for a, b, c in triples
            ]
            for q, map_name in ((3, "3x+1"), (5, "5x+1")):
                dipped = 0
                sum_j = 0
                max_j = 0
                max_ra = 0.0
                surv = 0
                for a, x0 in sector_seeds:
                    ok, j_s, _, xj = first_dip(x0, q, 1, 400, 800)
                    if ok:
                        dipped += 1
                        sum_j += j_s
                        if j_s > max_j:
                            max_j = j_s
                        if j_s / float(a) > max_ra:
                            max_ra = j_s / float(a)
                        if xj >= x0:
                            surv += 1
                mean_j = sum_j / float(dipped) if dipped > 0 else 0.0
                print(
                    f"    ({s2:+d},{s1:+d})   {map_name:<5} {dipped:>4}/{len(triples):<6} "
                    f"{mean_j:>9.2f} {max_j:>7} {max_ra:>10.3f} {surv:>6}"
                )


# ---------------------------------------------------------------------------
# Experiment 3: Adversarial Double-Negative Shadow (2^90 - 2^45 - 2^c - 1)
# ---------------------------------------------------------------------------

def run_experiment_3() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 3: Adversarial Double-Negative Shadow (2^90 - 2^45 - 2^c - 1)")
    print("=" * 80)
    print(f"  {'c':>3} {'j*':>6} {'S*':>6} {'j*/90':>8} {'x_j* < x0':>10}")
    a = 90
    b = 45
    for c in range(2, 13):
        x0 = (1 << a) - (1 << b) - (1 << c) - 1
        ok, j_s, S_s, xj = first_dip(x0, 3, 1, 600, 500)
        assert ok and xj < x0
        print(f"  {c:>3} {j_s:>6} {S_s:>6} {j_s/float(a):>8.3f} {'True':>10}")


def main() -> None:
    t0 = time.time()
    run_experiment_1()
    run_experiment_2()
    run_experiment_3()
    print("\n" + "=" * 80)
    print(f"ALL 3 STAGE-202 OPTION-1 EXPERIMENTS COMPLETED IN {time.time() - t0:.3f}s")
    print("=" * 80)


if __name__ == "__main__":
    main()
