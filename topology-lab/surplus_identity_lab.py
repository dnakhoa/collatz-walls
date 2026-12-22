#!/usr/bin/env python3
"""
Stage 200: The Exact First-Dip Surplus Identity (D * x0 + 2^{S+1} * m = c * W_{j*})
& NAF Weight-3 Soliton Dip Horizon.

Experiments:
  1. Exact tight ballot maximum W_max^ballot(j*; q) & cycle-forcing threshold j_cyc(q)
  2. Exact surplus census on sibling first-dip survivors (3x + 5 and 5x + 1)
  3. Exact surplus congruence verification across all 12,465 ballot words (j* = 1..13, 3x + 1)
  4. NAF weight-3 soliton first-dip horizon (3x + 1 vs 5x + 1)
"""

import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cone_lattice_lab as cl


def v2(n: int) -> int:
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1


def tight_dip_S(j_star: int, q: int) -> int:
    """Exact integer S = ceil(j* log2 q), i.e., 2^{S-1} < q^{j*} < 2^S."""
    target = pow(q, j_star)
    s = 0
    while (1 << s) <= target:
        s += 1
    assert (1 << (s - 1)) < target < (1 << s)
    return s


def W_max_ballot(j_star: int, q: int) -> int:
    """
    Closed-form tight ballot upper bound:
      W_max(j*; q) = sum_{i=1}^{j*} q^{j*-i} * 2^{floor((i-1) * log2 q)}.
    """
    total = 0
    s_max_prev = 0
    p_q_pow = 1
    for i in range(1, j_star + 1):
        if i >= 2:
            p_q_pow *= q
            while (1 << (s_max_prev + 1)) < p_q_pow:
                s_max_prev += 1
            assert (1 << s_max_prev) < p_q_pow < (1 << (s_max_prev + 1))
        total += pow(q, j_star - i) << s_max_prev
    return total


# ---------------------------------------------------------------------------
# Experiment 1: Exact Ballot Maximum & Cycle-Forcing Threshold j_cyc(q)
# ---------------------------------------------------------------------------

def run_experiment_1() -> None:
    print("=" * 80)
    print("EXPERIMENT 1: Exact Ballot Max W_max(j*; q) & Cycle-Forcing Threshold")
    print("=" * 80)

    # Verify W_max_ballot(j*, 3) against exhaustive tight ballot DFS for j* = 1..11
    dfs_mismatches = 0
    for j_star in range(1, 12):
        S = tight_dip_S(j_star, 3)
        words = cl.tight_first_dip_words(j_star, S)
        max_w_dfs = 0
        for w_seq in words:
            W = 0
            S_acc = 0
            for v in w_seq:
                W = 3 * W + (1 << S_acc)
                S_acc += v
            if W > max_w_dfs:
                max_w_dfs = W
        w_formula = W_max_ballot(j_star, 3)
        if max_w_dfs != w_formula:
            dfs_mismatches += 1
    assert dfs_mismatches == 0
    print(f"  [1A] Verified W_max_ballot(j*, 3) == exact DFS max across j*=1..11: Mismatches={dfs_mismatches}")

    print("\n  [1B] W_max_ballot(j*; q) / 2^{S+1} & m_max = floor(W_max / 2^{S+1}) across j*=1..25:")
    print(
        f"    {'j*':>3} | {'S(3)':>4} {'Wmax/2^(S+1)':>13} {'m_max(3)':>9} | "
        f"{'S(5)':>4} {'Wmax/2^(S+1)':>13} {'m_max(5)':>9}"
    )
    last_zero_3 = 0
    last_zero_5 = 0
    for j_star in range(1, 31):
        S3 = tight_dip_S(j_star, 3)
        W3 = W_max_ballot(j_star, 3)
        mod3 = 1 << (S3 + 1)
        m3 = W3 // mod3
        if m3 == 0:
            last_zero_3 = j_star

        S5 = tight_dip_S(j_star, 5)
        W5 = W_max_ballot(j_star, 5)
        mod5 = 1 << (S5 + 1)
        m5 = W5 // mod5
        if m5 == 0:
            last_zero_5 = j_star

        if j_star <= 25:
            print(
                f"    {j_star:>3} | {S3:>4} {W3/float(mod3):>13.6f} {m3:>9} | "
                f"{S5:>4} {W5/float(mod5):>13.6f} {m5:>9}"
            )
    print(f"\n  Cycle-forcing threshold j_cyc(q) (last j* with m_max==0 for j*=1..30): q=3 -> {last_zero_3}, q=5 -> {last_zero_5}")


# ---------------------------------------------------------------------------
# Experiment 2: Exact Surplus Census on Sibling Survivors (3x+5 & 5x+1)
# ---------------------------------------------------------------------------

def sibling_surplus_scan(max_odd: int, q: int, c: int, max_steps: int = 100) -> None:
    witnesses = []
    seen_pairs = set()
    errs = 0
    surv_total = 0

    for x0 in range(3, max_odd + 1, 2):
        cur = x0
        j = 0
        S_acc = 0
        W_acc = 0
        pq = 1
        for _ in range(max_steps):
            j += 1
            y = q * cur + c
            v = v2(y)
            W_acc = q * W_acc + (1 << S_acc)
            S_acc += v
            pq *= q
            cur = y >> v
            if cur.bit_length() > 400:
                break
            D = (1 << S_acc) - pq
            if D > 0:
                if cur >= x0:
                    surv_total += 1
                    m = (cur - x0) // 2
                    assert m >= 0 and (cur - x0) == 2 * m
                    if D * x0 + (m << (S_acc + 1)) != c * W_acc:
                        errs += 1
                    key = (x0, j, cur)
                    if key not in seen_pairs and len(witnesses) < 8:
                        seen_pairs.add(key)
                        witnesses.append((x0, j, S_acc, cur, m, D))
                break

    assert errs == 0
    print(f"  {q}x+{c} on odd [3, {max_odd}] (cap={max_steps}): Survivors={surv_total}, SurplusEqErr={errs}")
    for x0, j, S_acc, xj, m, D in witnesses:
        tag = "EXACT CYCLE (m=0)" if m == 0 else f"m={m}"
        print(f"    x0={x0:>5}, j*={j:>2}, S={S_acc:>2}, x_j*={xj:>5}, D={D:>6} -> {tag}")


def run_experiment_2() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 2: Exact Surplus Identity on Sibling First-Dip Survivors")
    print("=" * 80)
    sibling_surplus_scan(100001, 3, 5)
    sibling_surplus_scan(20001, 5, 1)


# ---------------------------------------------------------------------------
# Experiment 3: Exact Surplus Congruence Verification Across Ballot Words (j*=1..13)
# ---------------------------------------------------------------------------

def run_experiment_3() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 3: Exact Surplus Congruence Across All Tight Ballot Words (j*=1..13)")
    print("=" * 80)
    print(
        f"  {'j*':>3} {'S':>3} {'D':>10} {'Words':>7} {'max_m':>6} "
        f"{'CongHits':>9} {'SolveDiscrep':>13} {'MinModDist(mod D)':>18}"
    )

    total_discrep = 0
    for j_star in range(1, 14):
        S = tight_dip_S(j_star, 3)
        p3 = pow(3, j_star)
        D = (1 << S) - p3
        words = cl.tight_first_dip_words(j_star, S)
        mod_2S1 = 1 << (S + 1)

        max_m_seen = 0
        cong_hits = 0
        discrep = 0
        min_dist = D

        for v_seq in words:
            W = 0
            S_acc = 0
            for v in v_seq:
                W = 3 * W + (1 << S_acc)
                S_acc += v
            m_cap = W // mod_2S1
            if m_cap > max_m_seen:
                max_m_seen = m_cap

            cong_x0 = None
            for m in range(m_cap + 1):
                rhs = W - mod_2S1 * m
                rem = rhs % D
                if rem == 0:
                    cand_x0 = rhs // D
                    if cand_x0 >= 1 and (cand_x0 & 1) == 1:
                        cong_x0 = cand_x0
                        cong_hits += 1
                        break
                else:
                    dist = rem if rem <= D - rem else D - rem
                    if dist < min_dist:
                        min_dist = dist

            x0_solve, _, _ = cl.solve_x0_mod(v_seq, 1)
            solve_surv = (x0_solve <= (W // D))
            if (cong_x0 is not None) != solve_surv:
                discrep += 1
            if solve_surv and cong_x0 != x0_solve:
                discrep += 1

        total_discrep += discrep
        dist_str = "0 (hit x0=1)" if cong_hits > 0 else str(min_dist)
        print(
            f"  {j_star:>3} {S:>3} {D:>10} {len(words):>7} {max_m_seen:>6} "
            f"{cong_hits:>9} {discrep:>13} {dist_str:>18}"
        )

    assert total_discrep == 0


# ---------------------------------------------------------------------------
# Experiment 4: NAF Weight-3 Soliton First-Dip Horizon (3x + 1 vs 5x + 1)
# ---------------------------------------------------------------------------

def run_experiment_4() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 4: NAF Weight-3 Soliton First-Dip Horizon (6 <= a <= 30)")
    print("=" * 80)
    seeds = []
    for a in range(6, 31):
        p2a = 1 << a
        for b in range(2, a - 1):
            p2b = 1 << b
            for s1 in (-1, 1):
                for s0 in (-1, 1):
                    x0 = p2a + s1 * p2b + s0
                    assert x0 > 0 and (x0 & 1) == 1
                    seeds.append((a, b, s1, s0, x0))

    print(f"  Generated N={len(seeds)} canonical NAF weight-3 odd integers (6 <= a <= 30):")
    print(
        f"    {'Map':<6} {'Dipped@400':>12} {'Max j*':>8} {'Max(j*/a)':>11} "
        f"{'Mean j*':>9} {'Survivors':>10}"
    )

    for q, c, label in ((3, 1, "3x+1"), (5, 1, "5x+1")):
        dipped = 0
        surv = 0
        max_j = 0
        max_ratio = 0.0
        sum_j = 0
        wit = None

        for a, _, _, _, x0 in seeds:
            cur = x0
            j = 0
            S_acc = 0
            pq = 1
            hit_dip = False
            for _ in range(400):
                j += 1
                y = q * cur + c
                v = v2(y)
                S_acc += v
                pq *= q
                cur = y >> v
                if cur.bit_length() > 600:
                    break
                if (1 << S_acc) > pq:
                    hit_dip = True
                    dipped += 1
                    sum_j += j
                    if j > max_j:
                        max_j = j
                        wit = (x0, a, j, S_acc, cur)
                    if j / float(a) > max_ratio:
                        max_ratio = j / float(a)
                    if cur >= x0:
                        surv += 1
                    break
            if not hit_dip:
                pass

        mean_j = (sum_j / float(dipped)) if dipped > 0 else 0.0
        print(
            f"    {label:<6} {dipped:>4}/{len(seeds):<7} {max_j:>8} {max_ratio:>11.3f} "
            f"{mean_j:>9.2f} {surv:>10}"
        )
        if wit is not None:
            print(f"      max j* witness: x0={wit[0]} (a={wit[1]}, j*={wit[2]}, S={wit[3]}, x_j*={wit[4]})")


def main() -> None:
    t0 = time.time()
    run_experiment_1()
    run_experiment_2()
    run_experiment_3()
    run_experiment_4()
    print("\n" + "=" * 80)
    print(f"ALL 4 STAGE-200 EXPERIMENTS COMPLETED IN {time.time() - t0:.3f}s WITH ZERO ERRORS")
    print("=" * 80)


if __name__ == "__main__":
    main()
