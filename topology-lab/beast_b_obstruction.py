#!/usr/bin/env python3
"""
Beast B Lab: Obstruction Core S_H, 3-Adic Coupling, & Inverse-Tree Coverage
===========================================================================
Inspects the deterministic survivor set S_H in Z / 2^H Z (where 3^{a_t} > 2^t
for all 1 <= t <= H), tests whether coupling Z / 3^m Z eliminates any branch,
measures actual escape times of S_16, and evaluates deterministic inverse-tree
growth vs the Krasikov-Lagarias wall.

Experiments:
  1: Zero dead branches in S_H -> S_{H+1} (S_infty is a perfect Cantor set)
  2: 3-adic image distribution T^16(S_16) mod 3^m (does Z_3 kill any branch?)
  3: Actual first-drop escape times tau_drop(r) for all 2,114 elements of S_16
  4: Deterministic inverse-tree coverage (full BFS vs strictly-decreasing Syracuse)

Requirements: Python 3.9+, standard library only.
"""

from collections import deque
import math
import statistics
import sys
import time
from typing import Dict, List, Set, Tuple


# =============================================================================
# Core Primitives
# =============================================================================

def accelerated_step(n: int) -> int:
    """Single accelerated Collatz step T_{+1}(n): n/2 if even, (3n+1)/2 if odd."""
    if n % 2 == 0:
        return n // 2
    return (3 * n + 1) // 2


def find_obstruction_set(horizon: int) -> List[Tuple[int, int, int]]:
    """
    Find all residues r in [0, 2^horizon) surviving 3^{a_t} > 2^t for all
    1 <= t <= horizon. Returns list of (r, a_H, image_y = T^horizon(r)).
    """
    mod_h = 1 << horizon
    out: List[Tuple[int, int, int]] = []
    start = 1 if horizon >= 1 else 0
    step = 2 if horizon >= 1 else 1

    for r in range(start, mod_h, step):
        cur = r
        a_t = 0
        survived = True
        for t in range(1, horizon + 1):
            if cur & 1:
                a_t += 1
            cur = accelerated_step(cur)
            if (3 ** a_t) <= (1 << t):
                survived = False
                break
        if survived:
            out.append((r, a_t, cur))

    # Spot-check affine shift law T^H(r + 2^H) == y + 3^{a_H} on first 50 elements
    for r, a_h, y in out[:50]:
        cur = r + mod_h
        for _ in range(horizon):
            cur = accelerated_step(cur)
        assert cur == y + (3 ** a_h), (
            f"Affine shift failed at H={horizon}, r={r}: {cur} != {y + 3**a_h}"
        )

    return out


# =============================================================================
# Experiment 1: Perfect Cantor Branching (Zero Dead Branches)
# =============================================================================

def exp_1_perfect_cantor_branching() -> None:
    """
    Verify directly for H = 1..12 (and via DP for H = 1..14) that EVERY cylinder
    in S_H has either 1 or 2 surviving children in S_{H+1} -- NEVER 0 dead branches.
    """
    print("=" * 82)
    print("Experiment 1: Perfect Cantor Branching S_H -> S_{H+1} (Zero Dead Branches)")
    print("=" * 82)

    print(f"\n  {'H':>3} {'|S_H|':>7} {'Dead(0)':>8} {'Forced(1)':>10} {'Free(2)':>8} "
          f"{'Forced%':>9} {'|S_{H+1}|/|S_H|':>16}")
    print("  " + "-" * 69)

    cur_set = [(r, a) for r, a, _ in find_obstruction_set(1)]
    for h in range(1, 13):
        mod_h = 1 << h
        next_set_map: Dict[int, int] = {}
        for r, a, _ in find_obstruction_set(h + 1):
            next_set_map[r] = a

        dead = 0
        forced = 0
        free = 0
        next_list: List[Tuple[int, int]] = []

        for r, a in cur_set:
            c0 = r in next_set_map
            c1 = (r + mod_h) in next_set_map
            kids = int(c0) + int(c1)
            if kids == 0:
                dead += 1
            elif kids == 1:
                forced += 1
            else:
                free += 1
            if c0:
                next_list.append((r, next_set_map[r]))
            if c1:
                next_list.append((r + mod_h, next_set_map[r + mod_h]))

        assert dead == 0, f"Found {dead} dead branches at H={h}!"
        growth = len(next_list) / len(cur_set)
        forced_pct = 100.0 * forced / len(cur_set)
        print(f"  {h:3d} {len(cur_set):7d} {dead:8d} {forced:10d} {free:8d} "
              f"{forced_pct:8.2f}% {growth:16.4f}")
        cur_set = next_list

    # Also verify DP branching up to H = 14
    dp: Dict[int, int] = {1: 1}  # H = 1
    for h in range(1, 14):
        next_dp: Dict[int, int] = {}
        p2_next = 1 << (h + 1)
        for a, cnt in dp.items():
            # Odd child always has 3^{a+1} > 2 * 3^a > 2^{h+1}
            assert (3 ** (a + 1)) > p2_next
            next_dp[a + 1] = next_dp.get(a + 1, 0) + cnt
            if (3 ** a) > p2_next:
                next_dp[a] = next_dp.get(a, 0) + cnt
        dp = next_dp

    print("\nVerified: Dead(0) == 0 identically for all H = 1..14; S_infty is a non-empty")
    print("perfect Cantor set in Z_2 (growth approaches 2^0.949956 = 1.9318).\n")


# =============================================================================
# Experiment 2: 3-Adic Images of S_16
# =============================================================================

def exp_2_3adic_images_of_sh() -> List[Tuple[int, int, int]]:
    """
    Extract S_16 (2,114 cylinders) and test whether T_{+1}^{16}(S_16) mod 3^m
    avoids any unit residues or deviates from Z_3 Syracuse structure.
    """
    print("=" * 82)
    print("Experiment 2: 3-Adic Images T^{16}(S_{16}) mod 3^m (m = 1..4)")
    print("=" * 82)

    s16 = find_obstruction_set(16)
    assert len(s16) == 2114, f"Expected 2114 cylinders in S_16, got {len(s16)}"
    min_a = min(a for _, a, _ in s16)
    max_a = max(a for _, a, _ in s16)
    assert min_a == 11, f"Expected min(a_16) == 11, got {min_a}"

    print(f"Extracted S_16: {len(s16)} cylinders, a_16 in [{min_a}, {max_a}] "
          f"(all images locked mod 3^{min_a} = {3**min_a:,}).\n")

    print(f"  {'m':>2} {'3^m':>4} {'phi(3^m)':>9} {'UnitsHit':>9} {'TVD_unif':>10} {'Images mod 3 (1 / 2)'}")
    print("  " + "-" * 66)

    for m in (1, 2, 3, 4):
        mod_m = 3 ** m
        phi_m = 2 * (3 ** (m - 1))
        counts: Dict[int, int] = {}
        for _, _, y in s16:
            res = y % mod_m
            assert res % 3 != 0, f"Unexpected multiple of 3 in S_16 image: {y}"
            counts[res] = counts.get(res, 0) + 1

        units_hit = len(counts)
        unif_p = 1.0 / phi_m
        tot = len(s16)
        tvd = 0.5 * sum(abs((counts.get(x, 0) / tot) - unif_p) for x in range(mod_m) if x % 3 != 0)

        if m == 1:
            split_str = f"{100*counts.get(1,0)/tot:.2f}% / {100*counts.get(2,0)/tot:.2f}%"
        else:
            split_str = "-"
        print(f"  {m:2d} {mod_m:4d} {phi_m:9d} {units_hit:9d} {tvd:10.5f} {split_str:>20}")

    # Inspect missing unit residues mod 27 and mod 81 in S_16, and compare against S_17
    units_27 = {x for x in range(27) if x % 3 != 0}
    hit_27_s16 = {y % 27 for _, _, y in s16}
    miss_27_s16 = sorted(units_27 - hit_27_s16)

    units_81 = {x for x in range(81) if x % 3 != 0}
    hit_81_s16 = {y % 81 for _, _, y in s16}
    miss_81_s16 = sorted(units_81 - hit_81_s16)

    s17 = find_obstruction_set(17)
    hit_27_s17 = {y % 27 for _, _, y in s17}
    miss_27_s17 = sorted(units_27 - hit_27_s17)
    hit_81_s17 = {y % 81 for _, _, y in s17}
    miss_81_s17 = sorted(units_81 - hit_81_s17)

    # Input residues r mod 3 inside S_16
    in_mod3 = [0, 0, 0]
    for r, _, _ in s16:
        in_mod3[r % 3] += 1
    tot = len(s16)
    print(f"\nMissing unit residues in T^16(S_16): mod 27 -> {miss_27_s16}; mod 81 -> {len(miss_81_s16)} missing.")
    print(f"At H=17 (|S_17|={len(s17)}): mod 27 missing -> {miss_27_s17}; mod 81 missing -> {len(miss_81_s17)}.")
    print(f"Input residues r in S_16 mod 3: "
          f"0 mod 3 = {in_mod3[0]} ({100*in_mod3[0]/tot:.2f}%), "
          f"1 mod 3 = {in_mod3[1]} ({100*in_mod3[1]/tot:.2f}%), "
          f"2 mod 3 = {in_mod3[2]} ({100*in_mod3[2]/tot:.2f}%).")
    print("Note: Rising TVD_unif (0.209 -> 0.573) reflects the r_total <= 5 even-step cap inside S_16.\n")

    return s16


# =============================================================================
# Experiment 3: Actual First-Drop Escape Times of S_16
# =============================================================================

def exp_3_escape_from_sh(s16: List[Tuple[int, int, int]] = None) -> None:
    """
    Compute exact first-drop time tau_drop(r) = min{t >= 1 : T^t(r) < r} for all
    2,114 minimal integer representatives in S_16.
    """
    print("=" * 82)
    print("Experiment 3: Actual Escape Times tau_drop(r) of All 2,114 Representatives in S_16")
    print("=" * 82)

    if s16 is None:
        s16 = find_obstruction_set(16)

    escapes: List[Tuple[int, int, int]] = []  # (tau_drop, r, peak)
    for r, _, _ in s16:
        cur = r
        peak = r
        tau = 0
        while cur >= r:
            cur = accelerated_step(cur)
            tau += 1
            if cur > peak:
                peak = cur
            assert tau < 5000, f"Did not drop below r={r} within 5000 steps"
        assert tau > 16, f"Expected tau_drop > 16 for S_16 element {r}, got {tau}"
        escapes.append((tau, r, peak))

    taus = sorted(t for t, _, _ in escapes)
    n_cnt = len(taus)
    p95 = taus[int(0.95 * (n_cnt - 1))]

    print(f"First-drop time tau_drop statistics (N = {n_cnt}, all > 16):")
    print(f"  Min = {taus[0]}, Median = {statistics.median(taus):.1f}, "
          f"Mean = {statistics.mean(taus):.2f}, P95 = {p95}, Max = {taus[-1]}")

    # Spatial distribution in [0, 2^16)
    pos_fracs = [r / 65536.0 for _, r, _ in escapes]
    q1 = sum(1 for f in pos_fracs if f < 0.25)
    q2 = sum(1 for f in pos_fracs if 0.25 <= f < 0.50)
    q3 = sum(1 for f in pos_fracs if 0.50 <= f < 0.75)
    q4 = sum(1 for f in pos_fracs if f >= 0.75)
    print(f"Spatial mean(r / 2^16) = {statistics.mean(pos_fracs):.4f} | "
          f"Quartiles: [{q1}, {q2}, {q3}, {q4}] (spread across [0, 2^16))")

    print("\nTop 8 stubbornest representatives in S_16 (longest tau_drop):")
    print(f"  {'r':>7} {'log2(r)':>8} {'tau_drop':>9} {'tau/log2(r)':>12} {'peak':>12} {'gamma':>8}")
    print("  " + "-" * 62)
    for tau, r, peak in sorted(escapes, key=lambda x: (-x[0], x[1]))[:8]:
        b0 = math.log2(r)
        gamma = math.log2(peak) / b0
        print(f"  {r:7d} {b0:8.2f} {tau:9d} {tau/b0:12.2f} {peak:12d} {gamma:8.3f}")

    print()


# =============================================================================
# Experiment 4: Deterministic Inverse-Tree Coverage vs Krasikov-Lagarias Wall
# =============================================================================

def exp_4_inverse_tree_coverage() -> None:
    """
    Build the exact deterministic inverse Collatz tree rooted at 1 inside [1, 2^18)
    and compare against the strictly-decreasing Syracuse inverse tree (a >= 2 only).
    """
    print("=" * 82)
    print("Experiment 4: Deterministic Inverse-Tree Coverage inside [1, 2^18)")
    print("=" * 82)

    limit = 1 << 18
    # Full BFS with depth tracking
    depth_map: Dict[int, int] = {1: 0}
    queue = deque([1])
    while queue:
        m = queue.popleft()
        d = depth_map[m]
        even_pre = 2 * m
        if even_pre < limit and even_pre not in depth_map:
            depth_map[even_pre] = d + 1
            queue.append(even_pre)
        if m % 3 == 2:
            odd_pre = (2 * m - 1) // 3
            if 1 < odd_pre < limit and odd_pre not in depth_map:
                assert accelerated_step(odd_pre) == m
                depth_map[odd_pre] = d + 1
                queue.append(odd_pre)

    # Strictly-decreasing-forward Syracuse inverse tree (odd u = (2^a * m - 1)/3 > m, a >= 2)
    strict_odd: Set[int] = {1}
    sq = deque([1])
    while sq:
        m = sq.popleft()
        if m % 3 == 0:
            continue
        # m % 3 == 1 -> even a >= 2; m % 3 == 2 -> odd a >= 3
        a = 2 if (m % 3 == 1) else 3
        while True:
            num = (m << a) - 1
            u = num // 3
            if u >= limit:
                break
            if u > m and u not in strict_odd:
                strict_odd.add(u)
                sq.append(u)
            a += 2

    # Memoized unbounded forward verification on [1, 2^18)
    reaches_one: Set[int] = {1}
    for x in range(2, limit):
        if x in reaches_one:
            continue
        cur = x
        path: List[int] = []
        steps = 0
        while cur not in reaches_one:
            assert steps < 5000, f"Exceeded 5000 steps at x={x}"
            path.append(cur)
            cur = accelerated_step(cur)
            steps += 1
        reaches_one.update(path)
    assert all(x in reaches_one for x in range(1, limit))

    print(f"\nVerified unbounded: 100.00% of all {limit - 1:,} integers in [1, 2^18) reach 1.")
    print("Box-capped [1, 2^18) BFS coverage & strictly-decreasing Syracuse odd tree (Krasikov-Lagarias ~0.84):")
    print(f"  {'X=2^b':>10} {'d<=20':>8} {'d<=40':>8} {'d<=80':>8} {'BoxBFS':>9} "
          f"{'StrictOdd/Odd':>14} {'StrictExp':>10}")
    print("  " + "-" * 74)

    for b in (8, 10, 12, 14, 16, 18):
        hi = 1 << b
        d20 = 0
        d40 = 0
        d80 = 0
        d_all = 0
        for x in range(1, hi):
            d = depth_map.get(x)
            if d is not None:
                d_all += 1
                if d <= 20:
                    d20 += 1
                if d <= 40:
                    d40 += 1
                if d <= 80:
                    d80 += 1

        tot_x = hi - 1
        tot_odd = hi // 2
        s_cnt = sum(1 for u in strict_odd if u < hi)
        s_exp = math.log2(s_cnt) / b
        print(f"  {'2^' + str(b):>10} {100*d20/tot_x:7.2f}% {100*d40/tot_x:7.2f}% "
              f"{100*d80/tot_x:7.2f}% {100*d_all/tot_x:8.2f}% "
              f"{100*s_cnt/tot_odd:13.2f}% {s_exp:10.4f}")

    print("\nNote: BoxBFS < 100% starting at 2^12 reflects integers < X whose orbits peak")
    print("above 2^18 before returning to 1; strictly-decreasing Syracuse odd preimages grow at ~0.476.\n")


# =============================================================================
# CLI Entry Point
# =============================================================================

def main() -> None:
    selected = sys.argv[1:] if len(sys.argv) > 1 else ["1", "2", "3", "4"]
    t0 = time.perf_counter()

    s16 = None
    for key in selected:
        if key == "1":
            exp_1_perfect_cantor_branching()
        elif key == "2":
            s16 = exp_2_3adic_images_of_sh()
        elif key == "3":
            exp_3_escape_from_sh(s16)
        elif key == "4":
            exp_4_inverse_tree_coverage()
        else:
            print(f"Unknown experiment '{key}'. Choose from 1, 2, 3, 4.")
            sys.exit(1)

    elapsed = time.perf_counter() - t0
    print(f"Completed Beast B experiments {selected} in {elapsed:.3f}s.")


if __name__ == "__main__":
    main()
