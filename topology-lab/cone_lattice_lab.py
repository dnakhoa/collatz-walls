#!/usr/bin/env python3
"""
Stage 198 (Hardened Route 4): Exact Affine z=1 Polyhedral-Cone Collapse &
First-Dip Survival Ceilings in Lambda_c^odd(v).

Experiments:
  1. Exhaustive First-Dip Cone Collapse (j* = 1..11, tightest dip S = ceil(j* log2 3))
  2. Exact affine z=1 feasibility across ALL rotations ((5,8)..(9,14), c=+1 vs c=-1)
  3. Empirical first-dip survival census (odd x0 in [3, 500001] for c=+1, [3, 100001] for c=+5)
  4. Upper-convergent cone-ceiling profile B(j*) = j* * 3^{j*-1} / (2^S - 3^{j*}) for 1 <= j* <= 1000
"""

from itertools import combinations
import math
import time


def v2(n: int) -> int:
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1


def solve_x0_mod(v_seq: tuple, c: int) -> tuple:
    """
    Solve minimal odd x0^{(0)} in [1, 2^{S+1}) realizing odd steps
    x_0 -> x_1 -> ... -> x_T with exact valuations v_seq (x_T odd).
    Returns (x0, W_prefix_list, S_prefix_list).
    """
    T = len(v_seq)
    S_prefix = [0]
    W_prefix = [0]
    for j, vj in enumerate(v_seq, 1):
        S_prev = S_prefix[-1]
        S_prefix.append(S_prev + vj)
        W_prefix.append(3 * W_prefix[-1] + (1 << S_prev))

    S_T = S_prefix[-1]
    W_T = W_prefix[-1]
    mod_2S = 1 << S_T
    inv_3T = pow(pow(3, T, mod_2S), -1, mod_2S)
    x0 = ((-c * W_T) * inv_3T) % mod_2S
    if x0 == 0:
        x0 = mod_2S

    # Shift by 2^{S_T} if x_T happens to be even
    cur = x0
    for vj in v_seq:
        y = 3 * cur + c
        assert (y & ((1 << vj) - 1)) == 0
        cur = y >> vj
    if (cur & 1) == 0:
        x0 += mod_2S

    # Verify all x_0 .. x_T are odd and exact valuations v_seq hold
    cur = x0
    assert (cur & 1) == 1
    for j, vj in enumerate(v_seq):
        y = 3 * cur + c
        assert v2(y) == vj
        cur = y >> vj
        assert (cur & 1) == 1
        assert cur * (1 << S_prefix[j + 1]) == pow(3, j + 1) * x0 + c * W_prefix[j + 1]

    return x0, W_prefix, S_prefix


# ---------------------------------------------------------------------------
# Experiment 1: Exhaustive First-Dip Cone Collapse (j* = 1..11)
# ---------------------------------------------------------------------------

def tight_first_dip_words(j_star: int, S_target: int) -> list:
    """
    Generate all ballot tuples (v_1, ..., v_{j*}) with S_i < ceil(i * log2 3)
    (i.e. 2^{S_i} < 3^i) for 1 <= i < j*, and sum = S_target.
    """
    pow3 = [pow(3, i) for i in range(j_star + 1)]
    words = []
    cur = []

    def dfs(idx: int, s_acc: int) -> None:
        if idx == j_star - 1:
            v_last = S_target - s_acc
            if v_last >= 1:
                cur.append(v_last)
                words.append(tuple(cur))
                cur.pop()
            return
        next_step = idx + 1  # step in 1 .. j_star - 1
        rem_steps = j_star - next_step
        max_s_allowed = S_target - rem_steps
        limit_3 = pow3[next_step]
        v = 1
        while s_acc + v <= max_s_allowed and (1 << (s_acc + v)) < limit_3:
            cur.append(v)
            dfs(next_step, s_acc + v)
            cur.pop()
            v += 1

    dfs(0, 0)
    return words


def run_experiment_1() -> None:
    print("=" * 80)
    print("EXPERIMENT 1: Exhaustive First-Dip Cone Collapse (j* = 1..11, Tightest Dip)")
    print("=" * 80)
    print(
        f"  {'j*':>3} {'S':>3} {'D=2^S-3^j*':>12} {'Words':>7} {'max U_j*':>12} "
        f"{'mean(U)/2^(S+1)':>16} {'Surv':>5}"
    )

    p3 = 1
    S = 0
    for j_star in range(1, 12):
        p3 *= 3
        while (1 << S) <= p3:
            S += 1
        D = (1 << S) - p3
        words = tight_first_dip_words(j_star, S)
        pow3_prev = p3 // 3
        bound_W = j_star * pow3_prev
        mod_full = 1 << (S + 1)

        max_U = 0
        sum_U = 0
        survivors = []

        for v_seq in words:
            x0, W_pref, _ = solve_x0_mod(v_seq, 1)
            Wj = W_pref[-1]
            Uj = Wj // D
            assert Wj <= bound_W
            assert Uj <= pow3_prev
            assert Uj * 3 < (1 << S)
            if Uj > max_U:
                max_U = Uj
            sum_U += Uj
            if x0 <= Uj:
                xj = (p3 * x0 + Wj) >> S
                assert xj >= x0
                survivors.append((x0, xj, Uj, v_seq))

        mean_ratio = (sum_U / float(len(words))) / float(mod_full)
        print(
            f"  {j_star:>3} {S:>3} {D:>12} {len(words):>7} {max_U:>12} "
            f"{mean_ratio:>16.6f} {len(survivors):>5}"
        )
        for sx0, sxj, sU, sv in survivors[:4]:
            print(f"      -> survivor x0={sx0} -> x_{j_star}={sxj} (U={sU}, v={sv})")
        if len(survivors) > 4:
            print(f"      -> ... ({len(survivors) - 4} more survivors)")


# ---------------------------------------------------------------------------
# Experiment 2: Exact Affine z=1 Cone Feasibility Across All Rotations
# ---------------------------------------------------------------------------

def run_experiment_2() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 2: Exact Affine z=1 Feasibility Across ALL Rotations (c=+1 vs -1)")
    print("=" * 80)
    print(
        f"  {'(T,S)':<7} {'Comps':>6} {'Dipping':>8} {'Dip(+1)':>8} {'Dip(-1)':>8} | "
        f"{'AllNonDip':>10} {'ND(+1)':>7} {'ND(-1 k=0)':>11} {'min x0(-1)':>12}"
    )

    for T, S in ((5, 8), (6, 10), (7, 11), (8, 13), (9, 14)):
        pow3 = [pow(3, j) for j in range(T + 1)]
        comps = 0
        dip_cnt = 0
        dip_ok_p1 = 0
        dip_ok_m1 = 0
        nd_cnt = 0
        nd_ok_p1 = 0
        nd_k0_m1 = 0
        min_x0_m1 = None

        for comb in combinations(range(1, S), T - 1):
            S_seq = (0,) + comb
            v_seq = tuple(
                (S_seq[j + 1] - S_seq[j]) if j + 1 < T else (S - S_seq[j])
                for j in range(T)
            )
            comps += 1

            # Check prefix dips 2^{S_j} > 3^j
            S_acc = 0
            has_dip = False
            for j, vj in enumerate(v_seq, 1):
                S_acc += vj
                if (1 << S_acc) > pow3[j]:
                    has_dip = True
                    break

            if has_dip:
                dip_cnt += 1
                # c = -1 is strictly impossible whenever any step dips
                x0_m1, W_pref, S_pref = solve_x0_mod(v_seq, -1)
                for k_test in (0, 1):
                    xk = x0_m1 + k_test * (1 << (S + 1))
                    ok_m1 = True
                    for j in range(1, T + 1):
                        if (pow3[j] * xk - W_pref[j]) < (xk << S_pref[j]):
                            ok_m1 = False
                            break
                    assert not ok_m1
                dip_ok_m1 += 0

                # c = +1: k=0 unique possibility; check x0 <= U_min
                x0_p1, W_pref_p, S_pref_p = solve_x0_mod(v_seq, 1)
                u_min = None
                for j in range(1, T + 1):
                    den = (1 << S_pref_p[j]) - pow3[j]
                    if den > 0:
                        u_val = W_pref_p[j] // den
                        if u_min is None or u_val < u_min:
                            u_min = u_val
                assert u_min is not None
                if x0_p1 <= u_min:
                    dip_ok_p1 += 1
                    for j in range(1, T + 1):
                        assert (pow3[j] * x0_p1 + W_pref_p[j]) >= (x0_p1 << S_pref_p[j])
            else:
                nd_cnt += 1
                # c = +1: unconstrained (all k >= 0 feasible)
                x0_p1, W_pref_p, S_pref_p = solve_x0_mod(v_seq, 1)
                assert all((pow3[j] * x0_p1 + W_pref_p[j]) >= (x0_p1 << S_pref_p[j]) for j in range(1, T + 1))
                nd_ok_p1 += 1

                # c = -1: lower bound L_max = max_j ceil(W_j / (3^j - 2^{S_j}))
                x0_m1, W_pref_m, S_pref_m = solve_x0_mod(v_seq, -1)
                l_max = 1
                for j in range(1, T + 1):
                    den = pow3[j] - (1 << S_pref_m[j])
                    assert den > 0
                    lj = (W_pref_m[j] + den - 1) // den
                    if lj > l_max:
                        l_max = lj
                mod_full = 1 << (S + 1)
                if x0_m1 >= l_max:
                    nd_k0_m1 += 1
                    best_x0 = x0_m1
                else:
                    k_need = (l_max - x0_m1 + mod_full - 1) // mod_full
                    best_x0 = x0_m1 + k_need * mod_full
                if min_x0_m1 is None or best_x0 < min_x0_m1:
                    min_x0_m1 = best_x0

        s_min_m1 = str(min_x0_m1) if min_x0_m1 is not None else "-"
        print(
            f"  ({T},{S})  {comps:>6} {dip_cnt:>8} {dip_ok_p1:>8} {dip_ok_m1:>8} | "
            f"{nd_cnt:>10} {nd_ok_p1:>7} {nd_k0_m1:>11} {s_min_m1:>12}"
        )


# ---------------------------------------------------------------------------
# Experiment 3: Empirical First-Dip Survival Census (c = +1 & c = +5)
# ---------------------------------------------------------------------------

def run_first_dip_census(max_odd: int, c: int) -> None:
    n_tot = (max_odd - 1) // 2
    surv_cnt = 0
    formula_err = 0
    max_ratio_x = 0.0
    max_ratio_u = 0.0
    max_x_wit = None
    max_u_wit = None
    max_j_star = 0

    for x0 in range(3, max_odd + 1, 2):
        cur = x0
        j = 0
        S_acc = 0
        W_acc = 0
        p3 = 1
        while True:
            j += 1
            y = 3 * cur + c
            v = v2(y)
            W_acc = 3 * W_acc + (1 << S_acc)
            S_acc += v
            p3 *= 3
            cur = y >> v
            D = (1 << S_acc) - p3
            if D > 0:
                U_val = (c * W_acc) // D
                is_surv = cur >= x0
                if is_surv != (x0 <= U_val):
                    formula_err += 1
                if j > max_j_star:
                    max_j_star = j
                if is_surv:
                    surv_cnt += 1
                    rx = cur / float(x0)
                    ru = U_val / float(x0)
                    if rx > max_ratio_x:
                        max_ratio_x = rx
                        max_x_wit = (x0, j, S_acc, cur, U_val)
                    if ru > max_ratio_u:
                        max_ratio_u = ru
                        max_u_wit = (x0, j, S_acc, cur, U_val)
                break
            else:
                # Positivity guarantee: before first dip (c > 0), orbit cannot drop below x0
                assert cur > x0

    assert formula_err == 0
    print(
        f"  c=+{c} on odd [3, {max_odd}] (N={n_tot}): "
        f"Survivors={surv_cnt} ({100.0 * surv_cnt / n_tot:.4f}%), FormulaErr={formula_err}, Max j*={max_j_star}"
    )
    if max_x_wit is not None:
        print(
            f"    max(x_j*/x0) = {max_ratio_x:.4f} at x0={max_x_wit[0]} "
            f"(j*={max_x_wit[1]}, S={max_x_wit[2]}, x_j*={max_x_wit[3]}, U={max_x_wit[4]})"
        )
    if max_u_wit is not None:
        print(
            f"    max(U_j*/x0) = {max_ratio_u:.4f} at x0={max_u_wit[0]} "
            f"(j*={max_u_wit[1]}, S={max_u_wit[2]}, x_j*={max_u_wit[3]}, U={max_u_wit[4]})"
        )


def run_experiment_3() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 3: Empirical First-Dip Cone Survival Census (c=+1 vs c=+5)")
    print("=" * 80)
    run_first_dip_census(500001, 1)
    run_first_dip_census(100001, 5)


# ---------------------------------------------------------------------------
# Experiment 4: Upper-Convergent Cone-Ceiling Profile (1 <= j* <= 1000)
# ---------------------------------------------------------------------------

def run_experiment_4() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 4: Upper-Convergent First-Dip Ceiling B(j*) (1 <= j* <= 1000)")
    print("=" * 80)
    print(
        f"  {'j*':>5} {'S':>5} {'log10(3^{j*-1}/D)':>19} {'log10(B(j*))':>13} "
        f"{'log10(2^{S+1})':>15} {'log10(B/2^{S+1})':>17}"
    )

    p3 = 1
    S = 0
    best_num = -1
    best_den = 1
    log10 = math.log(10.0)

    for j_star in range(1, 1001):
        p3_prev = p3
        p3 *= 3
        while (1 << S) <= p3:
            S += 1
        D = (1 << S) - p3
        assert D >= j_star  # Theorem A1 regime check

        # Check record in exact rational p3_prev / D = B(j*) / j*
        if best_num < 0 or p3_prev * best_den > best_num * D:
            best_num = p3_prev
            best_den = D
            log10_ratio = (math.log(p3_prev) - math.log(D)) / log10
            log10_B = (math.log(j_star) + math.log(p3_prev) - math.log(D)) / log10
            log10_mod = (S + 1) * math.log(2.0) / log10
            log10_win = log10_B - log10_mod
            print(
                f"  {j_star:>5} {S:>5} {log10_ratio:>19.4f} {log10_B:>13.4f} "
                f"{log10_mod:>15.4f} {log10_win:>17.4f}"
            )


def main() -> None:
    t0 = time.time()
    run_experiment_1()
    run_experiment_2()
    run_experiment_3()
    run_experiment_4()
    print("\n" + "=" * 80)
    print(f"ALL 4 ROUTE-4 CONE EXPERIMENTS COMPLETED IN {time.time() - t0:.3f}s")
    print("=" * 80)


if __name__ == "__main__":
    main()
