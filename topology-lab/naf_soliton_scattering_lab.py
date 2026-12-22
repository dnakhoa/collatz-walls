#!/usr/bin/env python3
"""
Stage 201: NAF Weight-3 Soliton Scattering Phase Diagram (x0 = 2^a + s1*2^b + s0)

Experiments:
  1. Sector A (s0=+1) & Sector B1 (2^a + 2^b - 1) Decoupling Theorem (b = 2..25)
  2. Sector B2 (2^a - 2^b - 1) Negative-Cycle Shadowing & Post-Crash Dip (a = 40, 80, 120)
  3. Sibling Test under 5x + 1 (breaking B1 decoupling via diverging +R_+(b))
"""

import time


def v2(n: int) -> int:
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1


def Tqc(x: int, q: int, c: int) -> int:
    y = q * x + c
    return y >> v2(y)


def first_dip(x0: int, q: int = 3, c: int = 1, max_steps: int = 1000) -> tuple:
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
        if cur.bit_length() > 800:
            return False, j, S, cur
        if (1 << S) > pq:
            return True, j, S, cur
    return False, max_steps, S, cur


def classify_3xm1(x0: int) -> int:
    """Return min(cycle) under 3x - 1 for small odd integers x0 >= 1."""
    cur = x0
    path = []
    idx = {}
    while cur not in idx:
        idx[cur] = len(path)
        path.append(cur)
        cur = Tqc(cur, 3, -1)
    return min(path[idx[cur]:])


# ---------------------------------------------------------------------------
# Experiment 1: Sector A & Sector B1 Decoupling Theorem
# ---------------------------------------------------------------------------

def run_experiment_1() -> None:
    print("=" * 80)
    print("EXPERIMENT 1: Sector A (s0=+1) & Sector B1 (2^a + 2^b - 1) Decoupling")
    print("=" * 80)

    # 1A. Sector A: x0 = 2^a +/- 2^b + 1 -> x0 === 1 (mod 4) -> j* == 1
    secA_err = 0
    secA_cnt = 0
    for b in range(2, 21):
        for a in range(b + 2, 41):
            for s1 in (-1, 1):
                x0 = (1 << a) + s1 * (1 << b) + 1
                secA_cnt += 1
                dipped, j_s, _, _ = first_dip(x0, 3, 1, 10)
                if not dipped or j_s != 1:
                    secA_err += 1
    assert secA_err == 0
    print(f"  [1A] Sector A (2^a +/- 2^b + 1): checked {secA_cnt} ints (b=2..20, a<=40): j*==1 Errors={secA_err}")

    # 1B. Sector B1: x0 = 2^a + 2^b - 1 decoupling theorem verification (b = 2..25)
    print("\n  [1B] Sector B1 Decoupling Thresholds (exact j*(2^a+2^b-1) == j_inf+(b) for all a >= S_inf+(b)+1):")
    print(f"    {'b':>3} {'r_b':>4} {'R_+(b)':>14} {'j_inf+':>7} {'a0=S_inf+1':>11} {'a_checked_range':>18} {'Err':>4}")

    total_b1_checks = 0
    total_b1_errs = 0
    show_b = {2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 25}

    for b in range(2, 26):
        three_b = pow(3, b)
        r_b = v2(three_b - 1)
        R_plus = (three_b - 1) >> r_b
        j = b
        S = b + r_b
        z = R_plus
        pq = three_b
        while (1 << S) <= pq:
            y = 3 * z + 1
            v = v2(y)
            S += v
            j += 1
            pq *= 3
            z = y >> v
        j_inf = j
        a0 = S + 1

        errs_b = 0
        for a in range(a0, a0 + 16):
            x0 = (1 << a) + (1 << b) - 1
            dipped, j_s, S_s, x_j = first_dip(x0, 3, 1, j_inf + 10)
            total_b1_checks += 1
            if (not dipped) or j_s != j_inf or S_s != S or x_j >= x0:
                errs_b += 1
                total_b1_errs += 1
        assert errs_b == 0
        if b in show_b:
            print(
                f"    {b:>3} {r_b:>4} {R_plus:>14} {j_inf:>7} {a0:>11} "
                f"[{a0}..{a0+15}]".rjust(18) + f" {errs_b:>4}"
            )

    print(f"  Verified Sector B1 decoupling across ALL b=2..25 ({total_b1_checks} wide integers): Errors={total_b1_errs}")


# ---------------------------------------------------------------------------
# Experiment 2: Sector B2 Negative-Cycle Shadowing & Crash-Dip Scaling
# ---------------------------------------------------------------------------

def run_experiment_2() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 2: Sector B2 (2^a - 2^b - 1) Negative-Cycle Shadowing & Crash")
    print("=" * 80)

    basin_counts = {1: 0, 5: 0, 17: 0}
    r_err = 0
    for b in range(2, 26):
        three_b_p1 = pow(3, b) + 1
        rb_minus = v2(three_b_p1)
        if rb_minus > 2:
            r_err += 1
        Rm = three_b_p1 >> rb_minus
        bm = classify_3xm1(Rm)
        basin_counts[bm] = basin_counts.get(bm, 0) + 1
    assert r_err == 0
    print(f"  [2A] Verified r_b^- <= 2 across b=2..25 (0 errors); +R_-(b) 3x-1 basins: {basin_counts}")

    print("\n  [2B] Sector B2 exact negative-orbit shadow length vs crash-dip time j*:")
    print(
        f"    {'b':>3} {'rb-':>3} {'R_-(b)':>8} {'3x-1Basin':>10} {'a':>4} "
        f"{'ShadowSteps':>12} {'Shad/a':>8} {'j*(x0)':>8} {'j*/a':>7} {'Surv':>5}"
    )

    test_bs = (2, 3, 4, 5, 6, 7, 8, 10, 12)
    surv_b2 = 0
    for b in test_bs:
        three_b = pow(3, b)
        rb_m = v2(three_b + 1)
        Rm = (three_b + 1) >> rb_m
        bm = classify_3xm1(Rm)
        for a in (40, 80, 120):
            x0 = (1 << a) - (1 << b) - 1
            # Trace pre-crash congruent shadow starting at step j = b
            cur = x0
            S_acc = 0
            pq = 1
            # First b steps (up to j = b)
            for step in range(1, b + 1):
                y = 3 * cur + 1
                v = v2(y)
                if step < b:
                    assert v == 1
                else:
                    assert v == 1 + rb_m
                S_acc += v
                pq *= 3
                cur = y >> v
            assert cur == (pq << (a - S_acc)) - Rm

            # Now track exact shadow congruence cur == 3^j * 2^{a - S} - z_j
            z = Rm
            shadow_steps = 0
            j = b
            while True:
                y_z = 3 * z - 1
                vz = v2(y_z)
                next_z = y_z >> vz
                y_x = 3 * cur + 1
                vx = v2(y_x)
                next_x = y_x >> vx
                if vx != vz or (S_acc + vx) >= a:
                    # +2^a crashes into negative shadow here
                    j += 1
                    S_acc += vx
                    pq *= 3
                    cur = next_x
                    break
                assert next_x == ((pq * 3) << (a - S_acc - vx)) - next_z
                shadow_steps += 1
                j += 1
                S_acc += vx
                pq *= 3
                cur = next_x
                z = next_z

            # Finish until first dip 2^S > 3^j
            while (1 << S_acc) <= pq:
                y_x = 3 * cur + 1
                vx = v2(y_x)
                S_acc += vx
                pq *= 3
                cur = y_x >> vx
                j += 1
            if cur >= x0:
                surv_b2 += 1

            if a in (80, 120):
                print(
                    f"    {b:>3} {rb_m:>3} {Rm:>8} {bm:>10} {a:>4} "
                    f"{shadow_steps:>12} {shadow_steps/float(a):>8.3f} "
                    f"{j:>8} {j/float(a):>7.3f} {0 if cur < x0 else 1:>5}"
                )
    assert surv_b2 == 0
    print(f"  Verified 0 first-dip survivors across all {len(test_bs)*3} Sector B2 cases.")


# ---------------------------------------------------------------------------
# Experiment 3: 5x + 1 Sibling Decoupling Test
# ---------------------------------------------------------------------------

def run_experiment_3() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 3: 5x + 1 Sibling Test on Sector B1/B2 Decoupling (a = 40)")
    print("=" * 80)
    for label, sign in (("Sector B1 (2^40 + 2^b - 1)", 1), ("Sector B2 (2^40 - 2^b - 1)", -1)):
        dipped_cnt = 0
        escaped_cnt = 0
        surv_cnt = 0
        for b in range(2, 17):
            x0 = (1 << 40) + sign * (1 << b) - 1
            dipped, _, _, xj = first_dip(x0, 5, 1, 400)
            if dipped:
                dipped_cnt += 1
                if xj >= x0:
                    surv_cnt += 1
            else:
                escaped_cnt += 1
        print(
            f"  {label}: b=2..16 -> Dipped@400={dipped_cnt}/15, "
            f"Escaped(>400 steps or >800 bits)={escaped_cnt}/15, Survivors={surv_cnt}"
        )


def main() -> None:
    t0 = time.time()
    run_experiment_1()
    run_experiment_2()
    run_experiment_3()
    print("\n" + "=" * 80)
    print(f"ALL 3 STAGE-201 NAF SCATTERING EXPERIMENTS COMPLETED IN {time.time() - t0:.3f}s")
    print("=" * 80)


if __name__ == "__main__":
    main()
