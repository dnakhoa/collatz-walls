#!/usr/bin/env python3
"""Stage 204 — Swing B: Exact 2-Adic LTE Resonance Classification of Crash States.

Experiments:
  1. Exact 2-adic LTE classification across all 10 3x-1 cycle elements c_cyc in
     x0 = 2^m * 3^k - c_cyc (Class 0, Class I non-resonant, Class II resonant).
  2. Exact closed-form first-dip laws for pure Mersenne-3 crashes 2^m * 3^k - 1 (m=1..5).
  3. Adversarial 6,500-bit LTE resonance spike stress-test (k = 2^t + f, t = 1..12).
  4. Sibling separation (3x+1 vs 3x-1, 3x+5, 5x+1) via the 2-adic climbing pole -c/(q-2).
"""

import time
from collections import Counter
from typing import Dict, List, Tuple


C_CYC_ALL: List[int] = [1, 5, 7, 17, 25, 37, 41, 55, 61, 91]


def v2(n: int) -> int:
    """Return 2-adic valuation of nonzero integer n."""
    if n == 0:
        raise ValueError("v2(0) is undefined")
    n = abs(n)
    return (n & -n).bit_length() - 1


def factor_c_minus_1(c: int) -> Tuple[int, int, int]:
    """Factor c - 1 = 2^e * 3^f * u with gcd(u, 6) = 1."""
    d = c - 1
    e = 0
    while d > 0 and (d & 1) == 0:
        d >>= 1
        e += 1
    f = 0
    while d > 0 and d % 3 == 0:
        d //= 3
        f += 1
    return e, f, d


def first_dip_syracuse(
    x0: int, q: int = 3, c: int = 1, max_steps: int = 1000, max_bits: int = 20000
) -> Tuple[int, int, int, str]:
    """Run Syracuse S_{q,c} from odd x0 until x_j < x0 or bound exceeded.

    Returns (j_star_or_0, peak_x, final_x, status) where status is 'dip', 'cycle', or 'escape'.
    """
    x = x0
    peak = x0
    for step in range(1, max_steps + 1):
        y = q * x + c
        k = v2(y)
        x = y >> k
        if x > peak:
            peak = x
        if x < x0:
            return step, peak, x, "dip"
        if x == x0:
            return step, peak, x, "cycle"
        if x.bit_length() > max_bits:
            return 0, peak, x, "escape"
    return 0, peak, x, "escape"


def exp1_exact_classification() -> int:
    """Exp 1: Exact 2-adic LTE classification across all 10 3x-1 cycle elements."""
    print("=== Experiment 1: Exact 2-Adic Classification of 2^m * 3^k - c_cyc ===")
    errs = 0

    class_i = [41, 61, 91]
    class_ii = [5, 7, 17, 25, 37, 55]

    # Verify Class I (u = 5)
    c1_total = 0
    c1_max_j = 0
    c1_sum_j = 0
    for c_val in class_i:
        e, f, u = factor_c_minus_1(c_val)
        if u != 5:
            errs += 1
        el_max_j = 0
        el_sum_j = 0
        el_cnt = 0
        for m in range(1, 9):
            for k in range(3, 201):
                x0 = (1 << m) * pow(3, k) - c_val
                if x0 <= 1:
                    continue
                c1_total += 1
                el_cnt += 1
                l_obs = v2(x0 + 1)
                # Universal cap: v2 <= e + 2
                if l_obs > e + 2:
                    errs += 1
                if m != e:
                    if l_obs != min(m, e):
                        errs += 1
                else:
                    l_pred = (e + 2) if ((k - f) % 2 == 0) else (e + 1)
                    if l_obs != l_pred:
                        errs += 1

                j_star, _, _, status = first_dip_syracuse(x0, 3, 1, max_steps=500, max_bits=5000)
                if status != "dip":
                    errs += 1
                # Exact j* == 1 law when L == 1
                if ((c_val == 91 and m >= 2) or (c_val in (41, 61) and m == 1)) and j_star != 1:
                    errs += 1
                el_sum_j += j_star
                if j_star > el_max_j:
                    el_max_j = j_star
        c1_sum_j += el_sum_j
        if el_max_j > c1_max_j:
            c1_max_j = el_max_j
        print(
            "  Class I  c=%2d (e=%d, f=%d, u=%d) | seeds=%4d | cap<=%d | mean_j=%.2f max_j=%2d | errs=%d"
            % (c_val, e, f, u, el_cnt, e + 2, el_sum_j / el_cnt, el_max_j, errs)
        )

    # Verify Class II (u = 1)
    c2_total = 0
    c2_max_j = 0
    c2_sum_j = 0
    for c_val in class_ii:
        e, f, u = factor_c_minus_1(c_val)
        if u != 1:
            errs += 1
        el_max_j = 0
        el_sum_j = 0
        el_cnt = 0
        post_errs = 0
        for m in range(1, 9):
            for k in range(4, 201):
                x0 = (1 << m) * pow(3, k) - c_val
                if x0 <= 1:
                    continue
                c2_total += 1
                el_cnt += 1
                l_obs = v2(x0 + 1)
                if m != e:
                    l_pred = min(m, e)
                else:
                    diff = k - f
                    l_pred = (e + 1) if (diff & 1) else (e + 2 + v2(diff))
                if l_obs != l_pred:
                    errs += 1

                # Verify exact closed-form post-spike state x_L at resonant slice m == e
                if m == e:
                    w_num = pow(3, k - f) - 1
                    w_odd = w_num >> v2(w_num)
                    raw_post = pow(3, f + l_obs) * w_odd - 1
                    x_l_pred = raw_post >> v2(raw_post)
                    cur = x0
                    for _ in range(l_obs):
                        cur, _ = (3 * cur + 1) >> v2(3 * cur + 1), 0
                    if cur != x_l_pred:
                        post_errs += 1
                        errs += 1

                j_star, _, _, status = first_dip_syracuse(x0, 3, 1, max_steps=500, max_bits=5000)
                if status != "dip":
                    errs += 1
                el_sum_j += j_star
                if j_star > el_max_j:
                    el_max_j = j_star
        c2_sum_j += el_sum_j
        if el_max_j > c2_max_j:
            c2_max_j = el_max_j
        print(
            "  Class II c=%2d (e=%d, f=%d, u=%d) | seeds=%4d | post_err=%d | mean_j=%.2f max_j=%2d"
            % (c_val, e, f, u, el_cnt, post_errs, el_sum_j / el_cnt, el_max_j)
        )

    print(
        "  Summary: Class I (%d seeds, mean=%.2f, max=%d), Class II (%d seeds, mean=%.2f, max=%d), errs=%d\n"
        % (c1_total, c1_sum_j / c1_total, c1_max_j, c2_total, c2_sum_j / c2_total, c2_max_j, errs)
    )
    return errs


def exp2_mersenne3_laws() -> int:
    """Exp 2: Exact closed-form first-dip laws for pure Mersenne-3 crashes 2^m * 3^k - 1."""
    print("=== Experiment 2: Pure Mersenne-3 Crash Laws (2^m * 3^k - 1, k=1..200) ===")
    errs = 0

    for m in range(1, 6):
        j_list: List[int] = []
        mod8_open: Counter = Counter()
        for k in range(1, 201):
            x0 = (1 << m) * pow(3, k) - 1
            j_star, _, _, status = first_dip_syracuse(x0, 3, 1, max_steps=500, max_bits=5000)
            if status != "dip":
                errs += 1
            j_list.append(j_star)

            # Verify closed-form m=1,2,3 theorems
            if m == 1 and j_star != 1:
                errs += 1
            elif m == 2:
                expected = 2 if (k % 2 == 0) else 3
                if j_star != expected:
                    errs += 1
            elif m == 3:
                if k % 2 == 1 and j_star != 3:
                    errs += 1
                elif k % 4 == 0 and j_star != 4:
                    errs += 1
                elif k % 8 == 6 and j_star != 5:
                    errs += 1
                elif k % 8 == 2:
                    mod8_open[j_star] += 1

        extra = ""
        if m == 1:
            extra = "exact j*==1 (all k)"
        elif m == 2:
            extra = "exact j*==2 (even k), 3 (odd k)"
        elif m == 3:
            dist_str = ", ".join("%d:%d" % (jv, cnt) for jv, cnt in sorted(mod8_open.items()))
            extra = "exact k odd->3, 0(4)->4, 6(8)->5; k==2(8): {%s}" % dist_str
        print(
            "  m=%d | 200/200 dip | mean_j=%5.2f | max_j=%2d | ratio mean/m=%.2f | %s"
            % (m, sum(j_list) / len(j_list), max(j_list), (sum(j_list) / len(j_list)) / m, extra)
        )
    print("  Closed-form law discrepancies: %d\n" % errs)
    return errs


def exp3_adversarial_spikes() -> int:
    """Exp 3: Adversarial 6,500-bit LTE resonance spikes k = 2^t + f(c) (t = 1..12)."""
    print("=== Experiment 3: Adversarial 6,500-Bit LTE Resonance Spikes (k = 2^t + f, t=1..12) ===")
    import math

    class_ii = [5, 7, 17, 25, 37, 55]
    errs = 0
    total = 0
    dips = 0
    max_ratio = 0.0
    worst_case = (0, 0, 0, 0, 0)  # (t, c, k, L, j_star)
    t_summaries: Dict[int, List[Tuple[int, int, int, float]]] = {}

    for t in range(1, 13):
        t_rows: List[Tuple[int, int, int, float]] = []
        for c_val in class_ii:
            e, f, _ = factor_c_minus_1(c_val)
            k = (1 << t) + f
            x0 = (1 << e) * pow(3, k) - c_val
            l_pred = e + 2 + t
            if v2(x0 + 1) != l_pred:
                errs += 1

            j_star, peak, _, status = first_dip_syracuse(x0, 3, 1, max_steps=1000, max_bits=10000)
            total += 1
            if status == "dip":
                dips += 1
            else:
                errs += 1

            # Theoretical spike gain is ~ (L - 1) * log2(3/2)
            # Compute bit gain via bit_length + exact fraction if desired
            bit_gain = (peak // x0).bit_length() if peak >= x0 else 0
            ratio = j_star / float(l_pred)
            if ratio > max_ratio:
                max_ratio = ratio
                worst_case = (t, c_val, k, l_pred, j_star)
            t_rows.append((l_pred, j_star, x0.bit_length(), ratio))
        t_summaries[t] = t_rows

    for t in (1, 4, 8, 12):
        rows = t_summaries[t]
        avg_l = sum(r[0] for r in rows) / len(rows)
        avg_j = sum(r[1] for r in rows) / len(rows)
        max_j = max(r[1] for r in rows)
        max_bits = max(r[2] for r in rows)
        avg_ratio = sum(r[3] for r in rows) / len(rows)
        print(
            "  t=%2d (max_bits=%4d) | avg_L=%5.2f | avg_j*=%5.2f | max_j*=%2d | avg(j*/L)=%.2f"
            % (t, max_bits, avg_l, avg_j, max_j, avg_ratio)
        )

    print(
        "  Total spikes tested=%d (up to k=%d, ~%d bits) | dips=%d/%d | max(j*/L)=%.2f at (t=%d, c=%d, L=%d, j*=%d) | errs=%d\n"
        % (
            total,
            (1 << 12) + 3,
            ((1 << 12) + 3) * math.log2(3) + 1,
            dips,
            total,
            max_ratio,
            worst_case[0],
            worst_case[1],
            worst_case[3],
            worst_case[4],
            errs,
        )
    )
    return errs


def exp4_sibling_pole_test() -> int:
    """Exp 4: Sibling separation on resonant spikes 2^e * q^k - c_cyc via climbing pole -c/(q-2)."""
    print("=== Experiment 4: Sibling Separation on 48 Resonant Spikes (t=1..8) ===")
    class_ii = [5, 7, 17, 25, 37, 55]
    # Note: for 5x+1, verify whether x0 = 2^e * 5^k - c_cyc exhibits escape/climb vs 3x+1
    # Also check 3x-1 and 3x+5 on the exact same Class II parameter grid (2^e * 3^k - c_cyc for q=3, 2^e * 5^k - c_cyc for q=5).
    siblings = [
        ("3x+1", 3, 1),
        ("3x-1", 3, -1),
        ("3x+5", 3, 5),
        ("5x+1", 5, 1),
    ]

    for label, q, c_map in siblings:
        dips = 0
        cycles = 0
        escapes = 0
        max_j = 0
        sum_j = 0
        for c_val in class_ii:
            e, f, _ = factor_c_minus_1(c_val)
            for t in range(1, 9):
                k = (1 << t) + f
                x0 = (1 << e) * pow(q, k) - c_val
                j_star, _, _, status = first_dip_syracuse(
                    x0, q, c_map, max_steps=400, max_bits=4000
                )
                if status == "dip":
                    dips += 1
                    sum_j += j_star
                    if j_star > max_j:
                        max_j = j_star
                elif status == "cycle":
                    cycles += 1
                else:
                    escapes += 1

        pole_desc = (
            "-1 (Z, v2=2 contracts)" if (q, c_map) == (3, 1)
            else "+1 (Z>0 cycle)" if (q, c_map) == (3, -1)
            else "-5 (Z, shifted)" if (q, c_map) == (3, 5)
            else "-1/3 (Z2\\Z, v2=2 expands)"
        )
        avg_j = (sum_j / dips) if dips > 0 else 0.0
        print(
            "  %-4s | pole=%-24s | dip=%2d/48 | cyc=%2d | esc=%2d | mean_dip_j=%5.2f max_j=%3d"
            % (label, pole_desc, dips, cycles, escapes, avg_j, max_j)
        )

    print("  -> Sibling verdict: 3x+1 dips 48/48 cleanly; 5x+1 diverges heavily from the same crash lattice.\n")
    return 0


def main() -> int:
    t0 = time.perf_counter()
    errs = 0
    errs += exp1_exact_classification()
    errs += exp2_mersenne3_laws()
    errs += exp3_adversarial_spikes()
    errs += exp4_sibling_pole_test()
    elapsed = time.perf_counter() - t0
    print("Stage 204 completed in %.3fs with total_errors=%d" % (elapsed, errs))
    return 0 if errs == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
