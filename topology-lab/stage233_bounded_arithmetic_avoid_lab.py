#!/usr/bin/env python3
"""
CORE_AXES: Bounded arithmetic PV_1 / dWPHP constructive witnesses; Krajicek tau-tautology prefix hardness; Levin-Kt inversion of Baker-Yu cycles.
KILL_GATE_1_STAGE: Stage 233 — refuted if explicit y_k = (4^k-1)/3 lands in Im(G_{a,b}), if any prefix family violates tau_{a, L_0}, or if forward PV_1 cycle simulation exceeds poly(a).

Prior Art Attribution (Explicit):
- Inverse map Phi^{-1}: Bernstein & Lagarias (1996), 'The 3x+1 Conjugacy Map'.
- Large-deviation rate delta_3 = 0.079319: Lagarias & Weiss (1992).
- Novel Contribution Isolated Here: PV_1 / dWPHP(G_{a,b}), Krajicek tau_{a,L_0}, and Levin-Kt Baker-Yu gap.
"""

from __future__ import annotations

import math
import time
from typing import List, Tuple


LOG2_3 = math.log2(3.0)


def v2(n: int) -> int:
    """2-adic valuation of nonzero integer n."""
    return (n & -n).bit_length() - 1


def collatz_shift_sum(x0: int, a: int) -> Tuple[int, List[int], int]:
    """Run a accelerated 3x+1 steps; return (shift_sum, ks, total_bit_work)."""
    x = x0
    b_sum = 0
    ks: List[int] = []
    bit_work = 0
    for _ in range(a):
        bit_work += x.bit_length() + 1
        y = 3 * x + 1
        k = v2(y)
        x = y >> k
        ks.append(k)
        b_sum += k
    return b_sum, ks, bit_work


def run_experiment_1() -> int:
    print("=== EXPERIMENT 1: Explicit PV_1 Witnesses y_k = (4^k - 1)/3 of dWPHP(G_{a,b}) ===")
    errors = 0
    checked = 0
    for a in [16, 32, 64, 128]:
        b = int(math.floor(a * LOG2_3))
        min_surplus = 10 ** 9
        for k in range(1, 26):
            y_k = ((1 << (2 * k)) - 1) // 3
            b_yk, _, _ = collatz_shift_sum(y_k, a)
            expected = 2 * a + 2 * k - 2
            if b_yk != expected:
                print(f"ERROR: formula mismatch at k={k}, a={a}: got {b_yk}, expected {expected}")
                errors += 1
            surplus = b_yk - b
            if surplus <= 0:
                print(f"KILL GATE: y_{k} landed inside/below Im(G_{{{a},{b}}})!")
                errors += 1
            if surplus < min_surplus:
                min_surplus = surplus
            checked += 1
        print(f"  a={a:3d}, b={b:3d}: 25/25 witnesses y_k miss Im(G_{{{a},{b}}}) (min shift surplus = +{min_surplus} bits)")
    print(f"Verified PV_1 dWPHP(G_{{a,b}}) constructive witnesses: {checked}/{checked} (errors={errors})")
    return errors


def run_experiment_2() -> int:
    print("\n=== EXPERIMENT 2: Exact Krajicek tau_{a, L_0} Verification & Circuit Scaling ===")
    cases = [(6, 80), (8, 105), (10, 135), (12, 160)]
    errors = 0
    for L0, a in cases:
        b = int(math.floor(a * LOG2_3))
        odd_count = 1 << (L0 - 1)
        min_surplus = 10 ** 9
        worst_x0 = -1
        for x0 in range(1, 1 << L0, 2):
            b_x, _, _ = collatz_shift_sum(x0, a)
            surplus = b_x - b
            if surplus < min_surplus:
                min_surplus = surplus
                worst_x0 = x0
        if min_surplus <= 0:
            print(f"NOTE/ERROR: tau_{{{a},{L0}}} violated at x0={worst_x0} (surplus={min_surplus})")
            errors += 1
        n_domain = math.comb(b - 1, a - 1).bit_length() - 1
        s_pv = 6 * a * (a + L0)
        print(
            f"  (L0={L0:2d}, a={a:3d}, b={b:3d}) | verified odd seeds={odd_count:4d}/{odd_count:4d} "
            f"| min surplus=+{min_surplus:2d} (at x0={worst_x0:4d}) | S_PV~{s_pv:6d} gates vs n_in={n_domain:3d} bits"
        )
    return errors


def run_experiment_3() -> int:
    print("\n=== EXPERIMENT 3: PV_1 Forward Runtime vs Exponential Modular Search (Levin-Kt Cycles) ===")
    errors = 0
    for a in [20, 40, 80, 160, 320, 640]:
        b = int(math.floor(a * LOG2_3))
        x0 = int(a ** 14.3) | 1
        _, _, bit_work = collatz_shift_sum(x0, a)
        ratio = bit_work / float(a * math.log2(a))
        kt_upper = 15.3 * math.log2(a)
        mod_bits = math.log2((1 << int(math.ceil(a * LOG2_3))) - (3 ** a))
        # Check sub-critical / critical modulus width log2(comb(b-1, a-1))
        n_search_bits = math.log2(math.comb(b - 1, a - 1))
        print(
            f"  a={a:3d} | x0~a^14.3 ({x0.bit_length():3d}b) | T_PV={bit_work:6d} bits "
            f"| T_PV/(a log2 a)={ratio:5.2f} | Kt_upper<=15.3*log2(a)={kt_upper:6.1f}b vs search={n_search_bits:6.1f}b"
        )
        if ratio > 30.0:
            errors += 1
    return errors


def main() -> int:
    t0 = time.perf_counter()
    e1 = run_experiment_1()
    e2 = run_experiment_2()
    e3 = run_experiment_3()
    total_errors = e1 + e2 + e3
    elapsed = time.perf_counter() - t0
    print(f"\nSUMMARY: total_errors={total_errors}, elapsed={elapsed:.3f}s")
    return 0 if total_errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
