#!/usr/bin/env python3
"""
mahler_ifs_lab.py — Pushing Beast B & Beast A (L -> inf) Beyond the Tao Wall
==============================================================================

Implements four numerical + exact experiments probing the Mahler 3/2 Z-number
obstruction, the 3-adic IFS Cantor attractor K_{1,2}, exhaustive {1,2}-cycle
bounds + Markov generating polynomials, and the Furstenberg 2D vs 1D gap:

  Exp 1 : Exact Collatz <-> Generalized Mahler Z-Number Equivalence &
          Flatto-Lagarias-Pollington (FLP) Dispersion (>= 1/3)
  Exp 2 : Exact 3-Adic IFS Cantor Set K_{1,2} in Z_3, Sign-Asymmetry,
          & Coupled Z_2 x Z_3 CRT Density (1/2)^k
  Exp 3 : Exhaustive {1,2}-Cycle Scan up to (17, 27) & DP-Verified
          {1,2}-Restricted Markov Witnesses
  Exp 4 : Furstenberg x2,x3 2D Semigroup vs 1D Syracuse / Mahler Orbit
          Weyl Discrepancy & Invariance Gap on T = R/Z

Usage:
  python3 topology-lab/mahler_ifs_lab.py          # run all experiments
  python3 topology-lab/mahler_ifs_lab.py 1 3      # run specific experiments

Python 3.9.6+ compatible, standard library only.
"""

from __future__ import annotations

import cmath
from decimal import Decimal, getcontext
from fractions import Fraction
import itertools
import math
import sys
import time
from typing import Dict, List, Optional, Set, Tuple


# ---------------------------------------------------------------------------
# Shared Helpers
# ---------------------------------------------------------------------------

def collatz_parity_prefix(x0: int) -> Tuple[List[int], List[int], int]:
    """
    Generate accelerated Collatz trajectory T_acc(x) = (3x+1)/2 if odd else x/2
    until the first time x_t < x0 (stopping time sigma(x0)).
    Returns (xs, ps, stopping_time), where len(xs) = stopping_time + 1 and
    len(ps) = stopping_time.
    """
    xs = [x0]
    ps: List[int] = []
    x = x0
    while True:
        p = x & 1
        ps.append(p)
        x = (3 * x + 1) // 2 if p else x // 2
        xs.append(x)
        if x < x0:
            break
    return xs, ps, len(ps)


def longest_supercritical_horizon(ps: List[int]) -> Tuple[int, int, int]:
    """
    Find the longest prefix 0 < H <= len(ps) such that 3^{a_H} > 2^H.
    Returns (H, a_H, 3^{a_H} - 2^H).
    """
    a = 0
    best = (0, 0, 0)
    for t, p in enumerate(ps, start=1):
        a += p
        diff = pow(3, a) - pow(2, t)
        if diff > 0:
            best = (t, a, diff)
    return best


def periodic_phi_R(word: List[int]) -> Fraction:
    """
    Exact rational value of Phi_R(word^inf) = N_H / (3^{a_H} - 2^H)
    for a periodic parity word with 3^{a_H} > 2^H.
    Here N_H = sum_{j=0}^{H-1} p_j * 2^j * 3^{a_H - 1 - a_j}.
    """
    H = len(word)
    a_H = sum(word)
    denom = pow(3, a_H) - pow(2, H)
    if denom <= 0:
        raise ValueError("Word is not super-critical: 3^{a_H} <= 2^H")
    num = 0
    a_j = 0
    for j, p in enumerate(word):
        if p:
            num += pow(2, j) * pow(3, a_H - 1 - a_j)
        a_j += p
    return Fraction(num, denom)


def syracuse_step(x: int) -> Tuple[int, int]:
    """Single Syracuse step on odd integer x -> (x_next, v_2(3x+1))."""
    val = 3 * x + 1
    v = 0
    while (val & 1) == 0:
        val >>= 1
        v += 1
    return val, v


def weyl_discrepancy(samples: List[float]) -> float:
    """
    Exact Kolmogorov-Smirnov / star discrepancy D*_N against Uniform[0, 1):
      D*_N = max_{0 <= i < N} max((i+1)/N - s_(i), s_(i) - i/N).
    """
    n = len(samples)
    if n == 0:
        return 0.0
    s = sorted(samples)
    best = 0.0
    for i, val in enumerate(s):
        d1 = (i + 1) / n - val
        d2 = val - i / n
        if d1 > best:
            best = d1
        if d2 > best:
            best = d2
    return best


def wasserstein1_sorted(a_sorted: List[float], b_sorted: List[float]) -> float:
    """
    1D Wasserstein-1 distance between two equal-size empirical measures on [0,1)
    approximated via linear order statistics mean |a_(i) - b_(i)|.
    (Valid since both samples are sorted empirical quantile functions of size N.)
    """
    n = len(a_sorted)
    if n == 0 or len(b_sorted) != n:
        raise ValueError("Samples must have identical positive length")
    return sum(abs(x - y) for x, y in zip(a_sorted, b_sorted)) / n


# ---------------------------------------------------------------------------
# Experiment 1: Exact Collatz <-> Generalized Mahler Z-Number & FLP
# ---------------------------------------------------------------------------

def run_exp1() -> None:
    print("=" * 78)
    print("EXP 1: COLLATZ <-> GENERALIZED MAHLER Z-NUMBER & FLP DISPERSION")
    print("=" * 78)

    test_seeds = [3, 27, 703, 35655]
    print(f"Testing exact Mahler parity identity on periodic super-critical completions:")
    print(f"{'x0':>8} {'sig':>5} {'H':>5} {'a_H':>5} {'Phi_R(p^inf)':>18} {'MaxFracErr':>12} {'ParityErrs':>10}")

    alpha_examples: Dict[str, Decimal] = {}
    for x0 in test_seeds:
        xs, ps, sig = collatz_parity_prefix(x0)
        H, a_H, diff = longest_supercritical_horizon(ps)
        assert H > 0 and diff > 0, f"Expected super-critical prefix for x0={x0}"
        word = ps[:H]
        phi0 = periodic_phi_R(word)
        alpha0 = Fraction(x0) + phi0

        # Track alpha_t = (3^{a_t}/2^t) * alpha0 and shifted word sigma^t(word^inf)
        max_frac_err = Fraction(0)
        parity_errs = 0
        a_t = 0
        for t in range(H):
            shifted = word[t:] + word[:t]
            phi_t = periodic_phi_R(shifted)
            alpha_t = alpha0 * Fraction(pow(3, a_t), pow(2, t))
            frac_alpha_t = alpha_t - (alpha_t.numerator // alpha_t.denominator)
            frac_phi_t = phi_t - (phi_t.numerator // phi_t.denominator)
            err = abs(frac_alpha_t - frac_phi_t)
            if err > max_frac_err:
                max_frac_err = err

            # Check Mahler integer reconstruction:
            # x_t = floor(alpha_t) - floor(phi_t)
            floor_alpha = alpha_t.numerator // alpha_t.denominator
            M_t = phi_t.numerator // phi_t.denominator
            reconstructed_xt = floor_alpha - M_t
            assert reconstructed_xt == xs[t], (
                f"x_t mismatch at x0={x0}, t={t}: {reconstructed_xt} != {xs[t]}"
            )

            # Check parity formula:
            # p_t = (M_t + 1_{[1/2,1)}({alpha_t / 2})) mod 2
            half_alpha = alpha_t / 2
            frac_half = half_alpha - (half_alpha.numerator // half_alpha.denominator)
            half_bit = 1 if frac_half >= Fraction(1, 2) else 0
            pred_parity = (M_t + half_bit) & 1
            if pred_parity != word[t]:
                parity_errs += 1

            a_t += word[t]

        assert max_frac_err == 0, f"Non-zero fractional error: {max_frac_err}"
        assert parity_errs == 0, f"Parity reconstruction errors: {parity_errs}"

        phi_float = float(phi0)
        print(
            f"{x0:>8d} {sig:>5d} {H:>5d} {a_H:>5d} "
            f"{phi_float:>18.10f} {float(max_frac_err):>12.2e} {parity_errs:>10d}"
        )
        if x0 in (27, 703):
            # High-precision Decimal representation for FLP test
            getcontext().prec = 220
            alpha_examples[f"x0={x0}+Phi"] = Decimal(alpha0.numerator) / Decimal(alpha0.denominator)

    # Check FLP (Flatto-Lagarias-Pollington 1995) dispersion theorem on {alpha * (3/2)^n}:
    # max {alpha*(3/2)^n} - min {alpha*(3/2)^n} >= 1/3 for all alpha > 0
    getcontext().prec = 220
    one = Decimal(1)
    ratio = Decimal(3) / Decimal(2)
    pi_dec = Decimal(
        "3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679"
    )
    e_dec = Decimal(1).exp()
    sqrt2_dec = Decimal(2).sqrt()

    flp_targets: List[Tuple[str, Decimal]] = [
        ("sqrt(2)", sqrt2_dec),
        ("pi", pi_dec),
        ("e", e_dec),
        ("2^71 + 3", Decimal(pow(2, 71) + 3)),
        ("1000001/17", Decimal(1000001) / Decimal(17)),
    ]
    for label, val in alpha_examples.items():
        flp_targets.append((label, val))

    N_flp = 200
    print(f"\nFLP Dispersion Test on {{alpha * (3/2)^n}} for 0 <= n <= {N_flp} (bound >= 1/3 = 0.333333...):")
    print(f"{'alpha':>16} {'min{.}':>12} {'max{.}':>12} {'span':>12} {'frac(<1/2)':>12} {'FLP >= 1/3':>12}")
    for label, alpha in flp_targets:
        cur = alpha
        mn = 1.0
        mx = 0.0
        lt_half = 0
        for _ in range(N_flp + 1):
            frac = float(cur - int(cur))
            if frac < mn:
                mn = frac
            if frac > mx:
                mx = frac
            if frac < 0.5:
                lt_half += 1
            cur *= ratio
        span = mx - mn
        assert span >= 1.0 / 3.0 - 1e-12, f"FLP violation on {label}: {span}"
        print(
            f"{label:>16} {mn:>12.8f} {mx:>12.8f} {span:>12.8f} "
            f"{lt_half / (N_flp + 1):>12.4f} {'PASS':>12}"
        )

    # Also test exact Z-number survival rate of pure {alpha*(3/2)^n} < 1/2 across 4000 seeds in [1, 2)
    # Count longest initial run where {(alpha)*(3/2)^n} < 1/2
    run_counts = 0
    max_run = 0
    sample_M = 4096
    for i in range(sample_M):
        a_val = Decimal(1) + Decimal(2 * i + 1) / Decimal(2 * sample_M)
        run = 0
        cur = a_val
        for _ in range(40):
            if float(cur - int(cur)) < 0.5:
                run += 1
                cur *= ratio
            else:
                break
        if run > max_run:
            max_run = run
        run_counts += run
    print(
        f"\nPure Mahler Z-run (<1/2) on {sample_M} odd-dyadic seeds in [1,2): "
        f"mean_run={run_counts / sample_M:.4f}, max_run={max_run} (exp ~ 1.0000)"
    )
    print("Exp 1 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 2: Exact 3-Adic IFS Cantor Set K_{1,2}, Sign-Asymmetry & CRT
# ---------------------------------------------------------------------------

def run_exp2() -> None:
    print("=" * 78)
    print("EXP 2: 3-ADIC IFS CANTOR SET K_{1,2}, SIGN-ASYMMETRY, & CRT (1/2)^k")
    print("=" * 78)

    dim_h = math.log(2) / math.log(3)
    print(f"IFS maps on Z_3: f_1(y) = (3y+1)/2 (fixed pt -1), f_2(y) = (3y+1)/4 (fixed pt +1)")
    print(f"Exact Hausdorff / box dimension: log(2)/log(3) = {dim_h:.10f}\n")

    print(
        f"{'k':>3} {'3^k':>10} {'|K_k|=2^k':>12} {'Haar_3':>12} "
        f"{'|K_k & -K_k|':>13} {'SymRatio':>12} {'Has{+1,-1}':>12}"
    )

    k_sets: Dict[int, Set[int]] = {}
    # Iterate IFS from seed set {1} mod 3^k? Actually let's build K_k recursively by iterating
    # S_0 = {0}, S_t = {f_1(y), f_2(y) mod 3^k : y in S_{t-1}} for k steps!
    for k in range(1, 12):
        mod3 = pow(3, k)
        inv2 = pow(2, -1, mod3)
        inv4 = pow(4, -1, mod3)
        S: Set[int] = {1 % mod3}
        for _ in range(k):
            nxt: Set[int] = set()
            for y in S:
                val = (3 * y + 1) % mod3
                nxt.add((val * inv2) % mod3)
                nxt.add((val * inv4) % mod3)
            S = nxt
        assert len(S) == pow(2, k), f"Expected 2^{k} elements, got {len(S)}"

        # Verify independence of initial seed (check starting from {2} or {0})
        if k <= 7:
            S_alt: Set[int] = {0}
            for _ in range(k):
                nxt_alt: Set[int] = set()
                for y in S_alt:
                    val = (3 * y + 1) % mod3
                    nxt_alt.add((val * inv2) % mod3)
                    nxt_alt.add((val * inv4) % mod3)
                S_alt = nxt_alt
            assert S_alt == S, f"K_{k} depended on seed!"

        neg_S = {(-y) % mod3 for y in S}
        inter = S & neg_S
        has_pm1 = (1 % mod3 in S) and ((mod3 - 1) in S)
        assert has_pm1
        haar3 = len(S) / mod3
        sym_ratio = len(inter) / len(S)
        k_sets[k] = S
        print(
            f"{k:>3d} {mod3:>10d} {len(S):>12d} {haar3:>12.8f} "
            f"{len(inter):>13d} {sym_ratio:>12.8f} {str(has_pm1):>12}"
        )

    # Check exact coupled Z_2 x Z_3 CRT survival & IFS capture
    print(f"\nCoupled Z_2 x Z_3 CRT Density Verification (2-adic {{1,2}}-filter x 3-adic K_{{1,2}}):")
    print(
        f"{'k':>3} {'Exact 2-adic':>14} {'(3/4)^k':>12} "
        f"{'K_k HitRate':>13} {'EmpCRT (<=2e5)':>16} {'(1/2)^k':>12}"
    )

    N_sample = 200000
    odd_sample = list(range(1, N_sample, 2))
    total_odd = len(odd_sample)

    for k in range(1, 7):
        # Exact 2-adic {1,2} survival over all odd residues mod 2^(2k+1)
        # (2(k-1) bits for worst-case prior shifts + 3 bits mod 8 for final v_{k-1} <= 2)
        mod2 = pow(2, 2 * k + 1)
        surv_2adic = 0
        total_2adic = mod2 // 2
        for x in range(1, mod2, 2):
            cur = x
            ok = True
            for _ in range(k):
                cur, v = syracuse_step(cur)
                if v > 2:
                    ok = False
                    break
            if ok:
                surv_2adic += 1
        exact_2adic = surv_2adic / total_2adic
        assert abs(exact_2adic - pow(3 / 4, k)) < 1e-12

        # Empirical positive integer test on odd_sample (1..199999):
        # Notice both v <= 2 survival AND T_Syr^k(x) mod 3^k in K_k!
        mod3 = pow(3, k)
        S_k = k_sets[k]
        surv_cnt = 0
        hit_cnt = 0
        for x in odd_sample:
            cur = x
            ok = True
            for _ in range(k):
                cur, v = syracuse_step(cur)
                if v > 2:
                    ok = False
                    break
            if ok:
                surv_cnt += 1
                if (cur % mod3) in S_k:
                    hit_cnt += 1
        assert hit_cnt == surv_cnt, f"Survivor landed outside K_{k}!"
        hit_rate = hit_cnt / surv_cnt
        emp_crt = hit_cnt / total_odd
        # Note: empirical odd integers have T^k(x) distributed uniformly mod 3^k? No!
        # Wait: conditional on v_0..v_{k-1} in {1,2}, T^k(x) IS GUARANTEED inside K_k (100% hit!),
        # whereas among ALL 2^{2k}*3^k CRT classes that BOTH satisfy v_i in {1,2} AND hit K_k...
        # Wait: let's check BOTH! Wait: T^k(x) already maps Z_3 -> K_k, wait: on Z_3, Haar(K_k) = (2/3)^k
        # measures how rare an INVARIANT/CLOSED trajectory inside K_k (i.e. x_0 ALSO in K_k) is!
        # Let's check P(v_{0..k-1} in {1,2} AND x_0 in K_k) = (3/4)^k * (2/3)^k = (1/2)^k!
        joint_x0_cnt = 0
        for x in odd_sample:
            if (x % mod3) not in S_k:
                continue
            cur = x
            ok = True
            for _ in range(k):
                cur, v = syracuse_step(cur)
                if v > 2:
                    ok = False
                    break
            if ok:
                joint_x0_cnt += 1
        joint_rate = joint_x0_cnt / total_odd
        print(
            f"{k:>3d} {exact_2adic:>14.8f} {pow(3 / 4, k):>12.8f} "
            f"{hit_rate:>13.8f} {joint_rate:>16.8f} {pow(0.5, k):>12.8f}"
        )

    print("Exp 2 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 3: Exhaustive {1,2}-Cycle Scan & DP Markov Witnesses
# ---------------------------------------------------------------------------

def eval_syracuse_word_mod(v_word: List[int], D: int) -> Tuple[int, int]:
    """
    Compute N_Syr(v) exact integer and N_Syr(v) mod D for v in {1,2}^a.
    N_Syr(v) = sum_{m=0}^{a-1} 3^{a-1-m} * 2^{V_m}, V_0 = 0, V_{m+1} = V_m + v_m.
    """
    res = 0
    exact = 0
    V = 0
    for v in v_word:
        p2 = pow(2, V)
        exact = 3 * exact + p2
        res = (3 * res + (p2 % D)) % D
        V += v
    return exact, res


def dp_f_12(a: int, D: int) -> List[int]:
    """
    Exact DP computing coefficients c_s (0 <= s <= a) of the {1,2}-restricted
    generating polynomial:
        f^{1,2}_{a,D}(z) = sum_{s=0}^a c_s z^s,
    where c_s = #{v in {1,2}^a with sum(v) = a + s and N_Syr(v) == 0 (mod D)}.
    Time: O(a^2 * D).
    """
    # Step m adds v_m in {1,2}. Notice V_m = m + s depends ONLY on (m, s).
    pow2_mod = [pow(2, k, D) for k in range(2 * a + 1)]
    dp: List[List[int]] = [[0] * D]
    dp[0][0] = 1

    for m in range(a):
        nxt = [[0] * D for _ in range(m + 2)]
        for s in range(m + 1):
            row = dp[s]
            add_2 = pow2_mod[m + s]
            row_s0 = nxt[s]
            row_s1 = nxt[s + 1]
            for r in range(D):
                cnt = row[r]
                if cnt:
                    nr = (3 * r + add_2) % D
                    row_s0[nr] += cnt
                    row_s1[nr] += cnt
        dp = nxt

    return [dp[s][0] for s in range(a + 1)]


def minimize_markov_12(coeffs: List[int], s_target: int) -> Tuple[float, float]:
    """
    Compute min_{r > 0} f(r) / r^{s_target} for polynomial f(r) = sum c_s r^s.
    """
    if coeffs[s_target] == 0:
        # Check if all lower or all higher coeffs are zero -> infimum is 0
        lower = any(coeffs[i] > 0 for i in range(s_target))
        higher = any(coeffs[i] > 0 for i in range(s_target + 1, len(coeffs)))
        if not (lower and higher):
            return 1.0, 0.0

    def eval_obj(log_r: float) -> float:
        r = math.exp(log_r)
        val = 0.0
        for s, c in enumerate(coeffs):
            if c:
                val += c * math.exp((s - s_target) * log_r)
        return val

    # Coarse grid on log_r in [-12, 12]
    grid = [-12.0 + 24.0 * i / 480.0 for i in range(481)]
    vals = [eval_obj(g) for g in grid]
    idx = min(range(len(vals)), key=lambda i: vals[i])
    lo = grid[max(0, idx - 1)]
    hi = grid[min(len(grid) - 1, idx + 1)]

    # Golden section refinement
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(60):
        c1 = hi - gr * (hi - lo)
        c2 = lo + gr * (hi - lo)
        if eval_obj(c1) < eval_obj(c2):
            hi = c2
        else:
            lo = c1
    best_log_r = 0.5 * (lo + hi)
    return math.exp(best_log_r), eval_obj(best_log_r)


def run_exp3() -> None:
    print("=" * 78)
    print("EXP 3: EXHAUSTIVE {1,2}-CYCLE SCAN <= (17, 27) & DP MARKOV WITNESSES")
    print("=" * 78)

    # Part A: Exhaustive scan for a = 1..17 at minimal super-critical b = ceil(a * log2(3))
    print(f"Part A: Exhaustive {{1,2}}-cycle scan for 1 <= a <= 17 (D = 2^b - 3^a > 0):")
    print(
        f"{'(a, b)':>10} {'D = 2^b-3^a':>12} {'C(a, b-a)':>10} {'Z_{1,2}':>8} "
        f"{'MinModDist':>12} {'NontrivCycles':>14}"
    )

    for a in range(1, 18):
        # Smallest b with 2^b > 3^a
        b = 1
        three_a = pow(3, a)
        while pow(2, b) <= three_a:
            b += 1
        D = pow(2, b) - three_a
        s = b - a
        n_words = math.comb(a, s)

        # Precompute 3^{a-1-m} mod D and 2^k mod D
        pow3 = [pow(3, a - 1 - m, D) for m in range(a)]
        pow2_mod = [pow(2, k, D) for k in range(b + 1)]

        hits = 0
        nontriv_hits = 0
        min_dist = D
        for twos_pos in itertools.combinations(range(a), s):
            # Reconstruct V_m without list allocation for speed
            twos_set = set(twos_pos)
            V = 0
            res = 0
            for m in range(a):
                res = (res + pow3[m] * pow2_mod[V]) % D
                V += 2 if m in twos_set else 1
            if res == 0:
                hits += 1
                min_dist = 0
                # Check exact quotient z0
                # Trivial cycle {1} only occurs when all v_m = 2 (impossible for b = ceil(a log2(3)) unless a in {1,2})
                v_word = [2 if m in twos_set else 1 for m in range(a)]
                exact_N, check_r = eval_syracuse_word_mod(v_word, D)
                assert check_r == 0
                z0 = exact_N // D
                if z0 > 1:
                    nontriv_hits += 1
            else:
                d = res if res <= D - res else D - res
                if d < min_dist:
                    min_dist = d

        if a == 1:
            assert hits == 1 and nontriv_hits == 0
        else:
            assert nontriv_hits == 0, f"Found nontrivial {{1,2}}-cycle at ({a},{b})!"
            if a == 2:
                # (2,4): D=7, v=[2,2] gives z0=1
                assert hits == 1
            else:
                assert hits == 0, f"Unexpected zero mod D at ({a},{b})"

        print(
            f"{str((a, b)):>10} {D:>12d} {n_words:>10d} {hits:>8d} "
            f"{min_dist:>12d} {nontriv_hits:>14d}"
        )

    # Part B: Exact {1,2}-DP generating polynomial & Markov witness comparison
    print(f"\nPart B: DP-Verified {{1,2}}-Generating Polynomial f^{{1,2}}_{{a,D}}(z) & Real-Axis Markov Bound:")
    print(
        f"{'(a, b, |D|)':>16} {'DP=Brute?':>10} {'Total0':>8} {'Z_{1,2}':>8} {'r*_12':>10} "
        f"{'Markov_12':>12} {'Haar_12(2^a/D)':>15}"
    )

    # Canonical pairs: (3,5,5), (5,8,13), (7,11,139), (8,13,1631), (10,16,6487), (12,19,7153)
    benchmarks = [
        (3, 5, 5),
        (5, 8, 13),
        (7, 11, 139),
        (8, 13, 1631),
        (10, 16, 6487),
        (12, 19, 7153),
    ]
    for a, b, D_abs in benchmarks:
        coeffs = dp_f_12(a, D_abs)
        # Cross-check ALL 2^a {1,2}-words by brute force (max 2^12 = 4096 -> <0.02s!)
        brute = [0] * (a + 1)
        for bits in range(1 << a):
            v_word = [2 if ((bits >> m) & 1) else 1 for m in range(a)]
            s_val = sum(v_word) - a
            _, res = eval_syracuse_word_mod(v_word, D_abs)
            if res == 0:
                brute[s_val] += 1
        assert coeffs == brute, f"DP mismatch on ({a},{b},{D_abs}): {coeffs} != {brute}"

        s_target = b - a
        exact_z12 = coeffs[s_target]
        total0 = sum(coeffs)
        r_star, markov_12 = minimize_markov_12(coeffs, s_target)
        haar_12 = pow(2, a) / D_abs
        print(
            f"{str((a, b, D_abs)):>16} {'EXACT':>10} {total0:>8d} {exact_z12:>8d} {r_star:>10.5f} "
            f"{markov_12:>12.6f} {haar_12:>15.6f}"
        )

    print("  (*Compare {1,2} total count 2^a/|D| against unrestricted Haar binomial C(b,a)/|D|.)")
    print("Exp 3 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 4: Furstenberg 2D Semigroup vs 1D Syracuse / Mahler Orbit
# ---------------------------------------------------------------------------

def run_exp4() -> None:
    print("=" * 78)
    print("EXP 4: FURSTENBERG x2,x3 2D SEMIGROUP VS 1D SYRACUSE WEYL DISCREPANCY")
    print("=" * 78)

    # 1. Furstenberg 2D semigroup grid {2^j * 3^k * alpha mod 1} for 0 <= j, k < M (N = M^2)
    M = 20  # N = 400
    N = M * M
    getcontext().prec = 140
    sqrt2 = Decimal(2).sqrt()
    pi_dec = Decimal("3.1415926535897932384626433832795028841971693993751058209749445923078164")

    grid_sqrt2: List[float] = []
    for j in range(M):
        p2 = Decimal(pow(2, j))
        for k in range(M):
            val = sqrt2 * p2 * Decimal(pow(3, k))
            grid_sqrt2.append(float(val - int(val)))

    # Torsion Furstenberg grid 1/6487
    grid_torsion: List[float] = []
    for j in range(M):
        for k in range(M):
            grid_torsion.append(((pow(2, j, 6487) * pow(3, k, 6487)) % 6487) / 6487.0)

    # 2. Free 1D Mahler (3/2)^n * pi mod 1 (N = 400)
    free_32: List[float] = []
    ratio = Decimal(3) / Decimal(2)
    cur = pi_dec
    for _ in range(N):
        free_32.append(float(cur - int(cur)))
        cur *= ratio

    # 3. Realized 1D Collatz Phi_R(sigma^t p) fractional parts on extreme climbers
    # Wait: use longest super-critical prefix (p_0..p_{H-1})^inf for x0 in {77031, 837799}
    climbers = [703, 77031, 837799]
    orbit_rows: List[Tuple[str, List[float]]] = [
        ("2D Furst sqrt(2) (400)", grid_sqrt2),
        ("2D Furst 1/6487  (400)", grid_torsion),
        ("1D Free (3/2)^n*pi(400)", free_32),
    ]

    for x0 in climbers:
        _, ps, sig = collatz_parity_prefix(x0)
        H, a_H, diff = longest_supercritical_horizon(ps)
        word = ps[:H]
        phi0 = periodic_phi_R(word)
        alpha0 = Fraction(x0) + phi0

        # Evaluate alpha_t = { (3^{a_t}/2^t) * alpha0 } for t = 0..H-1 (exact high-precision Decimal)
        a_dec = Decimal(alpha0.numerator) / Decimal(alpha0.denominator)
        fracs: List[float] = []
        a_t = 0
        for t in range(H):
            # Scale incrementally by 3/2 if word[t] else 1/2
            frac = float(a_dec - int(a_dec))
            fracs.append(frac)
            if word[t]:
                a_dec = (a_dec * Decimal(3)) / Decimal(2)
            else:
                a_dec = a_dec / Decimal(2)
            a_t += word[t]
        orbit_rows.append((f"Collatz x0={x0} (H={H})", fracs))

    print(f"Weyl Star Discrepancy D*_N & Fourier Moments |E[e^(2 pi i h u)]| on T = R/Z:")
    print(f"{'Orbit / Semigroup':>26} {'N':>5} {'D*_N':>10} {'|m_1|':>10} {'|m_2|':>10} {'|m_3|':>10}")

    climber_fracs: Dict[str, List[float]] = {}
    for label, seq in orbit_rows:
        d_star = weyl_discrepancy(seq)
        n_seq = len(seq)
        moms: List[float] = []
        for h in (1, 2, 3):
            z = sum(cmath.exp(2j * math.pi * h * u) for u in seq) / n_seq
            moms.append(abs(z))
        print(
            f"{label:>26} {n_seq:>5d} {d_star:>10.6f} "
            f"{moms[0]:>10.6f} {moms[1]:>10.6f} {moms[2]:>10.6f}"
        )
        climber_fracs[label] = seq

    # 4. Furstenberg Measure-Rigidity Invariance Test:
    # Compare empirical measure mu on [0,1) vs pushforwards T_2(mu) = {2u} and T_3(mu) = {3u}
    print(f"\nFurstenberg Measure-Invariance Test (W_1 distance to x2 and x3 pushforwards):")
    print(f"{'Orbit':>26} {'W_1(mu, T_2*mu)':>17} {'W_1(mu, T_3*mu)':>17} {'Mean_x2_x3':>14}")
    for label, seq in orbit_rows:
        s_orig = sorted(seq)
        s_x2 = sorted((2.0 * u) % 1.0 for u in seq)
        s_x3 = sorted((3.0 * u) % 1.0 for u in seq)
        w2 = wasserstein1_sorted(s_orig, s_x2)
        w3 = wasserstein1_sorted(s_orig, s_x3)
        print(f"{label:>26} {w2:>17.6f} {w3:>17.6f} {0.5 * (w2 + w3):>14.6f}")

    # Notice: for genuine Collatz climber orbits, W_1 under T_2 and T_3 is small ONLY if mu is near Uniform,
    # whereas on algebraic/coupled sub-orbits, let's also check conditional measure on [0, 1/2) vs [1/2, 1)!
    # Check invariance under T_{3/2}: u -> {3u/2} vs actual switched Collatz map T_2^{-1} / T_{3/2}:
    key_big = [k for k in climber_fracs if "837799" in k][0]
    seq_big = climber_fracs[key_big]
    n_big = len(seq_big)
    s_orig = sorted(seq_big)
    s_x2 = sorted((2.0 * u) % 1.0 for u in seq_big)
    s_x3 = sorted((3.0 * u) % 1.0 for u in seq_big)
    assert weyl_discrepancy(grid_sqrt2) < 0.08
    assert weyl_discrepancy(seq_big) < 0.15
    assert wasserstein1_sorted(s_orig, s_x2) < 0.10
    assert wasserstein1_sorted(s_orig, s_x3) < 0.10
    print(f"\nDiagnostic check (x0=837799, N={n_big}): 1D orbit has small W_1 ONLY along a single finite trace;")
    print("unlike 2D Furstenberg grids, no single-orbit T_2 x T_3 independence law prevents thin invariant sets")
    print("without bounding carrying-induced correlation (Mahler Z-number barrier).")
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
