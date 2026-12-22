#!/usr/bin/env python3
"""
adelic_entropy_lab.py — Beast B & Beast A (L -> inf) Next-Front Probe
=======================================================================

Implements four coupled experiments pushing beyond Tao's 2-adic Haar &
log-density wall on Beast B (divergence) and Beast A (L -> inf cycles):

  Exp 1 : Exact Beast A <-> Beast B Bridge — First Sub-Critical Crossing
          Identity & Unconditional Minimum Flight Horizon H_min^div
  Exp 2 : Exact 3-Place Adelic Product Identity & Z_2 x R Decoupling on S_16
  Exp 3 : Sharp Syracuse Word-Entropy Phase Transition h(K), Excess-Drop
          Law h(rho), & {1,2,3}-DP Generating Polynomial f^{1,2,3}_{a,D}(z)
  Exp 4 : Exact Additive Energy E_2, Excess Collision Factor kappa_2, &
          L^4 Character Moments Beyond the L^2 Parseval Floor

Usage:
  python3 topology-lab/adelic_entropy_lab.py          # run all experiments
  python3 topology-lab/adelic_entropy_lab.py 1 3      # run specific experiments

Python 3.9.6+ compatible, standard library only.
"""

from __future__ import annotations

import cmath
from decimal import Decimal, getcontext
from fractions import Fraction
import itertools
import math
import os
import sys
import time
from typing import Dict, List, Optional, Tuple

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

from beast_a_deep import cf_convergents_full, min_a_for_upper_slope_err


# ---------------------------------------------------------------------------
# Shared Helpers
# ---------------------------------------------------------------------------

def v_p_int(n: int, p: int) -> int:
    """Exact p-adic valuation of nonzero integer n."""
    assert n != 0
    val = abs(n)
    if p == 2:
        return (val & -val).bit_length() - 1
    k = 0
    while val % p == 0:
        val //= p
        k += 1
    return k


def v_p_frac(q: Fraction, p: int) -> int:
    """Exact p-adic valuation of nonzero Fraction q."""
    assert q != 0
    return v_p_int(q.numerator, p) - v_p_int(q.denominator, p)


def h2(x: float) -> float:
    """Binary entropy H_2(x) in bits."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)


def trace_until_stopping(x0: int) -> Tuple[List[int], List[int], int, int]:
    """
    Trace accelerated Collatz trajectory T_acc(x) until first step t >= 1
    where x_t < x0 (regular stopping time sigma(x0)).
    Returns (xs, ps, sigma, sigma_coeff), where sigma_coeff is the first t >= 1
    such that 2^t > 3^{a_t}.
    """
    xs = [x0]
    ps: List[int] = []
    x = x0
    a_t = 0
    sigma_coeff: Optional[int] = None
    t = 0
    while True:
        p = x & 1
        ps.append(p)
        a_t += p
        t += 1
        x = (3 * x + 1) // 2 if p else x // 2
        xs.append(x)
        if sigma_coeff is None and pow(2, t) > pow(3, a_t):
            sigma_coeff = t
        if x < x0:
            break
    assert sigma_coeff is not None
    return xs, ps, t, sigma_coeff


def build_supercritical_cylinders(H: int) -> List[Tuple[int, int, int, int]]:
    """
    Enumerate all surviving Ballot/super-critical prefixes in S_H of length H
    such that 3^{a_t} > 2^t for ALL 1 <= t <= H.
    Returns list of tuples (word_int, a_H, N_H, last_p).
    """
    # Start at t=1: p_0 MUST be 1 since 3^1 > 2^1 while 3^0 = 1 < 2^1
    states: List[Tuple[int, int, int, int]] = [(1, 1, 1, 1)]
    for t in range(2, H + 1):
        pow2_t = pow(2, t)
        nxt: List[Tuple[int, int, int, int]] = []
        for w, a, N, _ in states:
            # Child p_{t-1} = 0 (a unchanged, N unchanged)
            if pow(3, a) > pow2_t:
                nxt.append((w, a, N, 0))
            # Child p_{t-1} = 1 (always survives since 3^{a+1} > 3*2^{t-1} > 2^t)
            nxt.append((w | (1 << (t - 1)), a + 1, 3 * N + (1 << (t - 1)), 1))
        states = nxt
    return states


def pearson_corr(xs: List[float], ys: List[float]) -> float:
    """Exact sample Pearson correlation coefficient."""
    n = len(xs)
    assert n == len(ys) and n > 1
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return num / (dx * dy)


# ---------------------------------------------------------------------------
# Experiment 1: Exact Beast A <-> Beast B Bridge & Minimum Flight Horizon
# ---------------------------------------------------------------------------

def run_exp1() -> None:
    print("=" * 80)
    print("EXP 1: BEAST A <-> BEAST B BRIDGE — FIRST CROSSING & MIN FLIGHT HORIZON")
    print("=" * 80)

    ref_seeds = [3, 27, 703, 35655, 77031, 837799]
    print("Reference first-crossing identities at t = sigma_coeff(x0):")
    print(f"{'x0':>8} {'sig':>5} {'sig_c':>6} {'a_t':>5} {'S_t = N_t/3^a_t':>16} {'S_t/(a_t/3)':>12} {'q_t^cyc':>14}")

    for x0 in ref_seeds:
        xs, ps, sig, sig_c = trace_until_stopping(x0)
        assert sig == sig_c
        # Compute exact N_t and S_t
        a_t = sum(ps)
        N_t = 0
        for p in ps:
            if p:
                N_t = 3 * N_t + (1 << 0)  # wait: incremental N uses 2^j at step j!
        # Recompute cleanly with step index j
        N_t = 0
        S_frac = Fraction(0)
        a_j = 0
        for j, p in enumerate(ps):
            if p:
                N_t = 3 * N_t + (1 << j)
                S_frac += Fraction(1 << j, pow(3, a_j + 1))
                a_j += 1
            # if p == 0, N unchanged
        assert S_frac == Fraction(N_t, pow(3, a_t))
        # Verify exact crossing identity: x_t - x0 = ((3^a_t - 2^t)*x0 + N_t) / 2^t
        lhs = xs[sig] - x0
        rhs = Fraction((pow(3, a_t) - pow(2, sig)) * x0 + N_t, pow(2, sig))
        assert Fraction(lhs) == rhs
        ratio_3a = float(S_frac) / (a_t / 3.0)
        assert float(S_frac) < a_t / 3.0
        q_cyc = Fraction(N_t, pow(2, sig) - pow(3, a_t))
        assert x0 > q_cyc
        print(
            f"{x0:>8d} {sig:>5d} {sig_c:>6d} {a_t:>5d} "
            f"{float(S_frac):>16.8f} {ratio_3a:>12.6f} {float(q_cyc):>14.6f}"
        )

    # Sweep all 100,000 odd integers in [3, 200001]
    max_s_ratio_all = 0.0
    max_s_ratio_ge2 = 0.0
    max_s_seed_ge2 = 0
    max_nearmiss = 0.0
    max_nm_seed = 0
    coeff_mismatches = 0

    for x0 in range(3, 200003, 2):
        # Fast inline scan without list allocations
        x = x0
        a_t = 0
        t = 0
        N_t = 0
        sig_c = 0
        while x >= x0:
            t += 1
            if x & 1:
                N_t = 3 * N_t + (1 << (t - 1))
                a_t += 1
                x = (3 * x + 1) // 2
            else:
                x //= 2
            if sig_c == 0 and (1 << t) > pow(3, a_t):
                sig_c = t
                # Check coefficient condition at first crossing
                N_c = N_t
                a_c = a_t
        if t != sig_c:
            coeff_mismatches += 1
        S_val = N_c / float(pow(3, a_c))
        s_rat = S_val / (a_c / 3.0)
        if s_rat > max_s_ratio_all:
            max_s_ratio_all = s_rat
        if a_c >= 2 and s_rat > max_s_ratio_ge2:
            max_s_ratio_ge2 = s_rat
            max_s_seed_ge2 = x0
        q_cyc = N_c / float((1 << sig_c) - pow(3, a_c))
        nm = q_cyc / x0
        if nm > max_nearmiss:
            max_nearmiss = nm
            max_nm_seed = x0

    assert coeff_mismatches == 0
    assert max_s_ratio_all <= 1.0 + 1e-12
    assert max_s_ratio_ge2 < 1.0
    assert max_nearmiss < 1.0
    print(
        f"\nOdd Sweep [3, 200001] (100,000 ints): sigma==sigma_coeff Mismatches={coeff_mismatches}, "
        f"max(S_t/(a_t/3))={max_s_ratio_all:.6f} (a_t>=2 max={max_s_ratio_ge2:.6f} at x0={max_s_seed_ge2}), "
        f"max(q_t^cyc/x0)={max_nearmiss:.6f} (at x0={max_nm_seed})"
    )

    # Check all 2,114 super-critical prefixes in S_16
    s16 = build_supercritical_cylinders(16)
    assert len(s16) == 2114
    max_s16_rat = max((N / float(pow(3, a))) / (a / 3.0) for _, a, N, _ in s16)
    assert max_s16_rat < 1.0
    print(f"All {len(s16)} cylinders of S_16 satisfy S_16 < a_16/3: max(S_16/(a_16/3)) = {max_s16_rat:.6f}")

    # Exact deterministic minimum flight horizon H_min^div via audited semiconvergents
    getcontext().prec = 120
    ln2 = Decimal(2).ln()
    convs = cf_convergents_full(10 ** 35)
    dim_loss = 1.0 - h2(math.log(2.0) / math.log(3.0))

    print("\nUnconditional Deterministic Minimum Divergent Super-Critical Horizon H_min^div:")
    print(f"{'x_min >':>10} {'a_min':>18} {'H_min (accel)':>18} {'Std steps (a+H)':>20} {'log2(Haar_S_H)':>16}  Source")
    for bits in (60, 68, 71, 80):
        x_bound = Decimal(1 << bits)
        eps_slope = Decimal(1) / (Decimal(3) * ln2 * x_bound)
        a_min, b_min, _, desc = min_a_for_upper_slope_err(eps_slope, convs)
        if bits == 71:
            assert a_min == 72057431991
            assert b_min == 114208327604
        log2_haar = -dim_loss * b_min
        print(
            f"{'2^' + str(bits):>10} {a_min:>18,d} {b_min:>18,d} {a_min + b_min:>20,d} "
            f"{log2_haar:>16.3e}  {desc}"
        )

    print("Exp 1 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 2: Exact 3-Place Adelic Product & Z_2 x R Decoupling on S_16
# ---------------------------------------------------------------------------

def run_exp2() -> None:
    print("=" * 80)
    print("EXP 2: 3-PLACE ADELIC PRODUCT IDENTITY & Z_2 x R DECOUPLING ON S_16")
    print("=" * 80)

    print("Exact 3-place adelic product (S_H+x0)*|S_H+x0|_2*|S_H+x0|_3 == odd3_part(x_H):")
    print(f"{'x0':>8} {'Steps':>7} {'MaxAbsErr':>12} {'All v3=-a_H?':>14} {'Min |.|_3^-1':>14} {'Max |.|_3^-1':>14}")

    for x0 in (27, 703, 35655, 77031, 837799):
        xs, ps, sig, _ = trace_until_stopping(x0)
        a_H = 0
        N_H = 0
        max_err = Fraction(0)
        all_v3_match = True
        min_3inv = 10 ** 300
        max_3inv = 0

        for H in range(1, sig + 1):
            p = ps[H - 1]
            if p:
                N_H = 3 * N_H + (1 << (H - 1))
                a_H += 1
            val = Fraction(N_H, pow(3, a_H)) + x0
            v2_val = v_p_frac(val, 2)
            v3_val = v_p_frac(val, 3)
            if v3_val != -a_H:
                all_v3_match = False
            inv_3 = pow(3, -v3_val)
            if inv_3 < min_3inv:
                min_3inv = inv_3
            if inv_3 > max_3inv:
                max_3inv = inv_3

            # Compute exact 3-place adelic product:
            # val * 2^{-v2(val)} * 3^{-v3(val)}
            pow2_term = Fraction(1, 1 << v2_val) if v2_val >= 0 else Fraction(1 << (-v2_val), 1)
            pow3_term = Fraction(1, pow(3, v3_val)) if v3_val >= 0 else Fraction(pow(3, -v3_val), 1)
            prod3 = val * pow2_term * pow3_term
            expected = Fraction(xs[H] >> v_p_int(xs[H], 2), 1)
            err = abs(prod3 - expected)
            if err > max_err:
                max_err = err

        assert max_err == 0 and all_v3_match
        print(
            f"{x0:>8d} {sig:>7d} {float(max_err):>12.2e} {str(all_v3_match):>14} "
            f"{float(min_3inv):>14.3e} {float(max_3inv):>14.3e}"
        )

    # Decoupling across all 2,114 cylinders of S_16
    s16 = build_supercritical_cylinders(16)
    mod2_16 = 1 << 16
    u2_list: List[float] = []
    s16_list: List[float] = []
    logphi_list: List[float] = []
    phi_vals: List[float] = []

    for _, a_16, N_16, _ in s16:
        three_a = pow(3, a_16)
        inv_3a = pow(three_a, -1, mod2_16)
        r2 = (-N_16 * inv_3a) % mod2_16
        u2 = r2 / float(mod2_16)
        s_val = N_16 / float(three_a)
        phi_val = N_16 / float(three_a - mod2_16)
        u2_list.append(u2)
        s16_list.append(s_val)
        phi_vals.append(phi_val)
        logphi_list.append(math.log10(phi_val))

    assert len(s16_list) == 2114
    min_phi = min(phi_vals)
    max_phi = max(phi_vals)
    assert min_phi >= 1.0
    corr_u2_s16 = pearson_corr(u2_list, s16_list)
    corr_u2_logphi = pearson_corr(u2_list, logphi_list)
    assert abs(corr_u2_s16) < 0.08

    print(f"\nBernstein-Lagarias 2-Adic r_2 mod 2^16 vs Archimedean S_16 & Phi_R on S_16 ({len(s16)} cylinders):")
    print(f"  min(Phi_R) = {min_phi:.6f}, max(Phi_R) = {max_phi:.6f}")
    print(f"  Pearson corr(u_2, S_16)        = {corr_u2_s16:+.6f}")
    print(f"  Pearson corr(u_2, log10 Phi_R) = {corr_u2_logphi:+.6f}")

    print(f"  {'u_2 Quartile':>15} {'Count':>7} {'Mean S_16':>12} {'Mean log10(Phi_R)':>19} {'Max Phi_R':>14}")
    for q_idx in range(4):
        lo = q_idx * 0.25
        hi = (q_idx + 1) * 0.25
        idxs = [i for i, u in enumerate(u2_list) if lo <= u < hi]
        cnt = len(idxs)
        m_s = sum(s16_list[i] for i in idxs) / cnt
        m_lp = sum(logphi_list[i] for i in idxs) / cnt
        mx_p = max(phi_vals[i] for i in idxs)
        print(f"  {f'[{lo:.2f}, {hi:.2f})':>15} {cnt:>7d} {m_s:>12.6f} {m_lp:>19.6f} {mx_p:>14.4f}")

    print("Exp 2 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 3: Word-Entropy Phase Transition & {1,2,3}-DP Witnesses
# ---------------------------------------------------------------------------

def solve_hk(K: Optional[int], target_mean: float) -> Tuple[float, float]:
    """
    Solve sum_{v=1}^K v e^{-lambda v} / sum_{v=1}^K e^{-lambda v} = target_mean,
    returning (lambda_star, entropy_bits_per_odd_step).
    For K=None (infinity), returns exact geometric solution.
    """
    if K is None:
        # Geometric on {1,2,...}: E[V] = 1/p = target_mean => p = 1/target_mean,
        # e^{-lambda} = 1 - p, h = H_2(p)/p = target_mean * H_2(1/target_mean)
        p = 1.0 / target_mean
        lam = -math.log(1.0 - p)
        h = target_mean * h2(p)
        return lam, h

    def mean_v(lam: float) -> float:
        weights = [math.exp(-lam * v) for v in range(1, K + 1)]
        z = sum(weights)
        return sum(v * w for v, w in enumerate(weights, start=1)) / z

    lo, hi = -2.0, 6.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if mean_v(mid) > target_mean:
            lo = mid
        else:
            hi = mid
    lam = 0.5 * (lo + hi)
    weights = [math.exp(-lam * v) for v in range(1, K + 1)]
    z = sum(weights)
    h = math.log2(z) + (lam / math.log(2.0)) * target_mean
    return lam, h


def max_entropy_at_rho(rho: float, alpha_log: float) -> Tuple[float, float, float, float]:
    """
    Exact maximum entropy h(rho) at fixed excess-drop rate rho = E[(v-2)_+]
    and E[v] = alpha_log = log2(3).
    Returns (h_rho, p1, p2_star, q_star).
    """
    p1 = (2.0 - alpha_log) + rho
    rem_2plus = (alpha_log - 1.0) - rho
    if rho <= 1e-12:
        p2 = rem_2plus
        h0 = -p1 * math.log2(p1) - p2 * math.log2(p2)
        return h0, p1, p2, 0.0
    if rem_2plus <= 1e-12:
        return 0.0, 1.0, 0.0, 0.0

    q_hi = min(rho, rem_2plus) - 1e-12
    q_lo = 1e-12

    def obj(q: float) -> float:
        p2 = rem_2plus - q
        val = -p1 * math.log2(p1) - q * math.log2(q)
        if p2 > 1e-15:
            val -= p2 * math.log2(p2)
        val += rho * h2(q / rho)
        return val

    gr = (math.sqrt(5.0) - 1.0) / 2.0
    lo, hi = q_lo, q_hi
    for _ in range(80):
        c1 = hi - gr * (hi - lo)
        c2 = lo + gr * (hi - lo)
        if obj(c1) > obj(c2):
            hi = c2
        else:
            lo = c1
    q_star = 0.5 * (lo + hi)
    return obj(q_star), p1, rem_2plus - q_star, q_star


def dp_f_123(a: int, D: int) -> List[int]:
    """
    Exact O(a^2 * D) DP computing coefficients c_s (0 <= s <= 2a) of the
    {1,2,3}-restricted generating polynomial:
        f^{1,2,3}_{a,D}(z) = sum_{s=0}^{2a} c_s z^s,
    where c_s = #{v in {1,2,3}^a : sum(v) = a + s and N_Syr(v) == 0 (mod D)}.
    """
    pow2_mod = [pow(2, k, D) for k in range(3 * a + 1)]
    dp: List[List[int]] = [[0] * D]
    dp[0][0] = 1

    for m in range(a):
        nxt = [[0] * D for _ in range(2 * (m + 1) + 1)]
        for s in range(2 * m + 1):
            row = dp[s]
            add_v = pow2_mod[m + s]
            row_0 = nxt[s]
            row_1 = nxt[s + 1]
            row_2 = nxt[s + 2]
            for r in range(D):
                cnt = row[r]
                if cnt:
                    nr = (3 * r + add_v) % D
                    row_0[nr] += cnt
                    row_1[nr] += cnt
                    row_2[nr] += cnt
        dp = nxt

    return [dp[s][0] for s in range(2 * a + 1)]


def minimize_markov(coeffs: List[int], s_target: int) -> Tuple[float, float]:
    """Minimize f(r) / r^{s_target} over r > 0."""
    if coeffs[s_target] == 0:
        lower = any(coeffs[i] > 0 for i in range(s_target))
        higher = any(coeffs[i] > 0 for i in range(s_target + 1, len(coeffs)))
        if not (lower and higher):
            return 1.0, 0.0

    def eval_obj(log_r: float) -> float:
        val = 0.0
        for s, c in enumerate(coeffs):
            if c:
                val += c * math.exp((s - s_target) * log_r)
        return val

    grid = [-12.0 + 24.0 * i / 480.0 for i in range(481)]
    vals = [eval_obj(g) for g in grid]
    idx = min(range(len(vals)), key=lambda i: vals[i])
    lo = grid[max(0, idx - 1)]
    hi = grid[min(len(grid) - 1, idx + 1)]
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(60):
        c1 = hi - gr * (hi - lo)
        c2 = lo + gr * (hi - lo)
        if eval_obj(c1) < eval_obj(c2):
            hi = c2
        else:
            lo = c1
    r_log = 0.5 * (lo + hi)
    return math.exp(r_log), eval_obj(r_log)


def run_exp3() -> None:
    print("=" * 80)
    print("EXP 3: WORD-ENTROPY PHASE TRANSITION h(K), h(rho), & {1,2,3}-DP WITNESSES")
    print("=" * 80)

    alpha_log = math.log2(3.0)
    print(f"Alphabet-Cap Entropy Curve h(K) vs Modulus Rate log2(3) = {alpha_log:.8f}:")
    print(f"{'Cap K':>8} {'lambda*':>12} {'h(K) (bits)':>14} {'Delta(K)=h-log2(3)':>20} {'Word/Mod Scale 2^(a*Delta)':>26}")
    for K in [2, 3, 4, 5, 6, 8, 12, None]:
        lam, h_k = solve_hk(K, alpha_log)
        delta = h_k - alpha_log
        assert delta < -0.079
        k_str = "inf" if K is None else str(K)
        scale_str = f"2^({delta:+.6f}*a)"
        print(f"{k_str:>8} {lam:>12.6f} {h_k:>14.8f} {delta:>20.8f} {scale_str:>26}")

    # Excess-drop decomposition h(rho)
    print(f"\nExcess-Drop Profile h(rho) for General L -> inf Cycles (rho in [0, log2(3)-1]):")
    print(f"{'rho':>10} {'p_1':>10} {'p_2*':>10} {'q* (v>=3)':>11} {'h(rho)':>12} {'Delta(rho)':>14}")
    rho_max = alpha_log - 1.0
    best_h_rho = 0.0
    best_rho = 0.0
    for step in range(11):
        rho = rho_max * (step / 10.0)
        h_r, p1, p2, q = max_entropy_at_rho(rho, alpha_log)
        if h_r > best_h_rho:
            best_h_rho = h_r
            best_rho = rho
        if step in (0, 1, 2, 3, 4, 6, 8, 10):
            print(f"{rho:>10.5f} {p1:>10.5f} {p2:>10.5f} {q:>11.5f} {h_r:>12.8f} {h_r - alpha_log:>14.8f}")

    # Fine check around analytical geometric optimum: for Geometric(1/log2(3)),
    # p_1 = 1/log2(3), p_2 = p_1*(1-p_1), rho = sum_{v>=3} (v-2)p_v = alpha_log - 2 + p_1
    p1_geo = 1.0 / alpha_log
    rho_geo = alpha_log - 2.0 + p1_geo
    h_geo, p1_chk, p2_chk, q_chk = max_entropy_at_rho(rho_geo, alpha_log)
    _, h_inf = solve_hk(None, alpha_log)
    assert abs(h_geo - h_inf) < 1e-9
    print(
        f"Exact h(rho) maximum at rho*={rho_geo:.6f} (p1={p1_chk:.5f}, p2={p2_chk:.5f}, "
        f"q={q_chk:.5f}): h(rho*)={h_geo:.8f} == h(inf)={h_inf:.8f} (deficit {h_inf - alpha_log:+.8f})"
    )

    # Exact {1,2,3}-DP Generating Polynomial & Markov Witnesses
    print(f"\nDP-Verified {{1,2,3}}-Generating Polynomial f^{{1,2,3}}_{{a,D}}(z) & Real-Axis Markov Bound:")
    print(f"{'(a, b, |D|)':>16} {'DP vs 3^a':>10} {'Total0':>8} {'Z_{1,2,3}':>10} {'r*_123':>10} {'Markov_123':>12} {'3^a/|D|':>12}")
    benchmarks = [
        (3, 5, 5),
        (5, 8, 13),
        (7, 11, 139),
        (8, 13, 1631),
        (10, 16, 6487),
        (12, 19, 7153),
    ]
    for a, b, D_abs in benchmarks:
        coeffs = dp_f_123(a, D_abs)
        if a <= 8:
            brute = [0] * (2 * a + 1)
            for v_tup in itertools.product((1, 2, 3), repeat=a):
                s_val = sum(v_tup) - a
                V = 0
                res = 0
                for v in v_tup:
                    res = (3 * res + pow(2, V, D_abs)) % D_abs
                    V += v
                if res == 0:
                    brute[s_val] += 1
            assert coeffs == brute, f"DP mismatch on ({a},{b},{D_abs})"
            chk_str = "EXACT"
        else:
            chk_str = "DP_ONLY"

        s_target = b - a
        exact_z = coeffs[s_target]
        assert exact_z == 0, f"Unexpected Z_{{1,2,3}} > 0 on ({a},{b},{D_abs})!"
        total0 = sum(coeffs)
        r_star, markov = minimize_markov(coeffs, s_target)
        scale_3a = pow(3, a) / D_abs
        print(
            f"{str((a, b, D_abs)):>16} {chk_str:>10} {total0:>8d} {exact_z:>10d} "
            f"{r_star:>10.5f} {markov:>12.6f} {scale_3a:>12.5f}"
        )

    print("Exp 3 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 4: Additive Energy E_2, Excess Collision kappa_2, & L^4 Moments
# ---------------------------------------------------------------------------

def histogram_unrestricted(a: int, b: int, D: int) -> List[int]:
    """Exact residue histogram c_r of N(p) mod D over all C(b,a) binary words."""
    pow3 = [pow(3, a - 1 - m, D) for m in range(a)]
    pow2 = [pow(2, i, D) for i in range(b)]
    counts = [0] * D
    for pos in itertools.combinations(range(b), a):
        res = 0
        for m in range(a):
            res = (res + pow3[m] * pow2[pos[m]]) % D
        counts[res] += 1
    return counts


def histogram_12(a: int, b: int, D: int) -> List[int]:
    """Exact residue histogram c_r of N_Syr(v) mod D over all C(a,b-a) {1,2}-words."""
    s = b - a
    pow3 = [pow(3, a - 1 - m, D) for m in range(a)]
    pow2 = [pow(2, k, D) for k in range(b + 1)]
    counts = [0] * D
    for twos_pos in itertools.combinations(range(a), s):
        twos_set = set(twos_pos)
        V = 0
        res = 0
        for m in range(a):
            res = (res + pow3[m] * pow2[V]) % D
            V += 2 if m in twos_set else 1
        counts[res] += 1
    return counts


def char_moments(counts: List[int], D: int) -> Tuple[float, float, float, float]:
    """
    Compute exact non-zero character sum moments S(t) = sum_r c_r e^{2pi i t r / D}
    for 1 <= t < D, verify Parseval identity, and return:
    (parseval_rel_err, L2_rms, L4_moment, L4_over_L2_kurtosis).
    """
    nz = [(r, c) for r, c in enumerate(counts) if c > 0]
    roots = [cmath.exp(2j * math.pi * k / D) for k in range(D)]
    N_tot = sum(counts)
    E_2 = sum(c * c for c in counts)

    sum_sq = N_tot * N_tot
    sum_sq_perp = 0.0
    sum_4_perp = 0.0
    for t in range(1, D):
        s_t = 0j
        for r, c in nz:
            s_t += c * roots[(r * t) % D]
        mag2 = s_t.real * s_t.real + s_t.imag * s_t.imag
        sum_sq_perp += mag2
        sum_4_perp += mag2 * mag2

    parseval_lhs = sum_sq + sum_sq_perp
    parseval_rhs = float(D * E_2)
    rel_err = abs(parseval_lhs - parseval_rhs) / parseval_rhs
    assert rel_err < 1e-9

    l2_rms = math.sqrt(sum_sq_perp / (D - 1))
    l4_mom = (sum_4_perp / (D - 1)) ** 0.25
    return rel_err, l2_rms, l4_mom, l4_mom / l2_rms


def run_exp4() -> None:
    print("=" * 80)
    print("EXP 4: ADDITIVE ENERGY E_2, COLLISION FACTOR kappa_2, & L^4 MOMENTS")
    print("=" * 80)

    cases = [
        (5, 8, 13),
        (7, 11, 139),
        (8, 13, 1631),
        (10, 16, 6487),
        (11, 18, 84997),
    ]

    print("Part A: Residue-Histogram Additive Energy E_2 & Excess Collision Factor kappa_2:")
    print(
        f"{'(a,b,|D|)':>15} {'Ensemble':>9} {'N_words':>8} {'Z=c_0':>6} {'max_c':>6} "
        f"{'E_2':>10} {'kappa_2':>9} {'occ/|D|':>9} {'Poisson':>9}"
    )

    stored_hists: Dict[Tuple[int, int, int, str], List[int]] = {}
    for a, b, D_abs in cases:
        for ens_name, fn in (("Unrest", histogram_unrestricted), ("{1,2}", histogram_12)):
            counts = fn(a, b, D_abs)
            N_w = sum(counts)
            c0 = counts[0]
            mx = max(counts)
            E_2 = sum(c * c for c in counts)
            kappa_2 = (E_2 - N_w) / ((N_w * N_w) / D_abs)
            occ_frac = sum(1 for c in counts if c > 0) / D_abs
            poisson = 1.0 - math.exp(-N_w / D_abs)
            if (a, b, D_abs) == (7, 11, 139) and ens_name == "Unrest":
                assert c0 == 11
            if (a, b, D_abs) == (8, 13, 1631) and ens_name == "Unrest":
                assert c0 == 0
            stored_hists[(a, b, D_abs, ens_name)] = counts
            print(
                f"{str((a, b, D_abs)):>15} {ens_name:>9} {N_w:>8d} {c0:>6d} {mx:>6d} "
                f"{E_2:>10d} {kappa_2:>9.4f} {occ_frac:>9.5f} {poisson:>9.5f}"
            )

    print("\nPart B: Exact Character-Sum Parseval Verification & L^4 Kurtosis (2^{1/4} = 1.18921 for Gaussian):")
    print(f"{'(a,b,|D|)':>15} {'Ensemble':>9} {'ParsevalErr':>13} {'L2_rms':>12} {'L4_mom':>12} {'L4/L2':>10}")
    for a, b, D_abs in cases[:3]:
        for ens_name in ("Unrest", "{1,2}"):
            counts = stored_hists[(a, b, D_abs, ens_name)]
            rel_err, l2, l4, ratio = char_moments(counts, D_abs)
            print(
                f"{str((a, b, D_abs)):>15} {ens_name:>9} {rel_err:>13.3e} "
                f"{l2:>12.5f} {l4:>12.5f} {ratio:>10.5f}"
            )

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
