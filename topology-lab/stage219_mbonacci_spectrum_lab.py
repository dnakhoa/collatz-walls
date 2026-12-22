#!/usr/bin/env python3
"""Stage 219: Infinite m-Bonacci Carry-Spectrum (beta_m^m (2 - beta_m) = 1),
Exact m-Bonacci Sign-Flip Law, & Galois-Conjugate Golden Phase Dynamics.

Experiments:
1. m-Bonacci constants beta_m (m=1..20), Forced-Trailing-Ones Carry Law across 20,000 odd ints,
   and Theorem MB-1 (Tribonacci m=3 zero-bias climbing law + contractive (psi+1)/psi^2 drop).
2. Critical crossover index m*(a, b), Exact m-Bonacci Cycle Sign-Flip telescoping across
   m=2..12, and Wild Axiom B-1 missing-vs-active carry balance across m=3..64.
3. Exact integer Golden-Norm Transition Law in Z and Exponential Conjugate Approximation Law
   |C_hat_x(bar{phi}) - phi^(-2) P_x(bar{phi})| < phi^(1 - k) across 15,000 odd integers.

Compatible with Python 3.9.6 standard library only.
"""

import decimal
import math
import random
import time
from typing import Dict, List, Tuple


def syracuse_step(x: int, q: int, c: int) -> Tuple[int, int]:
    val = q * x + c
    k = (val & -val).bit_length() - 1
    return (val >> k, k)


def binary_poly(n: int) -> List[int]:
    if n == 0:
        return [0]
    out = []
    while n > 0:
        out.append(n & 1)
        n >>= 1
    return out


def fast_3x1_carries(x: int) -> List[int]:
    carries = []
    cin = 1
    prev_bit = 0
    cur = x
    while cur > 0 or prev_bit > 0 or cin > 0:
        cur_bit = cur & 1
        cout = (prev_bit + cur_bit + cin) >> 1
        carries.append(cout)
        prev_bit = cur_bit
        cin = cout
        cur >>= 1
    while len(carries) > 1 and carries[-1] == 0:
        carries.pop()
    return carries if carries else [0]


def carry_poly_3xc(x: int, c: int) -> List[int]:
    """Exact polynomial quotient (P_{3x+c}(t) - ((t+1)*P_x(t) + c)) / (t - 2)."""
    px = binary_poly(x)
    py = binary_poly(3 * x + c)
    # rhs = (1 + t)*px + c
    rhs = [0] * max(len(px) + 1, 1)
    for i, b in enumerate(px):
        rhs[i] += b
        rhs[i + 1] += b
    rhs[0] += c
    n = max(len(py), len(rhs))
    diff = [0] * n
    for i, v in enumerate(py):
        diff[i] += v
    for i, v in enumerate(rhs):
        diff[i] -= v
    q = [0] * (n - 1)
    acc = 0
    for i in range(n - 1, 0, -1):
        acc = diff[i] + 2 * acc
        q[i - 1] = acc
    assert diff[0] + 2 * acc == 0
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q if q else [0]


def eval_poly(p: List[int], t: float) -> float:
    acc = 0.0
    for v in reversed(p):
        acc = acc * t + v
    return acc


def split_carries_m(cs: List[int], m: int) -> Tuple[List[int], List[int]]:
    """Decompose C(t) = geomSum_m(t) + t^m * C_hi(t) - C_miss(t).

    Returns (C_hi, C_miss). Note C_miss[j] = 1 - cs[j] for j < m (with missing bits treated as 0).
    """
    c_miss = [1 - (cs[j] if j < len(cs) else 0) for j in range(m)]
    c_hi = cs[m:] if len(cs) > m else [0]
    return (c_hi if c_hi else [0], c_miss if c_miss else [0])


def beta_m_constant(m: int) -> float:
    """Unique root beta_m in (1, 2) of beta^m * (2 - beta) = 1 (for m >= 2; 1.0 for m = 1)."""
    if m == 1:
        return 1.0
    lo = (2.0 * m) / float(m + 1)
    hi = 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if mid >= 2.0 or (2.0 - mid) <= 0.0:
            hi = mid
        elif m * math.log(mid) + math.log(2.0 - mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def beta_m_decimal(m: int) -> decimal.Decimal:
    """High-precision root beta_m in Decimal(60) avoiding float64 2 - beta_m underflow for large m."""
    decimal.getcontext().prec = 60
    if m == 1:
        return decimal.Decimal(1)
    two = decimal.Decimal(2)
    one = decimal.Decimal(1)
    lo = (two * decimal.Decimal(m)) / decimal.Decimal(m + 1)
    hi = two
    for _ in range(180):
        mid = (lo + hi) / two
        if (mid ** m) * (two - mid) > one:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / two


# ---------------------------------------------------------------------------
# Experiment 1: m-Bonacci Tower, Forced Trailing Ones, & Tribonacci m=3 Law
# ---------------------------------------------------------------------------

def run_exp1() -> int:
    print("=== Experiment 1: m-Bonacci Tower, Forced Trailing Ones, & Tribonacci m=3 Law ===")
    errors = 0
    betas = {}  # type: Dict[int, float]
    for m in range(1, 21):
        bm = beta_m_constant(m)
        betas[m] = bm
        res1 = abs((bm ** m) * (2.0 - bm) - 1.0)
        gsum = sum(bm ** j for j in range(m))
        res2 = abs(1.0 + (bm - 2.0) * gsum)
        if res1 > 1e-9 or res2 > 1e-9:
            errors += 1

    print(
        "  m-Bonacci roots beta_m: m=2:%.6f, m=3(psi):%.6f, m=4:%.6f, m=8:%.6f, m=16:%.6f (max res < 1e-9)"
        % (betas[2], betas[3], betas[4], betas[8], betas[16])
    )

    # Forced trailing-ones carry law across 20,000 odd ints [1, 40001]
    trail_violations = 0
    for x in range(1, 40002, 2):
        r = ((x + 1) & -(x + 1)).bit_length() - 1
        cs = fast_3x1_carries(x)
        if len(cs) < r + 1 or any(cs[j] != 1 for j in range(r + 1)):
            trail_violations += 1
    if trail_violations > 0:
        errors += 1
    print("  Forced trailing-ones carry law (kappa_0..kappa_r == 1 for v2(x+1)=r, N=20001): violations=%d" % trail_violations)

    # Tribonacci m = 3 verification on 10,000 small odd + 5,000 64-bit odd ints
    psi = betas[3]
    psi2 = psi * psi
    contract_mult = (psi + 1.0) / psi2
    rng = random.Random(219)
    samples = list(range(1, 20000, 2))
    samples.extend(((rng.getrandbits(63) << 1) | 1) for _ in range(5000))

    tri_eq_errs = 0
    climb_miss_nz = 0
    drop_violations = 0
    climb_ratios = []
    drop_ratios = []

    for x in samples:
        nx, k = syracuse_step(x, 3, 1)
        cs = fast_3x1_carries(x)
        chi, cmiss = split_carries_m(cs, 3)
        val_chi = eval_poly(chi, psi)
        val_cmiss = eval_poly(cmiss, psi)
        px_psi = eval_poly(binary_poly(x), psi)
        pnx_psi = eval_poly(binary_poly(nx), psi)

        lhs = (psi ** k) * pnx_psi
        rhs = (psi + 1.0) * px_psi - val_chi + (2.0 - psi) * val_cmiss
        rel = abs(lhs - rhs) / max(1.0, abs(lhs))
        if rel > 1e-10:
            tri_eq_errs += 1

        if k == 1:
            if abs(val_cmiss) > 1e-12:
                climb_miss_nz += 1
            climb_ratios.append(pnx_psi / px_psi)
        else:
            drop_ratios.append(pnx_psi / px_psi)
            if x >= 3 and pnx_psi >= px_psi - 1e-12:
                drop_violations += 1

    if tri_eq_errs > 0 or climb_miss_nz > 0 or drop_violations > 0:
        errors += 1

    print(
        "  Tribonacci m=3 (N=15000): eq_errs=%d | k=1 nonzero C_miss=%d | k>=2 drop violations(x>=3)=%d | "
        "(psi+1)/psi^2=%.6f"
        % (tri_eq_errs, climb_miss_nz, drop_violations, contract_mult)
    )
    print(
        "  Tribonacci P(T(x))/P(x): k=1 mean=%.4f [%.4f, %.4f] | k>=2 mean=%.4f [%.4f, %.4f]"
        % (
            sum(climb_ratios) / len(climb_ratios), min(climb_ratios), max(climb_ratios),
            sum(drop_ratios) / len(drop_ratios), min(drop_ratios), max(drop_ratios),
        )
    )
    return errors


# ---------------------------------------------------------------------------
# Experiment 2: Critical Crossover m*(a,b), Cycle Sign-Flip, & Axiom B-1 Balance
# ---------------------------------------------------------------------------

def run_exp2() -> int:
    print("\n=== Experiment 2: m-Bonacci Crossover m*, Cycle Sign-Flip Law, & Axiom B-1 Balance ===")
    errors = 0
    betas = [0.0] + [beta_m_constant(m) for m in range(1, 50)]

    # 2A. Critical crossover m* on near-critical shapes
    def pos_root(b: int, a: int) -> float:
        lo, hi = 1.0, 2.5
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            if b * math.log(mid) - a * math.log(mid + 1.0) < 0.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    for b, a in [(2, 1), (5, 3), (8, 5), (13, 8), (16, 10), (20, 12), (27, 17)]:
        tstar = pos_root(b, a)
        lam = b * math.log(2.0) - a * math.log(3.0)
        m_star = 1
        while m_star < 48 and betas[m_star + 1] <= tstar + 1e-15:
            m_star += 1
        est_m = math.log2(0.459 * a / lam) if lam > 0 else 0.0
        print(
            "  Shape (b=%2d,a=%2d): tau_*=%.7f | m*=%2d (beta_%d=%.7f <= tau_* < beta_%d=%.7f) | log2(0.459a/lam)=%.2f"
            % (b, a, tstar, m_star, m_star, betas[m_star], m_star + 1, betas[m_star + 1], est_m)
        )

    # 2B. Verify exact m-Bonacci cycle sign-flip telescoping across m=2..12 on real cycles + 64-bit orbits
    cyc_cases = [(3, 1, 1), (3, 5, 19), (3, 5, 23), (3, 5, 187), (3, 5, 347)]
    tel_errs = 0
    for q, c, x0 in cyc_cases:
        xs = []
        ks = []
        cs_list = []
        cur = x0
        while True:
            nxt, k = syracuse_step(cur, q, c)
            xs.append(cur)
            ks.append(k)
            cs_list.append(carry_poly_3xc(cur, c))
            cur = nxt
            if cur == x0:
                break
        a = len(xs)
        b = sum(ks)
        for m in range(2, 13):
            bm = betas[m]
            px0_m = eval_poly(binary_poly(x0), bm)
            lhs = ((bm ** b) - ((bm + 1.0) ** a)) * px0_m
            m_miss = 0.0
            k_hi = 0.0
            w_m = 0.0
            t_pos = 0
            for i in range(a):
                fac = ((bm + 1.0) ** (a - 1 - i)) * (bm ** t_pos)
                chi, cmiss = split_carries_m(cs_list[i], m)
                w_m += fac
                k_hi += fac * eval_poly(chi, bm)
                m_miss += fac * eval_poly(cmiss, bm)
                t_pos += ks[i]
            rhs = (2.0 - bm) * m_miss - k_hi + float(c - 1) * w_m
            rel = abs(lhs - rhs) / max(1.0, abs(lhs) + abs(rhs))
            if rel > 1e-9:
                tel_errs += 1

    # Also verify exact 17-step telescoping on 50 random 64-bit 3x+1 orbits at m=3, 6, 12
    rng = random.Random(219)
    orbit_64_errs = 0
    for _ in range(50):
        x0 = (rng.getrandbits(63) << 1) | 1
        cur = x0
        xs = []
        ks = []
        cs_list = []
        for _ in range(17):
            nxt, k = syracuse_step(cur, 3, 1)
            xs.append(cur)
            ks.append(k)
            cs_list.append(fast_3x1_carries(cur))
            cur = nxt
        x_end = cur
        a = 17
        b = sum(ks)
        for m in (3, 6, 12):
            bm = betas[m]
            lhs = (bm ** b) * eval_poly(binary_poly(x_end), bm) - ((bm + 1.0) ** a) * eval_poly(binary_poly(x0), bm)
            m_miss = 0.0
            k_hi = 0.0
            t_pos = 0
            for i in range(a):
                fac = ((bm + 1.0) ** (a - 1 - i)) * (bm ** t_pos)
                chi, cmiss = split_carries_m(cs_list[i], m)
                k_hi += fac * eval_poly(chi, bm)
                m_miss += fac * eval_poly(cmiss, bm)
                t_pos += ks[i]
            rhs = (2.0 - bm) * m_miss - k_hi
            rel = abs(lhs - rhs) / max(1.0, abs(lhs) + abs(rhs))
            if rel > 1e-9:
                orbit_64_errs += 1

    if tel_errs > 0 or orbit_64_errs > 0:
        errors += 1
    print("  m-Bonacci Cycle/Orbit Sign-Flip Identity (m=2..12): cycle_errs=%d | 64b_orbit_errs=%d" % (tel_errs, orbit_64_errs))

    # 2C. Wild Axiom B-1: Missing vs Active carry balance across m = 3..64 (using exact Decimal 2-beta_m = beta_m^-m)
    sample_500 = [((rng.getrandbits(63) << 1) | 1) for _ in range(500)]
    carries_500 = [fast_3x1_carries(x) for x in sample_500]
    parts = []
    for m in (3, 16, 32, 48, 56, 60, 62, 64):
        bm_d = beta_m_decimal(m)
        bm = float(bm_d)
        gap_2_m = float(bm_d ** (-m))
        miss_list = []
        hi_list = []
        miss_wins = 0
        for cs in carries_500:
            chi, cmiss = split_carries_m(cs, m)
            v_miss = gap_2_m * eval_poly(cmiss, bm)
            v_hi = eval_poly(chi, bm)
            miss_list.append(v_miss)
            hi_list.append(v_hi)
            if v_miss > v_hi:
                miss_wins += 1
        mean_miss = sum(miss_list) / len(miss_list)
        mean_hi = sum(hi_list) / len(hi_list)
        parts.append("m=%2d:%.4f(win=%.0f%%)" % (m, mean_miss / max(1e-18, mean_hi), 100.0 * miss_wins / len(sample_500)))
    print("  Axiom B-1 Ratio mean((2-beta_m)*C_miss)/mean(C_hi) on 64b ints: %s" % " | ".join(parts))
    return errors


# ---------------------------------------------------------------------------
# Experiment 3: Galois-Conjugate Golden Phase Dynamics & Unit-Norm Law
# ---------------------------------------------------------------------------

def gold_mul(u: Tuple[int, int], v: Tuple[int, int]) -> Tuple[int, int]:
    return (u[0] * v[0] + u[1] * v[1], u[0] * v[1] + u[1] * v[0] + u[1] * v[1])


def gold_norm(u: Tuple[int, int]) -> int:
    return u[0] * u[0] + u[0] * u[1] - u[1] * u[1]


def gold_conj(u: Tuple[int, int]) -> Tuple[int, int]:
    return (u[0] + u[1], -u[1])


def eval_gold(p: List[int]) -> Tuple[int, int]:
    acc = (0, 0)
    for c in reversed(p):
        # acc * phi + (c, 0): (a, b)*(0, 1) = (b, a+b)
        acc = (acc[1] + c, acc[0] + acc[1])
    return acc


def run_exp3() -> int:
    print("\n=== Experiment 3: Galois-Conjugate Golden Phase & Exact Norm Transition Law ===")
    errors = 0
    phi = (1.0 + math.sqrt(5.0)) * 0.5
    phi_bar = 1.0 - phi  # -1/phi ~ -0.618034
    phi_sq_int = (1, 1)

    norm_errs = 0
    bound_violations = 0
    range_violations = 0
    max_k_seen = 0
    max_err_at_k = 0.0

    # 10,000 odd ints [1, 20001] for exact integer norm check + 5,000 64-bit ints for conjugate approx
    rng = random.Random(219)
    small_odds = list(range(1, 20002, 2))
    rand64_odds = [((rng.getrandbits(63) << 1) | 1) for _ in range(5000)]

    for x in small_odds:
        nx, k = syracuse_step(x, 3, 1)
        gx = eval_gold(binary_poly(x))
        gnx = eval_gold(binary_poly(nx))
        cs = fast_3x1_carries(x)
        chat = cs[2:] if len(cs) > 2 else [0]
        gchat = eval_gold(chat)

        A = gold_mul(phi_sq_int, gx)
        B = gchat
        # Exact Norm identity in Z:
        # (-1)^k * N(gnx) == N(gx) - Tr(A * conj(B)) + N(B)
        prod = gold_mul(A, gold_conj(B))
        tr_ab = 2 * prod[0] + prod[1]
        lhs_z = ((-1) ** k) * gold_norm(gnx)
        rhs_z = gold_norm(gx) - tr_ab + gold_norm(B)
        if lhs_z != rhs_z:
            norm_errs += 1

    for x in small_odds + rand64_odds:
        nx, k = syracuse_step(x, 3, 1)
        cs = fast_3x1_carries(x)
        chat = cs[2:] if len(cs) > 2 else [0]
        px_bar = eval_poly(binary_poly(x), phi_bar)
        pnx_bar = eval_poly(binary_poly(nx), phi_bar)
        chat_bar = eval_poly(chat, phi_bar)

        if not (-1.0 < px_bar < phi) or not (-1.0 < pnx_bar < phi):
            range_violations += 1

        approx_err = abs(chat_bar - (phi ** -2) * px_bar)
        exact_rhs = (phi ** (-k)) * abs(pnx_bar)
        if abs(approx_err - exact_rhs) > 1e-12 or approx_err >= phi ** (1 - k) + 1e-12:
            bound_violations += 1
        if k >= max_k_seen:
            max_k_seen = k
            max_err_at_k = approx_err

    if norm_errs > 0 or range_violations > 0 or bound_violations > 0:
        errors += 1

    print(
        "  Integer Golden-Norm identity errors (N=10001): %d | Universal range (-1, phi) violations (N=15001): %d"
        % (norm_errs, range_violations)
    )
    print(
        "  Exponential Conjugate Approximation |C_hat(bar_phi) - phi^-2 P_x(bar_phi)| < phi^(1-k): violations=%d | "
        "deepest observed k=%2d (err=%.3e < phi^(1-k)=%.3e)"
        % (bound_violations, max_k_seen, max_err_at_k, phi ** (1 - max_k_seen))
    )
    return errors


def main() -> int:
    t0 = time.perf_counter()
    e1 = run_exp1()
    e2 = run_exp2()
    e3 = run_exp3()
    elapsed = time.perf_counter() - t0
    total_errors = e1 + e2 + e3
    print("\nSummary: elapsed=%.3fs | total_errors=%d" % (elapsed, total_errors))
    return 0 if total_errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
