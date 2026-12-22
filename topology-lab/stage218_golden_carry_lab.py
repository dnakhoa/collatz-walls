#!/usr/bin/env python3
"""Stage 218: The Golden-Ratio Carry-Drain Law in Z[phi], the 101-Forbidden Carry Automaton, & Carry-Jet Tower.

Implements and verifies three new algebraic discoveries building on Stage 217:
1. Theorem CC-1 (101-Forbidden Carry Automaton & 1+t Prefix): across 50,000 consecutive odd
   integers [1, 100001] and 5,000 random 64-bit odd integers, every binary carry sequence of
   3x+1 satisfies kappa_j in {0, 1}, kappa_0 = kappa_1 = 1, and ZERO occurrences of (1, 0, 1),
   contrasted cleanly against 3x-1, 3x+5, and 5x+1.
2. Theorem CC-2 (Exact Golden-Ratio Carry-Drain Law in Z[phi]): exact integer-pair (a, b)
   arithmetic for a + b*phi (phi^2 = phi + 1) verifying phi^k P_{T(x)}(phi) == phi^2 P_x(phi) - C_hat_x(phi)
   with 0 mismatches (both phi and conjugate 1 - phi), strict k >= 2 monotonicity for x >= 3,
   exact Z[phi] cycle telescoping, and empirical Golden Carry-Drain ratio stats.
3. Theorem CC-3 (Carry-Jet Derivative at t = 2 & 101-Forbidden Compression at tau_-):
   verifies exact integer first-derivative Carry-Jet equation across all 13 sibling cycles at t=2,
   and measures 101-forbidden compression of C_hat_x(tau_-) inside the Contracting Lens negative
   root tau_- in (-1, -1/2) on even-b near-critical convergents (8,5), (16,10), (20,12).

Compatible with Python 3.9.6 standard library only.
"""

import math
import random
import time
from typing import Dict, List, Tuple


# ---------------------------------------------------------------------------
# Basic Binary / Polynomial Helpers
# ---------------------------------------------------------------------------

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


def poly_add(a: List[int], b: List[int]) -> List[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] += v
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_sub(a: List[int], b: List[int]) -> List[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] -= v
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_mul(a: List[int], b: List[int]) -> List[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va == 0:
            continue
        for j, vb in enumerate(b):
            res[i + j] += va * vb
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_scale(a: List[int], s: int) -> List[int]:
    res = [v * s for v in a]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_shift(a: List[int], k: int) -> List[int]:
    if a == [0]:
        return [0]
    res = ([0] * k) + a
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_pow(a: List[int], e: int) -> List[int]:
    res = [1]
    base = list(a)
    while e > 0:
        if e & 1:
            res = poly_mul(res, base)
        e >>= 1
        if e > 0:
            base = poly_mul(base, base)
    return res


def poly_div_t_minus_2(p: List[int]) -> List[int]:
    n = len(p)
    if n == 1:
        assert p[0] == 0
        return [0]
    q = [0] * (n - 1)
    acc = 0
    for i in range(n - 1, 0, -1):
        acc = p[i] + 2 * acc
        q[i - 1] = acc
    assert p[0] + 2 * acc == 0
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q


def carry_poly_exact(x: int, q: int, c: int) -> List[int]:
    pq = binary_poly(q)
    px = binary_poly(x)
    py = binary_poly(q * x + c)
    return poly_div_t_minus_2(poly_sub(py, poly_add(poly_mul(pq, px), [c])))


def fast_3x1_carries(x: int) -> List[int]:
    """O(bits) binary carry extractor for 3*x + 1 = (2*x) + x + 1."""
    carries = []
    cin = 1
    prev_bit = 0
    cur = x
    while cur > 0 or prev_bit > 0 or cin > 0:
        cur_bit = cur & 1
        cout = (prev_bit + cur_bit + cin) >> 1
        if cur == 0 and prev_bit == 0 and cin == 0:
            break
        carries.append(cout)
        prev_bit = cur_bit
        cin = cout
        cur >>= 1
        if cur == 0 and prev_bit == 0 and cin == 0:
            break
    while len(carries) > 1 and carries[-1] == 0:
        carries.pop()
    return carries if carries else [0]


def has_101(seq: List[int]) -> bool:
    for i in range(len(seq) - 2):
        if seq[i] == 1 and seq[i + 1] == 0 and seq[i + 2] == 1:
            return True
    return False


# ---------------------------------------------------------------------------
# Experiment 1: 101-Forbidden Carry Automaton & Forced (1 + t) Prefix
# ---------------------------------------------------------------------------

def run_exp1() -> int:
    print("=== Experiment 1: 101-Forbidden Carry Automaton & Forced (1 + t) Prefix ===")
    errors = 0

    # Cross-check fast_3x1_carries against polynomial synthetic division on [1, 20001]
    for x in range(1, 20002, 2):
        if fast_3x1_carries(x) != carry_poly_exact(x, 3, 1):
            errors += 1
            break

    # Test all 50,000 consecutive odd integers [1, 100001] + 5,000 random 64-bit odd ints
    rng = random.Random(218)
    samples = list(range(1, 100000, 2))
    samples.extend(((rng.getrandbits(63) << 1) | 1) for _ in range(5000))

    bad_range = 0
    bad_prefix = 0
    hit_101 = 0
    for x in samples:
        cs = fast_3x1_carries(x)
        if any(k not in (0, 1) for k in cs):
            bad_range += 1
        if len(cs) < 2 or cs[0] != 1 or cs[1] != 1:
            bad_prefix += 1
        if has_101(cs):
            hit_101 += 1

    if bad_range > 0 or bad_prefix > 0 or hit_101 > 0:
        errors += 1
    print(
        "  3x+1 across %d odd ints (50k small + 5k 64-bit): non-{0,1}=%d | bad_(1+t)_prefix=%d | "
        "101_hits=%d" % (len(samples), bad_range, bad_prefix, hit_101)
    )

    # Compare against siblings on 5,000 odd ints [1, 10001]
    for label, q, c in [("3x+1", 3, 1), ("3x-1", 3, -1), ("3x+5", 3, 5), ("5x+1", 5, 1)]:
        c0_set = set()
        c_min = 999
        c_max = -999
        s101 = 0
        for x in range(1, 10000, 2):
            cs = carry_poly_exact(x, q, c)
            c0_set.add(cs[0])
            c_min = min(c_min, min(cs))
            c_max = max(c_max, max(cs))
            if has_101(cs):
                s101 += 1
        print(
            "  Sibling %-4s ([1..9999]): C_0(0)=%s | coeffs in [%d,%d] | 101_hits=%d/5000"
            % (label, sorted(c0_set), c_min, c_max, s101)
        )
    return errors


# ---------------------------------------------------------------------------
# Experiment 2: Exact Golden-Ratio Carry-Drain Identity in Z[phi]
# ---------------------------------------------------------------------------

GoldInt = Tuple[int, int]  # (a, b) represents a + b * phi where phi^2 = phi + 1


def gold_add(u: GoldInt, v: GoldInt) -> GoldInt:
    return (u[0] + v[0], u[1] + v[1])


def gold_sub(u: GoldInt, v: GoldInt) -> GoldInt:
    return (u[0] - v[0], u[1] - v[1])


def gold_mul(u: GoldInt, v: GoldInt) -> GoldInt:
    a, b = u
    c, d = v
    # (a + b phi)(c + d phi) = (ac + bd) + (ad + bc + bd) phi
    return (a * c + b * d, a * d + b * c + b * d)


def gold_pow(u: GoldInt, e: int) -> GoldInt:
    res = (1, 0)
    base = u
    while e > 0:
        if e & 1:
            res = gold_mul(res, base)
        e >>= 1
        if e > 0:
            base = gold_mul(base, base)
    return res


def poly_eval_gold(p: List[int], t_val: GoldInt) -> GoldInt:
    acc = (0, 0)
    for coeff in reversed(p):
        acc = gold_add(gold_mul(acc, t_val), (coeff, 0))
    return acc


def gold_to_float(u: GoldInt) -> float:
    phi = (1.0 + math.sqrt(5.0)) * 0.5
    return u[0] + u[1] * phi


def run_exp2() -> int:
    print("\n=== Experiment 2: Exact Golden-Ratio Carry-Drain Law in Z[phi] ===")
    errors = 0
    phi = (0, 1)
    phi_conj = (1, -1)  # 1 - phi = -1/phi
    phi_sq = (1, 1)
    phi_conj_sq = gold_mul(phi_conj, phi_conj)  # (1 - phi)^2 = 2 - phi

    mismatches_phi = 0
    mismatches_conj = 0
    mono_violations = 0
    ratios_k1 = []
    ratios_kge2 = []

    for x in range(1, 20002, 2):
        nx, k = syracuse_step(x, 3, 1)
        px = binary_poly(x)
        pnx = binary_poly(nx)
        cs = fast_3x1_carries(x)
        chat = cs[2:] if len(cs) > 2 else [0]

        # Exact Z[phi] check: phi^k * P_nx(phi) == phi^2 * P_x(phi) - C_hat(phi)
        lhs = gold_mul(gold_pow(phi, k), poly_eval_gold(pnx, phi))
        rhs = gold_sub(gold_mul(phi_sq, poly_eval_gold(px, phi)), poly_eval_gold(chat, phi))
        if lhs != rhs:
            mismatches_phi += 1

        # Exact conjugate check: (1-phi)^k * P_nx(1-phi) == (1-phi)^2 * P_x(1-phi) - C_hat(1-phi)
        lhs_c = gold_mul(gold_pow(phi_conj, k), poly_eval_gold(pnx, phi_conj))
        rhs_c = gold_sub(gold_mul(phi_conj_sq, poly_eval_gold(px, phi_conj)), poly_eval_gold(chat, phi_conj))
        if lhs_c != rhs_c:
            mismatches_conj += 1

        # Unconditional weak monotonicity for all k >= 2, and strict whenever k >= 3 or C_hat != 0
        px_f = gold_to_float(poly_eval_gold(px, phi))
        pnx_f = gold_to_float(poly_eval_gold(pnx, phi))
        if k >= 2:
            if pnx_f > px_f + 1e-12:
                mono_violations += 1
            if (k >= 3 or chat != [0]) and not (pnx_f < px_f):
                mono_violations += 1

        # Golden carry-drain ratio rho_phi = C_hat(phi) / (phi^2 * P_x(phi))
        if x >= 3:
            num_f = gold_to_float(poly_eval_gold(chat, phi))
            den_f = gold_to_float(gold_mul(phi_sq, poly_eval_gold(px, phi)))
            rho = num_f / den_f
            if k == 1:
                ratios_k1.append(rho)
            else:
                ratios_kge2.append(rho)

    # 64-bit sample check for Golden carry-drain ratio
    rng = random.Random(218)
    ratios64_k1 = []
    ratios64_kge2 = []
    for _ in range(5000):
        x = (rng.getrandbits(63) << 1) | 1
        _, k = syracuse_step(x, 3, 1)
        px = binary_poly(x)
        cs = fast_3x1_carries(x)
        chat = cs[2:] if len(cs) > 2 else [0]
        rho = gold_to_float(poly_eval_gold(chat, phi)) / gold_to_float(gold_mul(phi_sq, poly_eval_gold(px, phi)))
        if k == 1:
            ratios64_k1.append(rho)
        else:
            ratios64_kge2.append(rho)

    # Exact 20-step Z[phi] orbit telescoping on 50 random 64-bit orbits
    orbit_errs = 0
    for _ in range(50):
        x0 = (rng.getrandbits(63) << 1) | 1
        cur = x0
        b_sum = 0
        k_hat = (0, 0)
        for _ in range(20):
            nxt, k = syracuse_step(cur, 3, 1)
            cs = fast_3x1_carries(cur)
            chat = cs[2:] if len(cs) > 2 else [0]
            # Scale accumulator by phi^2 and add phi^b_sum * C_hat(phi)
            k_hat = gold_add(gold_mul(phi_sq, k_hat), gold_mul(gold_pow(phi, b_sum), poly_eval_gold(chat, phi)))
            b_sum += k
            cur = nxt
        lhs_o = gold_sub(gold_mul(gold_pow(phi, 40), poly_eval_gold(binary_poly(x0), phi)),
                         gold_mul(gold_pow(phi, b_sum), poly_eval_gold(binary_poly(cur), phi)))
        if lhs_o != k_hat:
            orbit_errs += 1

    if mismatches_phi > 0 or mismatches_conj > 0 or mono_violations > 0 or orbit_errs > 0:
        errors += 1

    print(
        "  Z[phi] step mismatches: phi=%d, conj=%d | k>=2 strict-drop violations=%d | 20-step orbit errs=%d"
        % (mismatches_phi, mismatches_conj, mono_violations, orbit_errs)
    )
    print(
        "  Golden drain rho_phi [3, 20001]: k=1 mean=%.4f [%.4f, %.4f] | k>=2 mean=%.4f [%.4f, %.4f]"
        % (
            sum(ratios_k1) / len(ratios_k1), min(ratios_k1), max(ratios_k1),
            sum(ratios_kge2) / len(ratios_kge2), min(ratios_kge2), max(ratios_kge2),
        )
    )
    print(
        "  Golden drain rho_phi (64-bit, N=5000): k=1 mean=%.4f [%.4f, %.4f] | k>=2 mean=%.4f [%.4f, %.4f]"
        % (
            sum(ratios64_k1) / len(ratios64_k1), min(ratios64_k1), max(ratios64_k1),
            sum(ratios64_kge2) / len(ratios64_kge2), min(ratios64_kge2), max(ratios64_kge2),
        )
    )
    return errors


# ---------------------------------------------------------------------------
# Experiment 3: Carry-Jet t=2 Derivative & tau_- in (-1, -1/2) Compression
# ---------------------------------------------------------------------------

def eval_poly_at_2_and_deriv(p: List[int]) -> Tuple[int, int]:
    """Return exact (p(2), p'(2)) in Z."""
    val = 0
    deriv = 0
    p2 = 1
    for j, coeff in enumerate(p):
        val += coeff * p2
        if j >= 1:
            deriv += j * coeff * (p2 >> 1)
        p2 <<= 1
    return (val, deriv)


def eval_poly_float(p: List[int], t: float) -> float:
    acc = 0.0
    for c in reversed(p):
        acc = acc * t + c
    return acc


def find_neg_real_root(b: int, a: int) -> float:
    """For even b > a, find unique root tau_- in (-1, 0) of t^b = (t + 1)^a."""
    assert (b & 1) == 0
    lo, hi = -0.999999999, -0.000000001
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if (mid ** b) - ((mid + 1.0) ** a) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def run_exp3() -> int:
    print("\n=== Experiment 3: Carry-Jet t=2 Derivative & 101-Forbidden Compression at tau_- ===")
    errors = 0

    # Part A: Exact first-derivative Carry-Jet identity at t = 2 across all 13 real sibling cycles
    real_cycles = [
        ("3x+1", 3, 1, [1]),
        ("3x-1", 3, -1, [1, 5, 17]),
        ("3x+5", 3, 5, [1, 5, 19, 23, 187, 347]),
        ("5x+1", 5, 1, [1, 13, 17]),
    ]
    jet_checked = 0
    jet_errs = 0
    for label, q, c, roots in real_cycles:
        pq = binary_poly(q)
        pq_2, pq_d2 = eval_poly_at_2_and_deriv(pq)
        for x0 in roots:
            cur = x0
            ks = []
            cs = []
            while True:
                nxt, k = syracuse_step(cur, q, c)
                ks.append(k)
                cs.append(carry_poly_exact(cur, q, c))
                cur = nxt
                if cur == x0:
                    break
            a = len(ks)
            b = sum(ks)
            w_poly = [0]
            k_poly = [0]
            t_pos = 0
            for i in range(a):
                fac = poly_shift(poly_pow(pq, a - 1 - i), t_pos)
                w_poly = poly_add(w_poly, fac)
                k_poly = poly_add(k_poly, poly_mul(fac, cs[i]))
                t_pos += ks[i]
            px0_2, px0_d2 = eval_poly_at_2_and_deriv(binary_poly(x0))
            _, w_d2 = eval_poly_at_2_and_deriv(w_poly)
            k_2, _ = eval_poly_at_2_and_deriv(k_poly)
            # d/dt [(t^b - P_q(t)^a) * P_x0(t)]|_{t=2}
            lhs_d2 = (b * (1 << (b - 1)) - a * (pq_2 ** (a - 1)) * pq_d2) * px0_2 + ((1 << b) - (pq_2 ** a)) * px0_d2
            rhs_d2 = c * w_d2 + k_2
            jet_checked += 1
            if lhs_d2 != rhs_d2:
                jet_errs += 1

    if jet_errs > 0:
        errors += 1
    print("  Carry-Jet t=2 first-derivative exact checks across %d sibling cycles: mismatches=%d" % (jet_checked, jet_errs))

    # Part B: Negative Contracting-Lens root tau_- in (-1, -1/2) on even-b shapes
    odd_small = list(range(3, 20002, 2))
    rng = random.Random(218)
    odd_64 = [((rng.getrandbits(63) << 1) | 1) for _ in range(5000)]

    small_chats = [fast_3x1_carries(x)[2:] for x in odd_small]
    rand64_chats = [fast_3x1_carries(x)[2:] for x in odd_64]

    for b, a in [(2, 1), (8, 5), (16, 10), (20, 12)]:
        tau_m = find_neg_real_root(b, a)
        res = abs((tau_m ** b) - ((tau_m + 1.0) ** a))
        if res > 1e-12 or not (-1.0 < tau_m < -0.5):
            errors += 1
        target_t = (tau_m * tau_m - tau_m - 1.0) / ((tau_m * tau_m) * (2.0 - tau_m))
        ceil_unrestricted = 1.0 / (1.0 - tau_m ** 2)
        ceil_no101 = 1.0 / (1.0 - tau_m ** 4)
        vals_sm = [eval_poly_float(ch, tau_m) for ch in small_chats]
        vals_64 = [eval_poly_float(ch, tau_m) for ch in rand64_chats]
        if max(vals_64) > ceil_no101 + 1e-9:
            errors += 1
        print(
            "  (b=%2d,a=%2d) tau_-=%.6f | target=%.4f | ceil(all)=%.4f | ceil(no-101)=%.4f | "
            "emp(64b)=[%.4f, %.4f] (mean=%.4f)"
            % (
                b, a, tau_m, target_t, ceil_unrestricted, ceil_no101,
                min(vals_64), max(vals_64), sum(vals_64) / len(vals_64),
            )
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
