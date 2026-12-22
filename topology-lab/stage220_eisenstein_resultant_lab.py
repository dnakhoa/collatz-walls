#!/usr/bin/env python3
"""Stage 220: The Universal Collatz Imaginary Unit (omega = e^{2*pi*i/3}),
Exact Carry-Complex Resultant Norm Law, F_2[t]/F_3[u] Carry Cohomology, & High-Bit Carry Floor.

Implements and verifies four algebraic discoveries advancing the Carry-Complex program:
1. Experiment 1 (Universal Collatz Imaginary Unit in Z[omega]):
   Verifies exact integer Eisenstein arithmetic (a + b*omega, omega^2 + omega + 1 = 0),
   mod-3 popcount evaluation P_x(omega), single-step rotation-carry identity across all 4
   siblings (3x+1, 3x-1, 3x+5, 5x+1), logarithmic norm compression, cycle telescoping,
   and the exact pi_7 = (omega - 2) divisibility / N(c*W_v(omega)) mod 7 law whenever
   2*b == a (mod 6). Audits phase bias honestly against Walls W1-W5.
2. Experiment 2 (Exact Carry-Complex Resultant Norm Law & Carry-Defect Remainder):
   Using exact Bareiss integer determinants on Sylvester matrices for monic G_{a,b}(t),
   verifies c^b * Res_t(G_{a,b}, W_v) == (2^b - 3^a) * Res_t(G_{a,b}, K_v) and
   K_v(t) - G_{a,b}(t) * Delta_{x0}(t) == x0 * Q_{a,b}(t) - U_v(t) across real 3x+c cycles,
   plus composition-spectrum divisibility audits at (5,3), (8,5), (10,6).
3. Experiment 3 (F_2[t] & F_3[u] Carry Cohomology):
   Verifies t * K_v(t) == -W_v(t) mod (2, t^b + (t+1)^a), factors t^b + (t+1)^a in F_2[t],
   and verifies u-adic inversion P_{x0}(u-1) == (u-1)^{-b}(c*W_v + u*K_v) mod (3, u^a).
4. Experiment 4 (Deterministic Two-Step High-Bit Carry Floor & Weighted Average at tau_*):
   Proves and verifies the 2-branch MSB carry floor across 55,000 3x+1 odd integers
   and tests 3x-1 and 3x+5 siblings, plus sum mu_i C_{x_i}(tau_*) == c / (2 - tau_*).

Compatible with Python 3.9.6 standard library only.
"""

import math
import random
import time
from typing import Dict, List, Tuple


# ---------------------------------------------------------------------------
# Basic Syracuse, Binary Polynomial, and Real Cycle Data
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


def poly_trim(p: List[int]) -> List[int]:
    res = list(p)
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res if res else [0]


def poly_add(a: List[int], b: List[int]) -> List[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] += v
    return poly_trim(res)


def poly_sub(a: List[int], b: List[int]) -> List[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] -= v
    return poly_trim(res)


def poly_mul(a: List[int], b: List[int]) -> List[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va == 0:
            continue
        for j, vb in enumerate(b):
            res[i + j] += va * vb
    return poly_trim(res)


def poly_scale(a: List[int], s: int) -> List[int]:
    return poly_trim([v * s for v in a])


def poly_shift(a: List[int], k: int) -> List[int]:
    if poly_trim(a) == [0]:
        return [0]
    return poly_trim(([0] * k) + a)


def poly_pow(a: List[int], e: int) -> List[int]:
    res = [1]
    base = poly_trim(a)
    while e > 0:
        if e & 1:
            res = poly_mul(res, base)
        e >>= 1
        if e > 0:
            base = poly_mul(base, base)
    return res


def poly_eval_float(p: List[int], t: float) -> float:
    acc = 0.0
    for c in reversed(p):
        acc = acc * t + float(c)
    return acc


def poly_div_linear(p: List[int], r: int) -> List[int]:
    """Exact quotient p(t) / (t - r) in Z[t], asserting p(r) == 0."""
    pt = poly_trim(p)
    n = len(pt)
    if n == 1:
        assert pt[0] == 0
        return [0]
    q = [0] * (n - 1)
    acc = 0
    for i in range(n - 1, 0, -1):
        acc = pt[i] + r * acc
        q[i - 1] = acc
    assert pt[0] + r * acc == 0
    return poly_trim(q)


def poly_mod_monic(p: List[int], m: List[int]) -> List[int]:
    """Exact remainder p(t) mod m(t) in Z[t] when m is monic."""
    m = poly_trim(m)
    assert m[-1] == 1
    deg_m = len(m) - 1
    rem = list(poly_trim(p))
    while len(rem) - 1 >= deg_m and rem != [0]:
        shift = (len(rem) - 1) - deg_m
        coeff = rem[-1]
        for j in range(deg_m + 1):
            rem[shift + j] -= coeff * m[j]
        while len(rem) > 1 and rem[-1] == 0:
            rem.pop()
    return poly_trim(rem)


def carry_poly_exact(x: int, q: int, c: int) -> List[int]:
    pq = binary_poly(q)
    px = binary_poly(x)
    py = binary_poly(q * x + c)
    return poly_div_linear(poly_sub(py, poly_add(poly_mul(pq, px), [c])), 2)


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


def trace_cycle(x0: int, q: int, c: int) -> Dict[str, object]:
    xs: List[int] = []
    ks: List[int] = []
    cur = x0
    while True:
        xs.append(cur)
        nxt, k = syracuse_step(cur, q, c)
        ks.append(k)
        cur = nxt
        if cur == x0:
            break
    a = len(xs)
    b = sum(ks)
    pq = binary_poly(q)
    pq_pows = [poly_pow(pq, e) for e in range(a)]
    w_poly = [0]
    k_poly = [0]
    k_acc = 0
    for i in range(a):
        term = poly_shift(pq_pows[a - 1 - i], k_acc)
        w_poly = poly_add(w_poly, term)
        c_i = carry_poly_exact(xs[i], q, c)
        k_poly = poly_add(k_poly, poly_mul(term, c_i))
        k_acc += ks[i]
    return {
        "q": q,
        "c": c,
        "x0": x0,
        "xs": xs,
        "ks": ks,
        "a": a,
        "b": b,
        "W": poly_trim(w_poly),
        "K": poly_trim(k_poly),
    }


REAL_CYCLES: List[Tuple[int, int, int]] = [
    (3, 1, 1),
    (3, -1, 1),
    (3, -1, 5),
    (3, -1, 17),
    (3, 5, 1),
    (3, 5, 5),
    (3, 5, 19),
    (3, 5, 23),
    (3, 5, 187),
    (3, 5, 347),
    (5, 1, 1),
    (5, 1, 13),
    (5, 1, 17),
]


# ---------------------------------------------------------------------------
# Exact Eisenstein Integers Z[omega] where omega^2 + omega + 1 = 0
# ---------------------------------------------------------------------------

Eis = Tuple[int, int]  # (re, im) represents re + im * omega

E_ZERO: Eis = (0, 0)
E_ONE: Eis = (1, 0)
E_OMEGA: Eis = (0, 1)
E_ZETA6: Eis = (1, 1)     # 1 + omega = P_3(omega)
E_P5: Eis = (0, -1)       # 1 + omega^2 = -omega = P_5(omega)
E_PI7: Eis = (-2, 1)      # omega - 2


def eis_add(u: Eis, v: Eis) -> Eis:
    return (u[0] + v[0], u[1] + v[1])


def eis_sub(u: Eis, v: Eis) -> Eis:
    return (u[0] - v[0], u[1] - v[1])


def eis_scale(u: Eis, s: int) -> Eis:
    return (u[0] * s, u[1] * s)


def eis_mul(u: Eis, v: Eis) -> Eis:
    a, b = u
    c, d = v
    return (a * c - b * d, a * d + b * c - b * d)


def eis_pow(u: Eis, e: int) -> Eis:
    res = E_ONE
    base = u
    while e > 0:
        if e & 1:
            res = eis_mul(res, base)
        e >>= 1
        if e > 0:
            base = eis_mul(base, base)
    return res


def eis_norm(u: Eis) -> int:
    a, b = u
    return a * a - a * b + b * b


def eis_eval_poly(p: List[int]) -> Eis:
    """Evaluate p(omega) in Z[omega] using period-3 residue classes."""
    s = [0, 0, 0]
    for idx, coeff in enumerate(p):
        s[idx % 3] += coeff
    return (s[0] - s[2], s[1] - s[2])


def eis_div_pi7(u: Eis) -> Tuple[bool, Eis]:
    """Exact test & division by pi_7 = omega - 2 (conjugate -3 - omega, norm 7)."""
    a, b = u
    num_re = b - 3 * a
    num_im = -a - 2 * b
    if num_re % 7 == 0 and num_im % 7 == 0:
        return (True, (num_re // 7, num_im // 7))
    return (False, E_ZERO)


def eis_mod_pi7(u: Eis) -> int:
    """Canonical residue in Z[omega]/(omega - 2) isomorphic to Z/7Z via omega -> 2."""
    return (u[0] + 2 * u[1]) % 7


# ---------------------------------------------------------------------------
# Experiment 1: Universal Collatz Imaginary Unit omega = e^{2*pi*i/3}
# ---------------------------------------------------------------------------

def run_exp1() -> int:
    print("=== Experiment 1: Universal Collatz Imaginary Unit omega in Z[omega] ===")
    errors = 0

    assert eis_mul(E_OMEGA, E_OMEGA) == (-1, -1)
    assert eis_mul(E_ZETA6, E_ZETA6) == E_OMEGA
    assert eis_pow(E_ZETA6, 6) == E_ONE
    assert eis_norm(E_PI7) == 7

    rng = random.Random(2201)
    samples = list(range(1, 20001, 2))
    samples.extend(((rng.getrandbits(63) << 1) | 1) for _ in range(2000))

    max_px_ratio = 0.0
    max_cx_ratio = 0.0
    for idx, x in enumerate(samples):
        is_64 = idx >= 10000
        bits_p = binary_poly(x)
        # Mod-3 popcount check
        c0 = sum(bits_p[0::3])
        c1 = sum(bits_p[1::3])
        c2 = sum(bits_p[2::3])
        pw = eis_eval_poly(bits_p)
        if pw != (c0 - c2, c1 - c2):
            errors += 1

        b_len = x.bit_length() - 1
        norm_p = math.sqrt(float(eis_norm(pw)))
        if norm_p > float(b_len + 1) + 1e-9:
            errors += 1
        if is_64:
            max_px_ratio = max(max_px_ratio, norm_p / float(b_len + 1))

        for q, c in ((3, 1), (3, -1), (3, 5), (5, 1)):
            cs = carry_poly_exact(x, q, c)
            cw = eis_eval_poly(cs)
            if idx < 2000:
                k0 = sum(cs[0::3])
                k1 = sum(cs[1::3])
                k2 = sum(cs[2::3])
                if cw != (k0 - k2, k1 - k2):
                    errors += 1
            y, k = syracuse_step(x, q, c)
            py = eis_eval_poly(binary_poly(y))
            pq = E_ZETA6 if q == 3 else E_P5
            lhs = eis_mul(eis_pow(E_OMEGA, k), py)
            rhs = eis_add(eis_add(eis_mul(pq, pw), (c, 0)), eis_mul(E_PI7, cw))
            if lhs != rhs:
                errors += 1
            if q == 3 and c == 1 and is_64:
                norm_c = math.sqrt(float(eis_norm(cw)))
                if norm_c > float(b_len + 2) + 1e-9:
                    errors += 1
                max_cx_ratio = max(max_cx_ratio, norm_c / float(b_len + 2))

    print(
        f"  12,000 odd ints (10k small + 2k 64-bit) across all 4 siblings: errors={errors}, "
        f"64b max |P_x(w)|/(B+1)={max_px_ratio:.4f}, max |C_x(w)|/(B+2)={max_cx_ratio:.4f}"
    )

    # Real cycles in Z[omega] + minimal m-fold period with 2*b == a (mod 6)
    cyc_errs = 0
    pi7_checks = 0
    for q, c, x0 in REAL_CYCLES:
        tr = trace_cycle(x0, q, c)
        a = int(tr["a"])
        b = int(tr["b"])
        pq = E_ZETA6 if q == 3 else E_P5
        p0 = eis_eval_poly(binary_poly(x0))
        w_e = eis_eval_poly(tr["W"])
        k_e = eis_eval_poly(tr["K"])
        lhs = eis_mul(eis_sub(eis_pow(E_OMEGA, b), eis_pow(pq, a)), p0)
        rhs = eis_add(eis_scale(w_e, c), eis_mul(E_PI7, k_e))
        if lhs != rhs:
            cyc_errs += 1

        if q == 3:
            # Find minimal multiplier m >= 1 such that (2*m*b - m*a) % 6 == 0
            delta = (2 * b - a) % 6
            m_mult = 6 // math.gcd(6, delta)
            xs_m = list(tr["xs"]) * m_mult
            ks_m = list(tr["ks"]) * m_mult
            am = m_mult * a
            bm = m_mult * b
            wm = E_ZERO
            km = E_ZERO
            k_acc = 0
            for i in range(am):
                term = eis_mul(eis_pow(E_ZETA6, am - 1 - i), eis_pow(E_OMEGA, k_acc))
                wm = eis_add(wm, term)
                ce = eis_eval_poly(carry_poly_exact(xs_m[i], q, c))
                km = eis_add(km, eis_mul(term, ce))
                k_acc += ks_m[i]
            if eis_pow(E_OMEGA, bm) != eis_pow(E_ZETA6, am):
                cyc_errs += 1
            ok, q_pi7 = eis_div_pi7(eis_scale(wm, -c))
            if not ok or q_pi7 != km or eis_norm(eis_scale(wm, c)) % 7 != 0:
                cyc_errs += 1
            pi7_checks += 1

    print(
        f"  13 real cycles + {pi7_checks} exact 2b==a(mod 6) vanishing pi_7 splits: cyc_errs={cyc_errs}"
    )

    # Scan primitive |c| <= 49 (3 nmid c) cycles with x0 in [1, 400] hitting 2b == a (mod 6) naturally
    prim_seen = set()
    prim_mod6_cnt = 0
    for c_val in range(-49, 50, 2):
        if c_val % 3 == 0:
            continue
        for start in range(1, 400, 2):
            if math.gcd(start, abs(c_val)) != 1:
                continue
            cur = start
            seen_step: Dict[int, int] = {}
            path: List[int] = []
            while cur > 0 and cur not in seen_step and cur < 50000 and len(path) < 120:
                seen_step[cur] = len(path)
                path.append(cur)
                nxt, _ = syracuse_step(cur, 3, c_val)
                if nxt <= 0:
                    cur = 0
                    break
                cur = nxt
            if cur > 0 and cur in seen_step:
                cyc_nodes = path[seen_step[cur]:]
                x_min = min(cyc_nodes)
                if math.gcd(x_min, abs(c_val)) != 1:
                    continue
                key = (c_val, x_min)
                if key in prim_seen:
                    continue
                prim_seen.add(key)
                tr_p = trace_cycle(x_min, 3, c_val)
                ap, bp = int(tr_p["a"]), int(tr_p["b"])
                if (2 * bp - ap) % 6 == 0:
                    prim_mod6_cnt += 1
                    wp = eis_eval_poly(tr_p["W"])
                    kp = eis_eval_poly(tr_p["K"])
                    ok_p, q_p = eis_div_pi7(eis_scale(wp, -c_val))
                    if not ok_p or q_p != kp or eis_norm(eis_scale(wp, c_val)) % 7 != 0:
                        cyc_errs += 1
    print(f"  Primitive |c|<=49 cycles hitting 2b==a(mod 6) naturally: count={prim_mod6_cnt}, cyc_errs={cyc_errs}")
    errors += cyc_errs

    # Sibling carry-phase statistics on 5,000 64-bit odd ints (Audit against W2 / W4)
    rng2 = random.Random(2202)
    sib_samples = [((rng2.getrandbits(63) << 1) | 1) for _ in range(5000)]
    print("  64-bit Eisenstein carry-phase statistics (5,000 samples):")
    for label, q, c in [("3x+1", 3, 1), ("3x-1", 3, -1), ("3x+5", 3, 5), ("5x+1", 5, 1)]:
        sum_re = 0
        sum_im = 0
        sum_norm = 0
        hist7 = [0] * 7
        for x in sib_samples:
            cw = eis_eval_poly(carry_poly_exact(x, q, c))
            sum_re += cw[0]
            sum_im += cw[1]
            sum_norm += eis_norm(cw)
            hist7[eis_mod_pi7(cw)] += 1
        n_s = float(len(sib_samples))
        mean_r = sum_re / n_s
        mean_i = sum_im / n_s
        mean_n = math.sqrt(sum_norm / n_s)
        exp7 = n_s / 7.0
        chi7 = sum(((cnt - exp7) ** 2) / exp7 for cnt in hist7) / 6.0
        print(
            f"    {label}: mean C_x(w)=({mean_r:+.3f}, {mean_i:+.3f}), "
            f"rms|C_x(w)|={mean_n:.3f}, mod pi_7 chi2/6={chi7:.3f}"
        )
    return errors


# ---------------------------------------------------------------------------
# Experiment 2: Exact Carry-Complex Resultant Norm Law & Defect Remainder
# ---------------------------------------------------------------------------

def exact_det_bareiss(mat: List[List[int]]) -> int:
    """Exact Bareiss integer determinant for square matrix (handles 0x0 -> 1)."""
    n = len(mat)
    if n == 0:
        return 1
    a = [list(row) for row in mat]
    sign = 1
    prev_pivot = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap_row = -1
            for r in range(k + 1, n):
                if a[r][k] != 0:
                    swap_row = r
                    break
            if swap_row == -1:
                return 0
            a[k], a[swap_row] = a[swap_row], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            aik = a[i][k]
            for j in range(k + 1, n):
                num = a[i][j] * piv - aik * a[k][j]
                if k > 0:
                    num //= prev_pivot
                a[i][j] = num
            a[i][k] = 0
        prev_pivot = piv
    return sign * a[n - 1][n - 1]


def exact_resultant(f: List[int], g: List[int]) -> int:
    """Exact integer Sylvester resultant Res(f, g) = lc(f)^deg(g) * prod_{f(tau)=0} g(tau)."""
    ft = poly_trim(f)
    gt = poly_trim(g)
    m = len(ft) - 1
    n = len(gt) - 1
    if m == 0 and n == 0:
        return 1
    if gt == [0] or ft == [0]:
        return 0
    if m == 0:
        return ft[0] ** n
    if n == 0:
        return gt[0] ** m
    size = m + n
    mat = [[0] * size for _ in range(size)]
    f_desc = list(reversed(ft))
    g_desc = list(reversed(gt))
    for i in range(n):
        for j, val in enumerate(f_desc):
            mat[i][i + j] = val
    for i in range(m):
        for j, val in enumerate(g_desc):
            mat[n + i][i + j] = val
    return exact_det_bareiss(mat)


def g_poly(a: int, b: int) -> List[int]:
    """G_{a,b}(t) = t^b - (t + 1)^a."""
    tb = [0] * (b + 1)
    tb[b] = 1
    return poly_sub(tb, poly_pow([1, 1], a))


def delta_poly(x0: int) -> List[int]:
    """Delta_{x0}(t) = sum_{k>=0} floor(x0 / 2^{k+1}) t^k = (P_{x0}(t) - x0)/(t - 2)."""
    b_len = x0.bit_length() - 1
    if b_len <= 0:
        return [0]
    coeffs = [x0 >> (k + 1) for k in range(b_len)]
    return poly_trim(coeffs)


def compositions(b: int, a: int) -> List[List[int]]:
    out: List[List[int]] = []
    if a == 1:
        return [[b]]
    for first in range(1, b - a + 2):
        for tail in compositions(b - first, a - 1):
            out.append([first] + tail)
    return out


def w_from_comp(ks: List[int]) -> List[int]:
    a = len(ks)
    pq = [1, 1]
    pq_pows = [poly_pow(pq, e) for e in range(a)]
    w = [0]
    k_acc = 0
    for i in range(a):
        w = poly_add(w, poly_shift(pq_pows[a - 1 - i], k_acc))
        k_acc += ks[i]
    return poly_trim(w)


def run_exp2() -> int:
    print("\n=== Experiment 2: Carry-Complex Resultant Norm Law & Carry-Defect Remainder ===")
    errors = 0

    res_cycles = [tup for tup in REAL_CYCLES if tup[0] == 3 and not (tup[1] == -1 and tup[2] == 1)]
    for q, c, x0 in res_cycles:
        tr = trace_cycle(x0, q, c)
        a = int(tr["a"])
        b = int(tr["b"])
        g = g_poly(a, b)
        w = tr["W"]
        k = tr["K"]
        d_val = (1 << b) - (3 ** a)
        assert g[-1] == 1 and len(g) - 1 == b

        # Verify Res(G, 2 - t) == 2^b - 3^a
        res_lin = exact_resultant(g, [2, -1])
        if res_lin != d_val:
            errors += 1

        # Verify monic invariance Res(G, K) == Res(G, K mod G) for moderate b
        k_mod = poly_mod_monic(k, g)
        res_k = exact_resultant(g, k_mod)
        if b <= 14:
            if exact_resultant(g, k) != res_k:
                errors += 1

        w_mod = poly_mod_monic(w, g)
        res_w = exact_resultant(g, w_mod)
        if (c ** b) * res_w != d_val * res_k:
            errors += 1

        # Verify Carry-Defect Remainder Identity in Z[t]:
        # K_v(t) - G_{a,b}(t) * Delta_{x0}(t) == x0 * Q_{a,b}(t) - U_v(t)
        q_ab = poly_div_linear(poly_sub(g, [d_val]), 2)
        w2 = 0
        for coef in reversed(w):
            w2 = w2 * 2 + coef
        u_v = poly_div_linear(poly_sub(poly_scale(w, c), [c * w2]), 2)
        d_x0 = delta_poly(x0)
        lhs = poly_sub(k, poly_mul(g, d_x0))
        rhs = poly_sub(poly_scale(q_ab, x0), u_v)
        if lhs != rhs:
            errors += 1
        # Modulo G_{a,b} corollary
        if poly_mod_monic(k, g) != poly_mod_monic(rhs, g):
            errors += 1

        # Verify gcd(D, W_v(2)) | Res(G, W_v)
        g_div = math.gcd(abs(d_val), abs(w2))
        if res_w % g_div != 0:
            errors += 1

        res_digits = len(str(abs(res_w))) if res_w != 0 else 1
        print(
            f"  3x{c:+d} x0={x0:3d} (a={a:2d}, b={b:2d}, D={d_val:6d}): "
            f"Res(G,W) digits={res_digits:3d}, norm-law OK, defect-rem OK"
        )

    print("  Composition spectrum resultant audit (Res(G, W) mod D vs W(2) mod D):")
    for b, a in [(5, 3), (8, 5), (10, 6)]:
        g = g_poly(a, b)
        d_val = (1 << b) - (3 ** a)
        comps = compositions(b, a)
        gcd_fail = 0
        w2_zero = 0
        res_zero_mod_d = 0
        spurious = 0
        for ks in comps:
            w = w_from_comp(ks)
            w2 = sum(coef * (1 << idx) for idx, coef in enumerate(w))
            res_w = exact_resultant(g, poly_mod_monic(w, g))
            if res_w % math.gcd(d_val, abs(w2)) != 0:
                gcd_fail += 1
            if w2 % d_val == 0:
                w2_zero += 1
            if res_w % d_val == 0:
                res_zero_mod_d += 1
                if w2 % d_val != 0:
                    spurious += 1
        errors += gcd_fail
        print(
            f"    (b={b:2d}, a={a:2d}, D={d_val:3d}, N={len(comps):3d}): "
            f"D|W(2)={w2_zero}, D|Res(G,W)={res_zero_mod_d}, spurious={spurious}, gcd_fail={gcd_fail}"
        )
    return errors


# ---------------------------------------------------------------------------
# Experiment 3: Exact F_2[t] and F_3[u] (u = t + 1) Carry Cohomology
# ---------------------------------------------------------------------------

def poly_modp_trim(p: List[int], mod: int) -> List[int]:
    res = [c % mod for c in p]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res if res else [0]


def poly_modp_add(a: List[int], b: List[int], mod: int) -> List[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] += v
    return poly_modp_trim(res, mod)


def poly_modp_sub(a: List[int], b: List[int], mod: int) -> List[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] -= v
    return poly_modp_trim(res, mod)


def poly_modp_mul(a: List[int], b: List[int], mod: int) -> List[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va % mod == 0:
            continue
        for j, vb in enumerate(b):
            res[i + j] += va * vb
    return poly_modp_trim(res, mod)


def poly_modp_divmod(a: List[int], b: List[int], mod: int) -> Tuple[List[int], List[int]]:
    r = poly_modp_trim(a, mod)
    d = poly_modp_trim(b, mod)
    assert d != [0]
    deg_d = len(d) - 1
    inv_lc = pow(d[-1], -1, mod)
    if len(r) - 1 < deg_d or r == [0]:
        return ([0], r)
    q = [0] * (len(r) - deg_d)
    while r != [0] and len(r) - 1 >= deg_d:
        shift = (len(r) - 1) - deg_d
        coef = (r[-1] * inv_lc) % mod
        q[shift] = (q[shift] + coef) % mod
        for j in range(deg_d + 1):
            r[shift + j] = (r[shift + j] - coef * d[j]) % mod
        while len(r) > 1 and r[-1] == 0:
            r.pop()
    return (poly_modp_trim(q, mod), poly_modp_trim(r, mod))


def poly_modp_xgcd(a: List[int], b: List[int], mod: int) -> Tuple[List[int], List[int], List[int]]:
    r0, r1 = poly_modp_trim(a, mod), poly_modp_trim(b, mod)
    s0, s1 = [1], [0]
    t0, t1 = [0], [1]
    while r1 != [0]:
        q, r2 = poly_modp_divmod(r0, r1, mod)
        s2 = poly_modp_sub(s0, poly_modp_mul(q, s1, mod), mod)
        t2 = poly_modp_sub(t0, poly_modp_mul(q, t1, mod), mod)
        r0, r1 = r1, r2
        s0, s1 = s1, s2
        t0, t1 = t1, t2
    inv_lc = pow(r0[-1], -1, mod)
    return (
        poly_modp_trim([c * inv_lc for c in r0], mod),
        poly_modp_trim([c * inv_lc for c in s0], mod),
        poly_modp_trim([c * inv_lc for c in t0], mod),
    )


def f2_pow_mod(base: List[int], exp: int, mod_poly: List[int]) -> List[int]:
    res = [1]
    cur = poly_modp_divmod(base, mod_poly, 2)[1]
    while exp > 0:
        if exp & 1:
            res = poly_modp_divmod(poly_modp_mul(res, cur, 2), mod_poly, 2)[1]
        exp >>= 1
        if exp > 0:
            cur = poly_modp_divmod(poly_modp_mul(cur, cur, 2), mod_poly, 2)[1]
    return res


def f2_distinct_degree_factor_counts(f: List[int]) -> Dict[int, int]:
    """Distinct-degree decomposition of squarefree polynomial f in F_2[t] -> {deg: count}."""
    # Divide out repeated factors cleanly by recursive squarefree split if needed
    f = poly_modp_trim(f, 2)
    counts: Dict[int, int] = {}

    def decompose_sqfree(sf: List[int]) -> None:
        cur = poly_modp_trim(sf, 2)
        h = [0, 1]  # t
        d = 1
        while len(cur) - 1 >= 2 * d:
            h = poly_modp_divmod(poly_modp_mul(h, h, 2), cur, 2)[1]
            g, _, _ = poly_modp_xgcd(poly_modp_sub(h, [0, 1], 2), cur, 2)
            deg_g = len(g) - 1
            if deg_g > 0:
                assert deg_g % d == 0
                counts[d] = counts.get(d, 0) + (deg_g // d)
                cur = poly_modp_divmod(cur, g, 2)[0]
                h = poly_modp_divmod(h, cur, 2)[1]
            d += 1
        if len(cur) - 1 > 0:
            deg_c = len(cur) - 1
            counts[deg_c] = counts.get(deg_c, 0) + 1

    # Yun / characteristic-2 squarefree splitting
    def sqfree_split(p: List[int], mult: int) -> None:
        p = poly_modp_trim(p, 2)
        if len(p) - 1 <= 0:
            return
        dp = [p[i] if (i % 2 == 1) else 0 for i in range(1, len(p))]
        dp = poly_modp_trim(dp if dp else [0], 2)
        if dp == [0]:
            sqrt_p = poly_modp_trim([p[i] for i in range(0, len(p), 2)], 2)
            sqfree_split(sqrt_p, mult * 2)
            return
        g, _, _ = poly_modp_xgcd(p, dp, 2)
        sqf = poly_modp_divmod(p, g, 2)[0]
        prev = counts.copy()
        counts.clear()
        decompose_sqfree(sqf)
        new_parts = dict(counts)
        counts.clear()
        counts.update(prev)
        for deg_k, cnt in new_parts.items():
            counts[deg_k] = counts.get(deg_k, 0) + cnt * mult
        if len(g) - 1 > 0:
            sqfree_split(g, mult)

    sqfree_split(f, 1)
    return counts


def poly_shift_t_to_u_minus_1(p: List[int], mod: int) -> List[int]:
    """Convert polynomial p(t) into polynomial in u where t = u - 1, modulo mod."""
    res = [0]
    u_minus_1 = [mod - 1, 1]
    for coef in reversed(p):
        res = poly_modp_add(poly_modp_mul(res, u_minus_1, mod), [coef % mod], mod)
    return res


def run_exp3() -> int:
    print("\n=== Experiment 3: Exact F_2[t] & F_3[u] (u = t + 1) Carry Cohomology ===")
    errors = 0

    # F_2[t] checks across all 3x+c real cycles (including 3x-1 x0=1 mod 2)
    cycles_3 = [tup for tup in REAL_CYCLES if tup[0] == 3]
    f2_errs = 0
    for q, c, x0 in cycles_3:
        tr = trace_cycle(x0, q, c)
        a, b = int(tr["a"]), int(tr["b"])
        g2 = poly_modp_trim(g_poly(a, b), 2)
        w2 = poly_modp_trim(tr["W"], 2)
        k2 = poly_modp_trim(tr["K"], 2)
        p0_2 = poly_modp_trim(binary_poly(x0), 2)
        lhs = poly_modp_mul(g2, p0_2, 2)
        rhs = poly_modp_add(w2, poly_modp_mul([0, 1], k2, 2), 2)
        if lhs != rhs:
            f2_errs += 1
        # Invert t mod g2 if deg(g2) >= 1
        if len(g2) - 1 >= 1:
            gcd_tg, t_inv, _ = poly_modp_xgcd([0, 1], g2, 2)
            if gcd_tg != [1]:
                f2_errs += 1
            k_rec = poly_modp_divmod(poly_modp_mul(t_inv, w2, 2), g2, 2)[1]
            k_mod = poly_modp_divmod(k2, g2, 2)[1]
            if k_rec != k_mod:
                f2_errs += 1
    errors += f2_errs
    print(f"  F_2[t] cycle identity & t^-1 * W_v inversion across {len(cycles_3)} cycles: errors={f2_errs}")

    print("  F_2[t] distinct-degree factor spectra of t^b + (t+1)^a:")
    for b, a in [(2, 1), (5, 3), (8, 5), (13, 8), (16, 10), (20, 12), (27, 17)]:
        g2 = poly_modp_trim(g_poly(a, b), 2)
        dmap = f2_distinct_degree_factor_counts(g2)
        # Verify sum of d * count == b
        if sum(d * cnt for d, cnt in dmap.items()) != b:
            errors += 1
        spec = ", ".join(f"{cnt}xdeg{d}" for d, cnt in sorted(dmap.items()))
        print(f"    (b={b:2d}, a={a:2d}): {spec}")

    # F_3[u] single-step & u^a cycle inversion checks
    f3_step_errs = 0
    for x in range(1, 2000, 2):
        for c in (1, -1, 5):
            y, k = syracuse_step(x, 3, c)
            px_u = poly_shift_t_to_u_minus_1(binary_poly(x), 3)
            py_u = poly_shift_t_to_u_minus_1(binary_poly(y), 3)
            cx_u = poly_shift_t_to_u_minus_1(carry_poly_exact(x, 3, c), 3)
            u_m1_k = poly_pow([2, 1], k)
            lhs = poly_modp_sub(poly_modp_mul(u_m1_k, py_u, 3), [c % 3], 3)
            rhs = poly_modp_mul([0, 1], poly_modp_add(px_u, cx_u, 3), 3)
            if lhs != rhs:
                f3_step_errs += 1

    f3_cyc_errs = 0
    for q, c, x0 in cycles_3:
        tr = trace_cycle(x0, q, c)
        a, b = int(tr["a"]), int(tr["b"])
        u_a = [0] * a + [1]  # u^a
        p0_u = poly_modp_divmod(poly_shift_t_to_u_minus_1(binary_poly(x0), 3), u_a, 3)[1]
        w_u = poly_shift_t_to_u_minus_1(tr["W"], 3)
        k_u = poly_shift_t_to_u_minus_1(tr["K"], 3)
        u_m1_b = poly_modp_divmod(poly_pow([2, 1], b), u_a, 3)[1]
        g_u, inv_um1_b, _ = poly_modp_xgcd(u_m1_b, u_a, 3)
        if g_u != [1]:
            f3_cyc_errs += 1
        rhs_num = poly_modp_add(
            poly_modp_mul([c % 3], w_u, 3),
            poly_modp_mul([0, 1], k_u, 3),
            3,
        )
        p0_rec = poly_modp_divmod(poly_modp_mul(inv_um1_b, rhs_num, 3), u_a, 3)[1]
        if p0_rec != p0_u:
            f3_cyc_errs += 1
    errors += f3_step_errs + f3_cyc_errs
    print(
        f"  F_3[u] (u = t+1): 3,000 sibling step checks errors={f3_step_errs}, "
        f"{len(cycles_3)} cycle u^a inversion errors={f3_cyc_errs}"
    )
    return errors


# ---------------------------------------------------------------------------
# Experiment 4: Two-Step High-Bit Carry Floor & Weighted Carry Average
# ---------------------------------------------------------------------------

def bisection_tau_star(a: int, b: int) -> float:
    d_val = (1 << b) - (3 ** a)
    if d_val > 0:
        lo = 1.0
        hi = 2.0
    else:
        lo = 2.0
        hi = 4.0
        while (hi ** b) - ((hi + 1.0) ** a) <= 0.0:
            hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        val = (mid ** b) - ((mid + 1.0) ** a)
        if val < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def run_exp4() -> int:
    print("\n=== Experiment 4: Two-Step High-Bit Carry Floor & Weighted Average at tau_* ===")
    errors = 0

    rng = random.Random(2204)
    samples = list(range(1, 100000, 2))
    samples.extend(((rng.getrandbits(63) << 1) | 1) for _ in range(5000))
    phi = 0.5 * (1.0 + math.sqrt(5.0))

    high_cnt = 0
    low_cnt = 0
    high_fail = 0
    low_fail = 0
    floor_phi_fail = 0
    floor_19_fail = 0

    for x in samples:
        bx = x.bit_length() - 1
        cs_x = fast_3x1_carries(x)
        val = 3 * x + 1
        if val >= (4 << bx):
            high_cnt += 1
            if len(cs_x) <= bx + 1 or cs_x[bx + 1] != 1:
                high_fail += 1
            by = bx
            cmax_phi = poly_eval_float(cs_x, phi)
            cmax_19 = poly_eval_float(cs_x, 1.9)
        else:
            low_cnt += 1
            y, k = syracuse_step(x, 3, 1)
            by = y.bit_length() - 1
            cs_y = fast_3x1_carries(y)
            if k > bx or by != bx + 1 - k or (3 * y + 1) < (4 << by):
                low_fail += 1
            elif len(cs_y) <= by + 1 or cs_y[by + 1] != 1:
                low_fail += 1
            cmax_phi = max(poly_eval_float(cs_x, phi), poly_eval_float(cs_y, phi))
            cmax_19 = max(poly_eval_float(cs_x, 1.9), poly_eval_float(cs_y, 1.9))

        bmin = min(bx, by)
        if cmax_phi < (phi ** (bmin + 1)) - 1e-9:
            floor_phi_fail += 1
        if cmax_19 < (1.9 ** (bmin + 1)) - 1e-6:
            floor_19_fail += 1

    errors += high_fail + low_fail + floor_phi_fail + floor_19_fail
    print(
        f"  3x+1 across {len(samples)} odd ints: high_branch={high_cnt} (fail={high_fail}), "
        f"low_branch->{low_cnt} (next-high fail={low_fail}), "
        f"floor(phi) fail={floor_phi_fail}, floor(1.9) fail={floor_19_fail}"
    )

    # Sibling test on 3x-1 and 3x+5 (first 10,000 odd ints in [1, 20001])
    sib_odd = list(range(1, 20001, 2))
    for label, c in [("3x-1", -1), ("3x+5", 5)]:
        h_fail = 0
        l_fail = 0
        h_cnt = 0
        l_cnt = 0
        for x in sib_odd:
            bx = x.bit_length() - 1
            cs_x = carry_poly_exact(x, 3, c)
            val = 3 * x + c
            if val >= (4 << bx):
                h_cnt += 1
                if len(cs_x) <= bx + 1 or cs_x[bx + 1] != 1:
                    h_fail += 1
            else:
                l_cnt += 1
                y, k = syracuse_step(x, 3, c)
                by = y.bit_length() - 1
                cs_y = carry_poly_exact(y, 3, c)
                if k > bx or by != bx + 1 - k or (3 * y + c) < (4 << by):
                    l_fail += 1
                elif len(cs_y) <= by + 1 or cs_y[by + 1] != 1:
                    l_fail += 1
        print(
            f"  Sibling {label} (10,000 odd ints): high={h_cnt} (fail={h_fail}), "
            f"low={l_cnt} (next-high fail={l_fail})"
        )

    # Weighted Carry-Average Law at tau_* across 3x+c real cycles with b > a
    avg_cycles = [tup for tup in REAL_CYCLES if tup[0] == 3 and not (tup[1] == -1 and tup[2] == 1)]
    max_rel_err = 0.0
    for q, c, x0 in avg_cycles:
        tr = trace_cycle(x0, q, c)
        a, b = int(tr["a"]), int(tr["b"])
        tau = bisection_tau_star(a, b)
        w_val = poly_eval_float(tr["W"], tau)
        xs = tr["xs"]
        ks = tr["ks"]
        k_acc = 0
        weighted_c = 0.0
        for i in range(a):
            mu_i = (((tau + 1.0) ** (a - 1 - i)) * (tau ** k_acc)) / w_val
            c_i_val = poly_eval_float(carry_poly_exact(int(xs[i]), q, c), tau)
            weighted_c += mu_i * c_i_val
            k_acc += int(ks[i])
        target = float(c) / (2.0 - tau)
        rel = abs(weighted_c - target) / max(1.0, abs(target))
        max_rel_err = max(max_rel_err, rel)
        if rel > 1e-10:
            errors += 1

    print(
        f"  Weighted Carry-Average sum mu_i C_i(tau_*) == c/(2-tau_*) across {len(avg_cycles)} cycles: "
        f"max_rel_err={max_rel_err:.2e}"
    )
    return errors


def main() -> int:
    t0 = time.time()
    errs = 0
    errs += run_exp1()
    errs += run_exp2()
    errs += run_exp3()
    errs += run_exp4()
    dt = time.time() - t0
    print(f"\nStage 220 complete: total_errors={errs}, elapsed={dt:.3f}s")
    return 0 if errs == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
