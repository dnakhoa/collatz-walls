#!/usr/bin/env python3
"""Stage 221: The Janus Horizon-Splice & Cooper-Pair Carry Calculus.

Implements and verifies three non-classical structures designed to break the
220-stage Five-Wall Lock (W1-W5):
1. Experiment 1 (Fermionic Cooper-Pair Carry Quantization vs Bosonic Pile-Up):
   Verifies across 55,000 odd 3x+1 integers (50,000 in [1, 100001] + 5,000 64-bit)
   that carries of (2*x)+x+1 satisfy Pauli exclusion (kappa_j in {0,1}), bottom
   anchor (kappa_0 = kappa_1 = 1), ZERO (1,0,1), and ZERO (0,1,0), forcing all
   1-packets and internal 0-gaps to have length >= 2 and 1 <= N_pkt <= (B+4)//4.
   Contrasts against 3x-1 (100% anchor fail), 3x+3/3x+5/3x+7 (bosonic kappa >= 2
   pile-up including monster cycles 187 and 347), and 5x+1 (>40% Cooper-pair breaks).
2. Experiment 2 (Illegal Janus Bit-Reversal Mirror Arithmetic & Non-Canceling D_Janus):
   Verifies (q*x + c)^rev == T(x)^rev and the exact integer Mirror Step Law
   across 12,000 odd ints and all 4 siblings, the Janus Mirror Cycle Law
   D_Janus * x0^rev == W_Janus and Splice Holonomy (W_Janus // D_Janus)^rev == x0
   across all 13 real cycles, plus all 62 primitive positive |c|<=49 cycles.
3. Experiment 3 (Closed-Horizon Seam Conservation & Near-Critical a=41 Stress Test):
   Verifies W_41 - W_0 == sum(alpha_i) - sum(k_i), 0 consecutive (0,0) in sigma_i,
   and O(1) mirror splice mismatch across 200 near-critical 64-bit orbits.

Compatible with Python 3.9.6 standard library only.
"""

from fractions import Fraction
import math
import random
import time
from typing import Dict, List, Tuple


# ---------------------------------------------------------------------------
# Basic Syracuse & Polynomial Helpers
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


def poly_div_t_minus_2(p: List[int]) -> List[int]:
    pt = poly_trim(p)
    n = len(pt)
    if n == 1:
        assert pt[0] == 0
        return [0]
    q = [0] * (n - 1)
    acc = 0
    for i in range(n - 1, 0, -1):
        acc = pt[i] + 2 * acc
        q[i - 1] = acc
    assert pt[0] + 2 * acc == 0
    return poly_trim(q)


def carry_poly_exact(x: int, q: int, c: int) -> List[int]:
    pq = binary_poly(q)
    px = binary_poly(x)
    py = binary_poly(q * x + c)
    return poly_div_t_minus_2(poly_sub(py, poly_add(poly_mul(pq, px), [c])))


# ---------------------------------------------------------------------------
# True Binary Multi-Addend Carry Extractors (for Experiment 1)
# ---------------------------------------------------------------------------

def true_carries_3x_plus_pos(x: int, c: int) -> List[int]:
    """True binary full-adder carries for (2*x) + x + c (c >= 1 odd)."""
    carries: List[int] = []
    cin = 0
    prev_bit = 0
    cur_x = x
    cur_c = c
    while cur_x > 0 or prev_bit > 0 or cur_c > 0 or cin > 0:
        bx = cur_x & 1
        bc = cur_c & 1
        cout = (prev_bit + bx + bc + cin) >> 1
        carries.append(cout)
        prev_bit = bx
        cin = cout
        cur_x >>= 1
        cur_c >>= 1
    while len(carries) > 1 and carries[-1] == 0:
        carries.pop()
    return carries if carries else [0]


def true_carries_3x_minus_1(x: int) -> List[int]:
    """True binary carries for (2*x) + (x - 1) for odd x >= 1."""
    xm1 = x - 1
    carries: List[int] = []
    cin = 0
    prev_bit = 0
    cur_xm1 = xm1
    cur_x = x
    while cur_x > 0 or cur_xm1 > 0 or prev_bit > 0 or cin > 0:
        b2 = prev_bit
        b1 = cur_xm1 & 1
        cout = (b2 + b1 + cin) >> 1
        carries.append(cout)
        prev_bit = cur_x & 1
        cin = cout
        cur_x >>= 1
        cur_xm1 >>= 1
    while len(carries) > 1 and carries[-1] == 0:
        carries.pop()
    return carries if carries else [0]


def true_carries_5x_plus_1(x: int) -> List[int]:
    """True binary carries for (4*x) + x + 1."""
    carries: List[int] = []
    cin = 1
    b2_prev2 = 0
    b2_prev1 = 0
    cur_x = x
    while cur_x > 0 or b2_prev1 > 0 or b2_prev2 > 0 or cin > 0:
        bx = cur_x & 1
        cout = (b2_prev2 + bx + cin) >> 1
        carries.append(cout)
        b2_prev2 = b2_prev1
        b2_prev1 = bx
        cin = cout
        cur_x >>= 1
    while len(carries) > 1 and carries[-1] == 0:
        carries.pop()
    return carries if carries else [0]


def decompose_packets(cs: List[int]) -> Tuple[List[int], List[int]]:
    """Decompose trimmed 0/1 sequence into maximal 1-packet lengths and internal 0-gap lengths."""
    one_runs: List[int] = []
    zero_gaps: List[int] = []
    i = 0
    n = len(cs)
    while i < n:
        if cs[i] == 1:
            j = i
            while j < n and cs[j] == 1:
                j += 1
            one_runs.append(j - i)
            i = j
        else:
            j = i
            while j < n and cs[j] == 0:
                j += 1
            if one_runs and j < n:
                zero_gaps.append(j - i)
            i = j
    return (one_runs, zero_gaps)


def has_pattern(cs: List[int], pat: Tuple[int, int, int]) -> bool:
    p0, p1, p2 = pat
    for i in range(len(cs) - 2):
        if cs[i] == p0 and cs[i + 1] == p1 and cs[i + 2] == p2:
            return True
    return False


# ---------------------------------------------------------------------------
# Experiment 1: Fermionic Cooper-Pair Carry Quantization vs Bosonic Pile-Up
# ---------------------------------------------------------------------------

def run_exp1() -> int:
    print("=== Experiment 1: Fermionic Cooper-Pair Carry Quantization vs Bosonic Pile-Up ===")
    errors = 0

    rng = random.Random(2211)
    samples = list(range(1, 100001, 2))
    samples.extend(((rng.getrandbits(63) << 1) | 1) for _ in range(5000))

    pauli_fail = 0
    anchor_fail = 0
    hit_101 = 0
    hit_010 = 0
    pkt_len_fail = 0
    gap_len_fail = 0
    pkt_cnt_fail = 0
    max_pkts_64 = 0
    sum_pkts_64 = 0
    cnt_64 = 0

    for idx, x in enumerate(samples):
        cs = true_carries_3x_plus_pos(x, 1)
        if idx < 2000:
            if cs != carry_poly_exact(x, 3, 1):
                errors += 1
        if any(k not in (0, 1) for k in cs):
            pauli_fail += 1
            continue
        if len(cs) < 2 or cs[0] != 1 or cs[1] != 1:
            anchor_fail += 1
        if has_pattern(cs, (1, 0, 1)):
            hit_101 += 1
        # Check internal (0,1,0) and also edge case of isolated trailing 1 after 0
        if has_pattern(cs, (0, 1, 0)) or (len(cs) >= 2 and cs[-2] == 0 and cs[-1] == 1):
            hit_010 += 1

        one_runs, zero_gaps = decompose_packets(cs)
        if any(r < 2 for r in one_runs):
            pkt_len_fail += 1
        if any(g < 2 for g in zero_gaps):
            gap_len_fail += 1
        b_len = x.bit_length() - 1
        n_pkt = len(one_runs)
        if n_pkt < 1 or n_pkt > (b_len + 4) // 4:
            pkt_cnt_fail += 1
        if idx >= 50000:
            cnt_64 += 1
            max_pkts_64 = max(max_pkts_64, n_pkt)
            sum_pkts_64 += n_pkt

    errors += pauli_fail + anchor_fail + hit_101 + hit_010 + pkt_len_fail + gap_len_fail + pkt_cnt_fail
    print(
        f"  3x+1 ({len(samples)} odd ints): pauli_fail={pauli_fail}, anchor_fail={anchor_fail}, "
        f"hit_101={hit_101}, hit_010={hit_010}, pkt<2={pkt_len_fail}, gap<2={gap_len_fail}, "
        f"N_pkt_bound_fail={pkt_cnt_fail}"
    )
    print(
        f"  3x+1 64-bit Cooper-pair packets (N={cnt_64}): max={max_pkts_64} (cap=16), "
        f"mean={sum_pkts_64 / float(cnt_64):.2f}"
    )

    # Sibling contrast across 5,000 64-bit odd ints (+ [1, 1001] sanity)
    rng_s = random.Random(2212)
    sib_64 = [((rng_s.getrandbits(63) << 1) | 1) for _ in range(5000)]

    # 3x - 1 anchor test
    anchor_3m1_ok = sum(1 for x in sib_64 if true_carries_3x_minus_1(x)[0] == 1)
    anchor_small_ok = sum(1 for x in range(1, 1001, 2) if true_carries_3x_minus_1(x)[0] == 1)
    if anchor_3m1_ok != 0 or anchor_small_ok != 0:
        errors += 1
    print(
        f"  Sibling 3x-1: kappa_0==1 count on 5,000 64-bit={anchor_3m1_ok}, "
        f"on 500 small={anchor_small_ok} (100% bottom-anchor failure)"
    )

    # 3x + 3, 3x + 5, 3x + 7 bosonic pile-up rates
    for c_val in (3, 5, 7):
        pileup = 0
        max_k_seen = 0
        for x in sib_64:
            cs = true_carries_3x_plus_pos(x, c_val)
            mk = max(cs)
            max_k_seen = max(max_k_seen, mk)
            if mk >= 2:
                pileup += 1
        print(
            f"  Sibling 3x+{c_val} (5,000 64-bit): bosonic pileup (max kappa>=2) = "
            f"{pileup}/5000 ({100.0 * pileup / 5000.0:.2f}%), max_kappa={max_k_seen}"
        )

    # 3x + 5 monster cycles x0=187 and x0=347 (a=17 steps each)
    for m_x0 in (187, 347):
        cur = m_x0
        pileup_steps = 0
        break_steps = 0
        max_k_cyc = 0
        for _ in range(17):
            cs = true_carries_3x_plus_pos(cur, 5)
            mk = max(cs)
            max_k_cyc = max(max_k_cyc, mk)
            if mk >= 2:
                pileup_steps += 1
            runs, gaps = decompose_packets([min(1, v) for v in cs])
            if mk >= 2 or any(r < 2 for r in runs) or any(g < 2 for g in gaps):
                break_steps += 1
            cur, _ = syracuse_step(cur, 3, 5)
        assert cur == m_x0
        print(
            f"  3x+5 monster cycle x0={m_x0} (a=17): bosonic pileup steps={pileup_steps}/17, "
            f"Cooper-breaking steps={break_steps}/17, max_kappa={max_k_cyc}"
        )

    # 5x + 1 Cooper-pair breaking rate
    p5_101 = 0
    p5_len1 = 0
    p5_any_break = 0
    for x in sib_64:
        cs = true_carries_5x_plus_1(x)
        h101 = has_pattern(cs, (1, 0, 1))
        runs, gaps = decompose_packets(cs)
        hlen1 = any(r < 2 for r in runs) or any(g < 2 for g in gaps)
        if h101:
            p5_101 += 1
        if hlen1:
            p5_len1 += 1
        if h101 or hlen1 or len(cs) < 2 or cs[0] != 1 or cs[1] != 1:
            p5_any_break += 1
    print(
        f"  Sibling 5x+1 (5,000 64-bit): 101_hits={p5_101}/5000 ({100.0 * p5_101 / 5000.0:.2f}%), "
        f"len1_breaks={p5_len1}/5000 ({100.0 * p5_len1 / 5000.0:.2f}%), "
        f"total_breaks={p5_any_break}/5000 ({100.0 * p5_any_break / 5000.0:.2f}%)"
    )
    return errors


# ---------------------------------------------------------------------------
# Experiment 2: Illegal Janus Bit-Reversal Mirror Arithmetic & D_Janus
# ---------------------------------------------------------------------------

def bit_reverse_pos(n: int) -> int:
    """Reverses binary bits of n > 0 from MSB B(n) down to bit 0."""
    assert n > 0
    b_len = n.bit_length()
    out = 0
    cur = n
    for _ in range(b_len):
        out = (out << 1) | (cur & 1)
        cur >>= 1
    return out


def carry_rev_exact_frac(cs: List[int], b_x: int, alpha: int) -> Fraction:
    """Exact C_x^rev = 2^(B_x + alpha - 1) * C_x(1/2) (pure integer whenever alpha >= d_q)."""
    top = b_x + alpha - 1
    acc = Fraction(0, 1)
    for j, kj in enumerate(cs):
        if kj == 0:
            continue
        exp = top - j
        if exp >= 0:
            acc += kj * (1 << exp)
        else:
            acc += Fraction(kj, 1 << (-exp))
    return acc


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


def trace_cycle(x0: int, q: int, c: int) -> Tuple[List[int], List[int]]:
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
    return (xs, ks)


def verify_janus_cycle(xs: List[int], ks: List[int], q: int, c: int) -> Tuple[int, int, int, int, bool]:
    """Verify exact Janus Mirror Cycle Law on cycle nodes xs, ks.

    Returns (errors, a, b, D_Janus, pure_int_ok).
    """
    a = len(xs)
    b = sum(ks)
    d_q = q.bit_length() - 1
    q_rev = bit_reverse_pos(q)
    assert q_rev == q  # 3->3, 5->5 palindromic in binary!

    alphas: List[int] = []
    sigmas: List[int] = []
    defects: List[Fraction] = []
    pure_int_ok = True

    for x in xs:
        bx = x.bit_length() - 1
        val = q * x + c
        b_val = val.bit_length() - 1
        alpha = b_val - bx
        sigma = alpha - d_q
        alphas.append(alpha)
        sigmas.append(sigma)
        cs = carry_poly_exact(x, q, c)
        c_rev = carry_rev_exact_frac(cs, bx, alpha)
        if c_rev.denominator != 1 or sigma < 0:
            pure_int_ok = False
        b_plus_a = bx + alpha
        term_c = Fraction(c * (1 << b_plus_a), 1) if b_plus_a >= 0 else Fraction(c, 1 << (-b_plus_a))
        defect = 3 * c_rev - term_c
        defects.append(defect)

    errs = 0
    if sum(alphas) != b:
        errs += 1

    # Telescope r_{i+1} = (q_rev * 2^sigma_i) * r_i - defect_i
    r0 = Fraction(bit_reverse_pos(xs[0]), 1)
    r_cur = r0
    mult = Fraction(1, 1)
    w_janus = Fraction(0, 1)
    for i in range(a):
        sig = sigmas[i]
        m_i = Fraction(q_rev * (1 << sig), 1) if sig >= 0 else Fraction(q_rev, 1 << (-sig))
        r_nxt_step = m_i * r_cur - defects[i]
        r_nxt_true = Fraction(bit_reverse_pos(xs[(i + 1) % a]), 1)
        if r_nxt_step != r_nxt_true:
            errs += 1
        mult *= m_i
        w_janus = m_i * w_janus + defects[i]
        r_cur = r_nxt_step

    d_janus_frac = mult - 1
    if d_janus_frac * r0 != w_janus:
        errs += 1

    if pure_int_ok:
        d_janus_int = (q_rev ** a) * (1 << (b - d_q * a)) - 1
        w_int = int(w_janus)
        if w_int != w_janus or d_janus_int != d_janus_frac or d_janus_int <= 0:
            errs += 1
        elif w_int % d_janus_int != 0 or bit_reverse_pos(w_int // d_janus_int) != xs[0]:
            errs += 1
        return (errs, a, b, d_janus_int, True)
    else:
        r0_rec = w_janus / d_janus_frac
        if r0_rec.denominator != 1 or bit_reverse_pos(int(r0_rec)) != xs[0]:
            errs += 1
        return (errs, a, b, 0, False)


def run_exp2() -> int:
    print("\n=== Experiment 2: Illegal Janus Bit-Reversal Mirror Arithmetic & Non-Canceling D_Janus ===")
    errors = 0

    rng = random.Random(2212)
    samples = list(range(1, 20001, 2))
    samples.extend(((rng.getrandbits(63) << 1) | 1) for _ in range(2000))

    step_errs = 0
    for x in samples:
        bx = x.bit_length() - 1
        rx = bit_reverse_pos(x)
        for q, c in ((3, 1), (3, -1), (3, 5), (5, 1)):
            d_q = q.bit_length() - 1
            q_rev = bit_reverse_pos(q)
            val = q * x + c
            y, _ = syracuse_step(x, q, c)
            if bit_reverse_pos(val) != bit_reverse_pos(y):
                step_errs += 1
            alpha = val.bit_length() - x.bit_length()
            sigma = alpha - d_q
            if sigma < 0:
                step_errs += 1
                continue
            c_rev = carry_rev_exact_frac(carry_poly_exact(x, q, c), bx, alpha)
            if c_rev.denominator != 1:
                step_errs += 1
                continue
            rhs = q_rev * (1 << sigma) * rx + c * (1 << (bx + alpha)) - 3 * int(c_rev)
            if rhs != bit_reverse_pos(y):
                step_errs += 1
    errors += step_errs
    print(f"  12,000 odd ints (10k small + 2k 64-bit) x 4 siblings: step_errs={step_errs}")

    print("  All 13 real cycles (D_fwd vs non-canceling D_Janus):")
    cyc_errs = 0
    for q, c, x0 in REAL_CYCLES:
        xs, ks = trace_cycle(x0, q, c)
        ce, a, b, dj, p_ok = verify_janus_cycle(xs, ks, q, c)
        cyc_errs += ce
        assert p_ok
        d_fwd = (1 << b) - (q ** a)
        dj_str = str(dj) if len(str(dj)) <= 18 else f"{len(str(dj))}d (~{dj:.2e})"
        print(
            f"    {q}x{c:+d} x0={x0:3d} (a={a:2d}, b={b:2d}): "
            f"D_fwd={d_fwd:8d} -> D_Janus={dj_str}, splice_ok={ce == 0}"
        )
    errors += cyc_errs

    # Exact 62 primitive positive cycles |c| <= 49, 3 nmid c (matching Stage 216 filter)
    prim_cnt = 0
    prim_int_cnt = 0
    prim_errs = 0
    for c_val in range(-49, 50, 2):
        if c_val % 3 == 0:
            continue
        seen = set()
        for x0 in range(1, 4000, 2):
            if math.gcd(x0, abs(c_val)) != 1 or x0 in seen:
                continue
            path: List[int] = []
            pos: Dict[int, int] = {}
            x = x0
            for _ in range(250):
                if x <= 0 or x > 2000000:
                    break
                if x in pos:
                    cyc_nodes = path[pos[x]:]
                    cyc_min = min(cyc_nodes)
                    if cyc_min in seen:
                        break
                    for u in cyc_nodes:
                        seen.add(u)
                    prim_cnt += 1
                    xs_p, ks_p = trace_cycle(cyc_min, 3, c_val)
                    ep, _, _, _, pok = verify_janus_cycle(xs_p, ks_p, 3, c_val)
                    prim_errs += ep
                    if pok:
                        prim_int_cnt += 1
                    break
                pos[x] = len(path)
                path.append(x)
                x, _ = syracuse_step(x, 3, c_val)

    errors += prim_errs
    if prim_cnt != 62:
        errors += 1
    print(
        f"  Primitive |c|<=49 positive cycle scan (3 nmid c): "
        f"cycles={prim_cnt} (pure_int_sigma>=0={prim_int_cnt}), errors={prim_errs}"
    )
    return errors


# ---------------------------------------------------------------------------
# Experiment 3: Closed-Horizon Conservation & Near-Critical a=41 Stress Test
# ---------------------------------------------------------------------------

def run_exp3() -> int:
    print("\n=== Experiment 3: Closed-Horizon Seam Conservation & Near-Critical 64-Bit (a=41) Stress ===")
    errors = 0

    rng = random.Random(2213)
    a_steps = 41
    # D_Janus minimum reference is 3^41, actual D_Janus = 3^41 * 2^(sum sigma) - 1
    seam_errs = 0
    no_00_errs = 0
    splice_hits = 0
    near_crit_count = 0
    rel_mismatches: List[float] = []
    near_crit_mismatches: List[float] = []

    for _ in range(200):
        x0 = (rng.getrandbits(63) << 1) | 1
        cur = x0
        w0 = x0.bit_length() - 1
        alphas: List[int] = []
        sigmas: List[int] = []
        ks: List[int] = []
        defects: List[int] = []

        for _step in range(a_steps):
            bx = cur.bit_length() - 1
            val = 3 * cur + 1
            alpha = val.bit_length() - cur.bit_length()
            sigma = alpha - 1
            nxt, k = syracuse_step(cur, 3, 1)
            c_rev = carry_rev_exact_frac(carry_poly_exact(cur, 3, 1), bx, alpha)
            assert c_rev.denominator == 1
            defect = 3 * int(c_rev) - (1 << (bx + alpha))
            alphas.append(alpha)
            sigmas.append(sigma)
            ks.append(k)
            defects.append(defect)
            cur = nxt

        wa = cur.bit_length() - 1
        sum_alpha = sum(alphas)
        sum_k = sum(ks)
        if wa - w0 != sum_alpha - sum_k:
            seam_errs += 1

        for i in range(a_steps - 1):
            if sigmas[i] == 0 and sigmas[i + 1] == 0:
                no_00_errs += 1

        # Exact Janus check: compute W_Janus and compare target W_Janus / D_Janus against x0^rev
        r0 = bit_reverse_pos(x0)
        ra = bit_reverse_pos(cur)
        mult = (3 ** a_steps) * (1 << (sum_alpha - a_steps))
        w_janus = 0
        for i in range(a_steps):
            m_i = 3 * (1 << sigmas[i])
            w_janus = m_i * w_janus + defects[i]
        # Verify open-orbit telescoping mult * r0 - ra == w_janus
        if mult * r0 - ra != w_janus:
            seam_errs += 1

        d_janus = mult - 1
        if w_janus % d_janus == 0 and w_janus > 0:
            q_cand = w_janus // d_janus
            if q_cand > 0 and bit_reverse_pos(q_cand) == x0:
                splice_hits += 1

        rel_mis = abs(ra - r0) / float(1 << w0)
        rel_mismatches.append(rel_mis)
        if abs(sum_k - 65) <= 4:
            near_crit_count += 1
            near_crit_mismatches.append(rel_mis)

    errors += seam_errs + no_00_errs
    rel_mismatches.sort()
    med_mis = rel_mismatches[len(rel_mismatches) // 2]
    min_mis = rel_mismatches[0]
    near_min = min(near_crit_mismatches) if near_crit_mismatches else 0.0
    print(
        f"  200 random 64-bit 41-step orbits: seam_errs={seam_errs}, consec_(0,0)_sigma_errs={no_00_errs}, "
        f"splice_hits={splice_hits}/200"
    )
    print(
        f"  Mirror discrepancy |x_41^rev - x_0^rev|/2^B0: min={min_mis:.4f}, median={med_mis:.4f}; "
        f"near-critical (|b-65|<=4, n={near_crit_count}) min={near_min:.4f}"
    )
    return errors


def main() -> int:
    t0 = time.time()
    errs = 0
    errs += run_exp1()
    errs += run_exp2()
    errs += run_exp3()
    dt = time.time() - t0
    print(f"\nStage 221 complete: total_errors={errs}, elapsed={dt:.3f}s")
    return 0 if errs == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
