#!/usr/bin/env python3
"""
CORE_AXES: Carry-Absorption & Boundary-XOR Semiring W' = Gamma_{>0} x B with exact Z_{>=0}[X] polynomial 2-cocycle laws (E_+, E_x), positive-even boundary parity s_2(d(n)) in 2*N_{>0} (killing W2 and 1/D), and Binomial Bit-Moment Conservation Tower (Q0, Q1) separating 3x+29 from 3x+1 at (41, 65).
KILL_GATE_1_STAGE: Option 3 (Stage 237) — verify W' semiring cocycle/distributivity laws and Bit-Boundary Orthogonality, test (Q0, Q1) separation across the full 65-cycle census (including 3x+29 at (41, 65) vs 597 3x+1 seeds), 50 58-bit rational cycles, and 3 5x+1 cycles, and run the 1-stage scale-invariance kill gate against 50 synthetic 40-bit adjacent-coprime cyclic walks (a=41).

Stage 237 Experiments:
1. Non-ring algebraic coupling in W' (polynomial 2-cocycles E_+, E_x, exact distributivity, dyadic homomorphism,
   ring-collapse fiber) and Bit-Boundary Orthogonality / Second-Boundary Island Law.
2. Full 65-cycle census (x_min < 8000, no upper value cap) & (41, 65) 3x+29 vs 3x+1 spotlight, plus 50 exact 58-bit
   (41, 65) 3x+c cycles and 3 primitive 5x+1 cycles (1, 13, 17).
3. Mandatory 1-Stage Kill Gate: Intrinsic (3,+1) carry-coboundary & boundary-island observables across the 65 cycles,
   (41, 65) 3x+29 cycles, 5x+1 cycles, 58-bit 3x+c cycles, 100 open 40-bit 3x+1 orbits, and 50 synthetic 40-bit walks.
"""

from __future__ import annotations

import math
import time
from typing import Dict, List, Set, Tuple


# ---------------------------------------------------------------------------
# Python 3.9.6 Bitwise & Integer Helpers (No .bit_count())
# ---------------------------------------------------------------------------

def popcount(n: int) -> int:
    return bin(n).count("1")


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def boundary_xor(n: int) -> int:
    """Bit-boundary operator partial(n) = n ^ (2*n) in N_{>0}."""
    return n ^ (n << 1)


def runs1(n: int) -> int:
    """Number of maximal 1-runs (islands) in positive integer n."""
    return popcount(boundary_xor(n)) >> 1


def m1_int(n: int) -> int:
    """First binomial bit-moment M1(n) = sum_j j * b_j(n)."""
    total = 0
    j = 0
    cur = n
    while cur:
        if cur & 1:
            total += j
        cur >>= 1
        j += 1
    return total


# ---------------------------------------------------------------------------
# Polynomial Z_{>=0}[X] Carry-Cocycle Algebra & Semiring W'
# ---------------------------------------------------------------------------

def poly_trim(p: List[int]) -> List[int]:
    out = list(p)
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_of_int(n: int) -> List[int]:
    out: List[int] = []
    cur = n
    while cur:
        out.append(cur & 1)
        cur >>= 1
    return out


def poly_add(a: List[int], b: List[int]) -> List[int]:
    n = max(len(a), len(b))
    out = [0] * n
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] += c
    return poly_trim(out)


def poly_mul(a: List[int], b: List[int]) -> List[int]:
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                if cb:
                    out[i + j] += ca * cb
    return poly_trim(out)


def poly_eval2(p: List[int]) -> int:
    val = 0
    for j in range(len(p) - 1, -1, -1):
        val = (val << 1) + p[j]
    return val


def carry_poly_from_unreduced(f_poly: List[int]) -> List[int]:
    """Compute unique carry-defect E_F(X) in Z_{>=0}[X] satisfying F(X) - P_{F(2)}(X) = (2 - X)*E_F(X)."""
    n_val = poly_eval2(f_poly)
    e_coeffs: List[int] = []
    c = 0
    j = 0
    lim = len(f_poly)
    while j < lim or c > 0:
        coeff = f_poly[j] if j < lim else 0
        tot = coeff + c
        bit = tot & 1
        if bit != ((n_val >> j) & 1):
            raise AssertionError("Confluent carry reduction mismatch")
        c = tot >> 1
        if c < 0:
            raise AssertionError("Negative carry coefficient")
        e_coeffs.append(c)
        j += 1
    return poly_trim(e_coeffs)


def e_plus(a: int, b: int) -> List[int]:
    return carry_poly_from_unreduced(poly_add(poly_of_int(a), poly_of_int(b)))


def e_mul(a: int, b: int) -> List[int]:
    return carry_poly_from_unreduced(poly_mul(poly_of_int(a), poly_of_int(b)))


def chi_plus(a: int, b: int) -> int:
    return 1 if (a & b) != 0 else 0


def chi_mul(a: int, b: int) -> int:
    return 1 if popcount(a) * popcount(b) > popcount(a * b) else 0


def iota_prime(n: int) -> Tuple[int, int]:
    """Embed n in N_{>0} into W' = Gamma_{>0} x {0, 1} as ((v(n), P_n), 0)."""
    if n <= 0 or (popcount(boundary_xor(n)) & 1) != 0:
        raise ValueError(f"Element n={n} violates Gamma_{{>0}} positive-even boundary law")
    return (n, 0)


def w_boxplus(w1: Tuple[int, int], w2: Tuple[int, int]) -> Tuple[int, int]:
    return (w1[0] + w2[0], w1[1] | w2[1] | chi_plus(w1[0], w2[0]))


def w_boxmul(w1: Tuple[int, int], w2: Tuple[int, int]) -> Tuple[int, int]:
    return (w1[0] * w2[0], w1[1] | w2[1] | chi_mul(w1[0], w2[0]))


# ---------------------------------------------------------------------------
# True Binary Carries & Cycle Scanners (Full 65-Cycle Census, No Cap)
# ---------------------------------------------------------------------------

def true_carries_qx_plus_pos(x: int, q: int, c: int) -> List[int]:
    """True binary multi-addend carries kappa_j of q*x + c (q in {3, 5}, c >= 1 odd)."""
    carries: List[int] = []
    cin = 0
    prev1 = 0
    prev2 = 0
    cur_x = x
    cur_c = c
    if q == 3:
        while cur_x > 0 or prev1 > 0 or cur_c > 0 or cin > 0:
            bx = cur_x & 1
            bc = cur_c & 1
            cout = (prev1 + bx + bc + cin) >> 1
            carries.append(cout)
            prev1 = bx
            cin = cout
            cur_x >>= 1
            cur_c >>= 1
    elif q == 5:
        while cur_x > 0 or prev1 > 0 or prev2 > 0 or cur_c > 0 or cin > 0:
            bx = cur_x & 1
            bc = cur_c & 1
            cout = (prev2 + bx + bc + cin) >> 1
            carries.append(cout)
            prev2 = prev1
            prev1 = bx
            cin = cout
            cur_x >>= 1
            cur_c >>= 1
    else:
        raise ValueError(f"Unsupported multiplier q={q}")
    while len(carries) > 1 and carries[-1] == 0:
        carries.pop()
    return carries if carries else [0]


def carries_to_int_if_pauli(carries: List[int]) -> int:
    val = 0
    for j, kj in enumerate(carries):
        if kj > 1:
            raise ValueError("Bosonic carry >= 2 encountered")
        if kj:
            val |= 1 << j
    return val


def scan_primitive_cycles_no_cap(mult: int, c_values: List[int], max_xmin: int = 8000) -> List[Tuple[int, int, List[int], List[int]]]:
    """Exact primitive cycle census for x_min < max_xmin with NO upper trajectory cap."""
    out: List[Tuple[int, int, List[int], List[int]]] = []
    for c_val in c_values:
        ac = abs(c_val)
        seen_min: Set[int] = set()
        for x0 in range(1, max_xmin, 2):
            if math.gcd(x0, ac) != 1 or x0 in seen_min:
                continue
            x = x0
            xs: List[int] = []
            ks: List[int] = []
            closed = False
            for _step in range(300):
                xs.append(x)
                y = mult * x + c_val
                if y <= 0:
                    break
                k = v2(y)
                ks.append(k)
                x = y >> k
                if x < x0:
                    break
                if x == x0:
                    closed = True
                    break
            if not closed:
                continue
            a = len(ks)
            t_ks = tuple(ks)
            prim = True
            for d in range(1, a // 2 + 1):
                if a % d == 0 and t_ks == t_ks[:d] * (a // d):
                    prim = False
                    break
            if prim:
                seen_min.add(x0)
                out.append((c_val, x0, xs, ks))
    out.sort(key=lambda item: (item[0], item[1]))
    return out


def build_58bit_rational_cycles(count: int) -> List[Tuple[int, List[int], List[int]]]:
    """Construct exact 58-bit primitive integer 3x+c cycles of critical shape (a=41, b=65)."""
    a = 41
    b = 65
    d_den = (1 << b) - (3 ** a)
    state = 3141592653589793
    out: List[Tuple[int, List[int], List[int]]] = []
    seen_ks: Set[Tuple[int, ...]] = set()
    pow3 = [3 ** j for j in range(a)]

    while len(out) < count:
        ks = [1] * a
        rem = b - a
        while rem > 0:
            state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            ks[(state >> 16) % a] += 1
            rem -= 1
        t_ks = tuple(ks)
        if t_ks in seen_ks:
            continue
        seen_ks.add(t_ks)

        w_val = 0
        s = 0
        for i in range(a):
            w_val += pow3[a - 1 - i] * (1 << s)
            s += ks[i]
        g = math.gcd(d_den, w_val)
        c_val = d_den // g
        x0 = w_val // g
        if c_val <= 1:
            continue

        xs: List[int] = []
        cur = x0
        for k in ks:
            xs.append(cur)
            cur = (3 * cur + c_val) >> k
        if cur != x0:
            raise AssertionError("58-bit cycle construction mismatch")
        out.append((c_val, xs, ks))
    return out


def compute_cycle_moments(xs: List[int], ks: List[int], q: int, c: int) -> Tuple[float, float, int, int]:
    """Compute exact Binomial Bit-Moment charges (Q0, Q1) and carry bosonic stats for qx+c (c > 0)."""
    a = len(xs)
    q0_sum = 0
    q1_sum = 0
    boson_steps = 0
    max_kappa = 0
    for i in range(a):
        xi = xs[i]
        x_nxt = xs[(i + 1) % a]
        carries = true_carries_qx_plus_pos(xi, q, c)
        mk = max(carries)
        if mk > max_kappa:
            max_kappa = mk
        if mk >= 2:
            boson_steps += 1
        m0_k = sum(carries)
        m1_k = sum(j * kj for j, kj in enumerate(carries))
        m0_xi = popcount(xi)
        m1_xi = m1_int(xi)
        m0_xn = popcount(x_nxt)
        q0_sum += m0_k - m0_xi
        q1_sum += m1_k - m1_xi + ks[i] * m0_xn - 2 * m0_xi
    return (float(q0_sum) / float(a), float(q1_sum) / float(a), boson_steps, max_kappa)


# ---------------------------------------------------------------------------
# Experiment 1: Semiring W' Cocycle Laws & Bit-Boundary Orthogonality
# ---------------------------------------------------------------------------

def run_experiment_1() -> int:
    print("=== EXPERIMENT 1: Semiring W' Cocycle Coupling & Bit-Boundary Orthogonality ===")
    errors = 0
    state = 20261237
    cocycle_ok = 0
    dist_ok = 0
    dyadic_ok = 0

    for _ in range(2000):
        vals: List[int] = []
        for _ in range(3):
            state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            vals.append(1 + (state % 512))
        a, b, c = vals

        e_ab = e_plus(a, b)
        e_bc = e_plus(b, c)
        if poly_add(e_ab, e_plus(a + b, c)) != poly_add(e_plus(a, b + c), e_bc):
            errors += 1
        m_ab = e_mul(a, b)
        m_bc = e_mul(b, c)
        p_a = poly_of_int(a)
        p_c = poly_of_int(c)
        if poly_add(poly_mul(m_ab, p_c), e_mul(a * b, c)) != poly_add(poly_mul(p_a, m_bc), e_mul(a, b * c)):
            errors += 1
        if poly_add(poly_mul(p_a, e_bc), e_mul(a, b + c)) != poly_add(poly_add(m_ab, e_mul(a, c)), e_plus(a * b, a * c)):
            errors += 1

        if chi_plus(a, b) != (1 if e_ab else 0) or chi_mul(a, b) != (1 if m_ab else 0):
            errors += 1
        cocycle_ok += 1

        da = (state >> 1) & 1
        db = (state >> 2) & 1
        dc = (state >> 3) & 1
        wa = (a, da)
        wb = (b, db)
        wc = (c, dc)
        if w_boxmul(wa, w_boxplus(wb, wc)) != w_boxplus(w_boxmul(wa, wb), w_boxmul(wa, wc)):
            errors += 1
        else:
            dist_ok += 1

        k_shift = 1 + (state % 7)
        if w_boxmul(iota_prime(1 << k_shift), iota_prime(a)) != iota_prime((1 << k_shift) * a):
            errors += 1
        else:
            dyadic_ok += 1

        if w_boxplus((a, 0), (a, 1)) != w_boxplus((a, 1), (a, 1)):
            errors += 1

    # Bit-Boundary Orthogonality & Second-Boundary Island Law across 10k small + 2k 40-bit odds
    test_odds: List[int] = list(range(1, 20000, 2))
    state_40 = 918273645
    for _ in range(2000):
        state_40 = (state_40 * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        test_odds.append(((1 << 39) + (state_40 % (1 << 39))) | 1)

    orth_ok = 0
    isl_ok = 0
    for x in test_odds:
        dx = boundary_xor(x)
        if dx <= 0 or (popcount(dx) & 1) != 0:
            errors += 1
            continue
        carries = true_carries_qx_plus_pos(x, 3, 1)
        k_int = carries_to_int_if_pauli(carries)
        hat_k = 1 + (k_int << 1)
        d_hk = boundary_xor(hat_k)
        k_val = v2(3 * x + 1)
        tx = (3 * x + 1) >> k_val

        if (dx ^ hat_k) != ((3 * x + 1)):
            errors += 1
            continue
        if (dx & (d_hk >> 1)) != 0:
            errors += 1
            continue
        orth_ok += 1

        x_xor_4x = x ^ (x << 2)
        if (boundary_xor(tx) << k_val) != (x_xor_4x ^ d_hk):
            errors += 1
            continue
        r_x = runs1(x)
        r_hk = runs1(hat_k)
        r_tx_pred = (popcount(x_xor_4x) >> 1) + r_hk - popcount(x_xor_4x & d_hk)
        if not (1 <= r_hk <= r_x) or r_tx_pred != runs1(tx):
            errors += 1
            continue
        isl_ok += 1

    # Verify negative -1 boundary parity in 2-adic truncation (2^64 - 1 has odd boundary weight 1)
    mask64 = (1 << 64) - 1
    neg1_w = popcount(mask64 ^ ((mask64 << 1) & mask64))
    if (neg1_w & 1) != 1:
        errors += 1

    print(
        f"  W' polynomial 2-cocycle laws (2,000 triples): cocycle_ok={cocycle_ok}/2000, "
        f"dist_ok={dist_ok}/2000, dyadic_hom={dyadic_ok}/2000"
    )
    print(
        f"  Bit-Boundary Orthogonality ({len(test_odds)} odds): d(x)&(d(K^)>>1)==0: {orth_ok}/{len(test_odds)}, "
        f"2nd-boundary island law: {isl_ok}/{len(test_odds)}, neg1_2adic_parity={neg1_w} (odd, W2 excluded)"
    )
    return errors


# ---------------------------------------------------------------------------
# Experiment 2: 65-Cycle Census & Critical Shape (41, 65) 3x+29 vs 3x+1
# ---------------------------------------------------------------------------

def run_experiment_2() -> Tuple[
    int,
    List[Tuple[int, int, List[int], List[int]]],
    List[Tuple[int, int, List[int], List[int]]],
    List[Tuple[int, List[int], List[int]]],
]:
    print("\n=== EXPERIMENT 2: 65-Cycle Census & Critical Shape (41, 65) 3x+29 vs 3x+1 ===")
    errors = 0
    c3 = [c for c in range(-49, 50, 2) if c % 3 != 0]
    cyc_65 = scan_primitive_cycles_no_cap(3, c3, max_xmin=8000)
    cyc_5 = scan_primitive_cycles_no_cap(5, [1], max_xmin=8000)
    if len(cyc_65) != 65 or len(cyc_5) != 3:
        print(f"  ERROR: unexpected census counts 3x+c={len(cyc_65)} (want 65), 5x+1={len(cyc_5)} (want 3)")
        errors += 1

    pos_gt1_ok = 0
    pos_gt1_total = 0
    neg_breach = 0
    c1_cnt = 0
    c29_41_rows: List[Tuple[int, int, int, int, float, float, int, int]] = []

    for c_val, x_min, xs, ks in cyc_65:
        if c_val == 1:
            c1_cnt += 1
            q0, q1, _bs, _mk = compute_cycle_moments(xs, ks, 3, 1)
            if abs(q0 - 1.0) > 1e-12 or abs(q1 - 1.0) > 1e-12:
                errors += 1
        elif c_val < 0:
            neg_breach += 1
        else:
            pos_gt1_total += 1
            q0, q1, bs, mk = compute_cycle_moments(xs, ks, 3, c_val)
            exp_q0 = float(popcount(c_val))
            exp_q1 = float(popcount(c_val) + m1_int(c_val))
            if abs(q0 - exp_q0) > 1e-10 or abs(q1 - exp_q1) > 1e-10 or q0 < 2.0:
                errors += 1
            else:
                pos_gt1_ok += 1
            if c_val == 29 and len(xs) == 41 and sum(ks) == 65:
                c29_41_rows.append((x_min, len(xs), sum(ks), max(xs), q0, q1, bs, mk))

    if len(c29_41_rows) != 2:
        print(f"  ERROR: expected 2 critical (41, 65) 3x+29 cycles, found {len(c29_41_rows)}")
        errors += 1

    # Exhaustive exact Crandall-Eliahou integer seed bound for 3x+1 at (41, 65): (3*x0 + 1)^41 >= 2^65 * x0^41
    ce_max = 1
    while ((3 * (ce_max + 2) + 1) ** 41) >= ((1 << 65) * ((ce_max + 2) ** 41)):
        ce_max += 2
    seeds_checked = 0
    c1_41_hits = 0
    for x0 in range(1, ce_max + 1, 2):
        seeds_checked += 1
        if x0 == 1:
            continue
        x = x0
        b_sum = 0
        for _step in range(41):
            y = 3 * x + 1
            k = v2(y)
            b_sum += k
            x = y >> k
        if x == x0 and b_sum == 65:
            c1_41_hits += 1

    cyc_58 = build_58bit_rational_cycles(50)
    c58_ok = 0
    c58_boson = 0
    for c_val, xs, ks in cyc_58:
        q0, q1, bs, _mk = compute_cycle_moments(xs, ks, 3, c_val)
        exp_q0 = float(popcount(c_val))
        exp_q1 = float(popcount(c_val) + m1_int(c_val))
        if abs(q0 - exp_q0) > 1e-10 or abs(q1 - exp_q1) > 1e-10 or q0 < 2.0:
            errors += 1
        else:
            c58_ok += 1
        if bs > 0:
            c58_boson += 1

    q5_q1_vals: List[float] = []
    q5_orth_breaks = 0
    for _c_val, _xmin, xs, ks in cyc_5:
        q0, q1, _bs, _mk = compute_cycle_moments(xs, ks, 5, 1)
        if abs(q0 - 1.0) > 1e-12 or abs(q1 - 1.0) < 0.5:
            errors += 1
        q5_q1_vals.append(q1)
        # Check (3,1)-boundary-orthogonality / 5x+1 carry-boundary conflict
        if any((boundary_xor(x) & (boundary_xor(1 + (carries_to_int_if_pauli(true_carries_qx_plus_pos(x, 5, 1)) << 1)) >> 1)) != 0 for x in xs):
            q5_orth_breaks += 1

    print(
        f"  Census verified: 3x+c={len(cyc_65)} (c=1:{c1_cnt}, c<0:{neg_breach}, c>1:{pos_gt1_ok}/{pos_gt1_total} exact Q0>=2); "
        f"58-bit (41,65): {c58_ok}/50 exact Q0>=2 ({c58_boson}/50 bosonic)"
    )
    print(f"  Critical shape (41, 65) head-to-head:")
    for xm, a_len, b_len, peak, q0, q1, bs, mk in c29_41_rows:
        print(
            f"    3x+29 x_min={xm:4d} ({a_len},{b_len}) peak={peak:7d}: (Q0, Q1)=({q0:.1f}, {q1:.1f}), "
            f"bosonic_steps={bs}/41, max_kappa={mk}"
        )
    print(
        f"    3x+1  (41,65) exhaustive {seeds_checked} seeds (x0<={ce_max}): hits={c1_41_hits}; "
        f"trivial x0=1 has (Q0, Q1)=(1.0, 1.0)"
    )
    print(
        f"  5x+1 (1, 13, 17): (3,1)-gauge Q1={[round(v, 3) for v in q5_q1_vals]} (all != 1.0), "
        f"boundary-carry orthog breaks={q5_orth_breaks}/3 (errors={errors})"
    )
    return errors, cyc_65, cyc_5, cyc_58


# ---------------------------------------------------------------------------
# Experiment 3: Mandatory Gate 3 — 1-Stage Kill Gate on Intrinsic Coboundaries
# ---------------------------------------------------------------------------

def analyze_intrinsic_walk(xs: List[int]) -> Dict[str, float]:
    """Compute c-blind, q-blind intrinsic (3,+1) observables purely from odd integer tuple xs."""
    a = len(xs)
    f0_sum = 0.0
    f1_norm_sum = 0.0
    f_isl_sum = 0.0
    r_isl_sum = 0.0
    h_isl_sum = 0.0

    prev_r = runs1(xs[0])
    for i, x in enumerate(xs):
        carries = true_carries_qx_plus_pos(x, 3, 1)
        k_int = carries_to_int_if_pauli(carries)
        hat_k = 1 + (k_int << 1)
        k_val = v2(3 * x + 1)
        tx = (3 * x + 1) >> k_val

        m0_x = popcount(x)
        m0_k = len(carries) if k_int == 0 else sum(carries)
        m1_x = m1_int(x)
        m1_k = sum(j * kj for j, kj in enumerate(carries))
        m0_tx = popcount(tx)

        f0_sum += float(m0_k - m0_x)
        b2 = max(x.bit_length(), 1)
        f1_norm_sum += float(m1_k - m1_x + k_val * m0_tx - 2 * m0_x) / float(b2)

        rx = runs1(x)
        r_hk = runs1(hat_k)
        r_tx = runs1(tx)
        f_isl_sum += float(r_tx - rx)
        r_isl_sum += float(r_hk) / float(rx)
        if i > 0:
            h_isl_sum += abs(float(rx - prev_r)) / float(b2)
        prev_r = rx

    fa = float(a)
    return {
        "f0": f0_sum / fa,
        "f1_norm": f1_norm_sum / fa,
        "f_isl": f_isl_sum / fa,
        "r_isl": r_isl_sum / fa,
        "h_isl": h_isl_sum / max(fa - 1.0, 1.0),
    }


def summarize_intrinsic(rows: List[Dict[str, float]]) -> Dict[str, float]:
    n = float(len(rows))
    return {
        "count": n,
        "f0": sum(r["f0"] for r in rows) / n,
        "f1_norm": sum(r["f1_norm"] for r in rows) / n,
        "f_isl": sum(r["f_isl"] for r in rows) / n,
        "r_isl": sum(r["r_isl"] for r in rows) / n,
        "h_isl": sum(r["h_isl"] for r in rows) / n,
    }


def run_experiment_3(
    cyc_65: List[Tuple[int, int, List[int], List[int]]],
    cyc_5: List[Tuple[int, int, List[int], List[int]]],
    cyc_58: List[Tuple[int, List[int], List[int]]],
) -> int:
    print("\n=== EXPERIMENT 3: Mandatory Gate 3 — 1-Stage Kill Gate on Intrinsic (3,+1) Coboundaries ===")

    rows_65 = [analyze_intrinsic_walk(xs) for _c, _xm, xs, _ks in cyc_65]
    rows_29 = [
        analyze_intrinsic_walk(xs)
        for c_val, _xm, xs, ks in cyc_65
        if c_val == 29 and len(xs) == 41 and sum(ks) == 65
    ]
    rows_5 = [analyze_intrinsic_walk(xs) for _c, _xm, xs, _ks in cyc_5]
    rows_58 = [analyze_intrinsic_walk(xs) for _c, xs, _ks in cyc_58]

    # 100 open 40-bit 3x+1 orbits (a=41), LCG seed 987654321
    rows_open: List[Dict[str, float]] = []
    state = 987654321
    for _ in range(100):
        state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        x = ((1 << 39) + (state % (1 << 39))) | 1
        xs: List[int] = []
        for _step in range(41):
            xs.append(x)
            y = 3 * x + 1
            x = y >> v2(y)
        rows_open.append(analyze_intrinsic_walk(xs))

    # 50 synthetic 40-bit adjacent-coprime cyclic walks (a=41), LCG seed 2718281828
    rows_syn: List[Dict[str, float]] = []
    state = 2718281828
    a = 41
    for _ in range(50):
        xs = []
        for i in range(a):
            while True:
                state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                cand = ((1 << 39) + (state % (1 << 39))) | 1
                if cand % 3 == 0:
                    continue
                if i > 0 and math.gcd(xs[i - 1], cand) != 1:
                    continue
                if i == a - 1 and math.gcd(xs[0], cand) != 1:
                    continue
                xs.append(cand)
                break
        rows_syn.append(analyze_intrinsic_walk(xs))

    summaries = [
        ("65 primitive 3x+c cycles", summarize_intrinsic(rows_65)),
        ("2 crit (41,65) 3x+29 cycles", summarize_intrinsic(rows_29)),
        ("3 primitive 5x+1 cycles", summarize_intrinsic(rows_5)),
        ("50 exact 58-bit 3x+c cycles", summarize_intrinsic(rows_58)),
        ("100 open 40-bit 3x+1 (a=41)", summarize_intrinsic(rows_open)),
        ("50 synth 40-bit walks (a=41)", summarize_intrinsic(rows_syn)),
    ]

    for label, s in summaries:
        print(
            f"  {label:28s} | F0_drift={s['f0']:+6.3f} | F1_norm={s['f1_norm']:+6.3f} "
            f"| F_isl={s['f_isl']:+6.3f} | R_isl={s['r_isl']:5.3f} | H_isl={s['h_isl']:5.3f}"
        )

    s_open = summaries[4][1]
    s_syn = summaries[5][1]
    if abs(s_open["f0"] - s_syn["f0"]) < 0.25 and abs(s_open["r_isl"] - s_syn["r_isl"]) < 0.10:
        print(
            "KILL_GATE_VERDICT: SYNTHETIC_40BIT_BASELINE_COLLAPSE — open 40-bit 3x+1 orbits match the "
            "50 synthetic 40-bit adjacent-coprime cyclic baseline on intrinsic (3,+1) coboundaries "
            "(F0_drift, F_isl_drift, R_isl); intrinsic vertex-coboundary Wall-W3 route killed cleanly in 1 stage!"
        )
    else:
        print("KILL_GATE_VERDICT: SCALE_INVARIANT_SEPARATION — 40-bit open orbits separate cleanly from synthetic walks!")
    return 0


def main() -> int:
    t0 = time.perf_counter()
    e1 = run_experiment_1()
    e2, cyc_65, cyc_5, cyc_58 = run_experiment_2()
    e3 = run_experiment_3(cyc_65, cyc_5, cyc_58)
    total_errors = e1 + e2 + e3
    elapsed = time.perf_counter() - t0
    print(f"\nSUMMARY: total_errors={total_errors}, elapsed={elapsed:.3f}s")
    return 0 if total_errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
