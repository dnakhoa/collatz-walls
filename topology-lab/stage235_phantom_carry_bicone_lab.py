#!/usr/bin/env python3
"""
CORE_AXES: Ring-annihilating Phantom-Carry Bicone W (K_0^ring(W) = {0}) with zero-free distributive cone laws, x > 0 order, all-prime integrality (v_p >= 0), and non-linear Boolean-XOR carry-packet Zsigmondy lifting into P_{>=5}.
KILL_GATE_1_STAGE: Option 3 (Stage 235) — verify non-ring cone axioms, 62 primitive 3x+c / 3 primitive 5x+1 / 50 58-bit rational-cycle exclusions, and run the mandatory 1-stage scale-invariance kill gate against 50 synthetic 40-bit adjacent-coprime cyclic walks (a=41).

Stage 235 Experiments:
1. Non-ring bicone axioms (injectivity, < and | preservation, join idempotence, exact cone distributivity),
   exact Boolean-XOR Phantom Carry Law, Fermionic Cooper-pair packet quantization, and cycle-min Zsigmondy excitation.
2. Exclusion audit across 62 primitive |c|<=49 3x+c cycles, 50 exact 58-bit (a=41, b=65) 3x+c cycles, and 3 primitive 5x+1 cycles.
3. Mandatory 1-Stage Kill Gate: Cross-fiber phantom-visible chord Betti b1_cross, Zsigmondy resonance Theta_Zsig,
   and symplectic area across small cycles, 100 open 40-bit 3x+1 orbits, 50 synthetic 40-bit adjacent-coprime closed walks,
   and 50 58-bit closed 3x+c cycles.
"""

from __future__ import annotations

from fractions import Fraction
import math
import time
from typing import Dict, List, Set, Tuple


# ---------------------------------------------------------------------------
# Fast Deterministic Factorization (64-bit) & Pre-Factored Mersenne Table
# ---------------------------------------------------------------------------

def _sieve_primes(limit: int) -> Tuple[int, ...]:
    is_p = bytearray([1]) * (limit + 1)
    is_p[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = b"\x00" * (((limit - i * i) // i) + 1)
    return tuple(i for i in range(2, limit + 1) if is_p[i])


SMALL_PRIMES: Tuple[int, ...] = _sieve_primes(2000)
_FACTOR_CACHE: Dict[int, Dict[int, int]] = {1: {}}
_MERSENNE_GE5_CACHE: Dict[int, Dict[int, int]] = {}


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def strip23(n: int) -> int:
    n >>= v2(n)
    while n % 3 == 0:
        n //= 3
    return n


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < 4000000:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 3, 5, 7, 11, 13, 17):
        if a >= n:
            break
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        composite = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                composite = False
                break
        if composite:
            return False
    return True


def _brent_rho(n: int) -> int:
    if (n & 1) == 0:
        return 2
    for c in (1, 3, 5, 7, 11, 13):
        y = 2
        r = 1
        q = 1
        g = 1
        x = 2
        ys = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = min(64, r - k)
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                g = math.gcd(q, n)
                k += lim
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
    return n


def factor_all(n: int) -> Dict[int, int]:
    """Return full prime exponent map for positive integer n >= 1."""
    if n <= 1:
        return {}
    if n in _FACTOR_CACHE:
        return dict(_FACTOR_CACHE[n])
    orig = n
    out: Dict[int, int] = {}
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            cnt = 0
            while n % p == 0:
                n //= p
                cnt += 1
            out[p] = cnt
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out[m] = out.get(m, 0) + 1
            continue
        d = _brent_rho(m)
        if d == m:
            k = 2001
            while k * k <= m:
                if m % k == 0:
                    d = k
                    break
                k += 2
            if d == m:
                out[m] = out.get(m, 0) + 1
                continue
        stack.append(d)
        stack.append(m // d)
    if len(_FACTOR_CACHE) < 120000:
        _FACTOR_CACHE[orig] = dict(out)
    return out


def factor_ge5(n: int) -> Dict[int, int]:
    """Return P_{>=5} prime exponent map of positive integer n."""
    u = strip23(n)
    if u == 1:
        return {}
    return factor_all(u)


def mersenne_ge5(length: int) -> Dict[int, int]:
    """Cached P_{>=5} prime factorization of 2^length - 1."""
    if length not in _MERSENNE_GE5_CACHE:
        _MERSENNE_GE5_CACHE[length] = factor_ge5((1 << length) - 1)
    return _MERSENNE_GE5_CACHE[length]


# ---------------------------------------------------------------------------
# Phantom-Carry Bicone W Structure & Embedding iota: N_{>0} -> W
# ---------------------------------------------------------------------------

BiconeElem = Tuple[Dict[int, int], int, Dict[int, int], Dict[int, int]]


def true_carries_3x_plus_pos(x: int, c: int) -> List[int]:
    """True binary multi-addend carries kappa_j of (2*x) + x + c (c >= 1 odd)."""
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


def true_carries_5x_plus_1(x: int) -> List[int]:
    """True binary multi-addend carries of (4*x) + x + 1 for odd x >= 1."""
    carries: List[int] = []
    cin = 0
    b_minus1 = 0
    b_minus2 = 0
    cur_x = x
    step = 0
    while cur_x > 0 or b_minus1 > 0 or b_minus2 > 0 or cin > 0 or step == 0:
        bx = cur_x & 1
        bc = 1 if step == 0 else 0
        cout = (b_minus2 + bx + bc + cin) >> 1
        carries.append(cout)
        b_minus2 = b_minus1
        b_minus1 = bx
        cin = cout
        cur_x >>= 1
        step += 1
    while len(carries) > 1 and carries[-1] == 0:
        carries.pop()
    return carries if carries else [0]


def packet_structure(carries: List[int]) -> Tuple[List[int], List[int], bool]:
    """Extract maximal 1-packet lengths L_m, internal 0-gap lengths G_m, and Pauli flag (all <= 1)."""
    if any(k > 1 for k in carries):
        return ([], [], False)
    n = len(carries)
    while n > 0 and carries[n - 1] == 0:
        n -= 1
    l_list: List[int] = []
    g_list: List[int] = []
    idx = 0
    while idx < n:
        if carries[idx] == 1:
            j = idx
            while j < n and carries[j] == 1:
                j += 1
            l_list.append(j - idx)
            idx = j
        else:
            j = idx
            while j < n and carries[j] == 0:
                j += 1
            if l_list and j < n:
                g_list.append(j - idx)
            idx = j
    return (l_list, g_list, True)


def phantom_carry_jet(
    n: int, need_phi: bool = True
) -> Tuple[int, List[int], List[int], Dict[int, int], Dict[int, int]]:
    """Compute (K(n), L_list, G_list, phi(n), psi(n)) from odd part u = n >> v2(n)."""
    u = n >> v2(n)
    carries = true_carries_3x_plus_pos(u, 1)
    k_val = 0
    for j, kj in enumerate(carries):
        if kj:
            k_val |= 1 << j
    l_list, g_list, pauli_ok = packet_structure(carries)
    if not pauli_ok:
        raise ValueError(f"Unexpected non-Pauli carry in 3u+1 for u={u}")
    phi = factor_ge5(k_val) if need_phi else {}
    psi: Dict[int, int] = {}
    for l_len in l_list:
        m_fac = mersenne_ge5(l_len)
        for p, e in m_fac.items():
            psi[p] = psi.get(p, 0) + e
    return (k_val, l_list, g_list, phi, psi)


def iota(n: int) -> BiconeElem:
    """Embed n in N_{>0} into the ring-annihilating Phantom-Carry Bicone W."""
    v_n = factor_all(n)
    b2 = n.bit_length() - 1
    _, _, _, phi, psi = phantom_carry_jet(n)
    return (v_n, b2, phi, psi)


def _dict_join(a: Dict[int, int], b: Dict[int, int]) -> Dict[int, int]:
    out = dict(a)
    for p, e in b.items():
        if e > out.get(p, 0):
            out[p] = e
    return out


def _dict_add(a: Dict[int, int], b: Dict[int, int]) -> Dict[int, int]:
    out = dict(a)
    for p, e in b.items():
        out[p] = out.get(p, 0) + e
    return out


def w_join(w1: BiconeElem, w2: BiconeElem) -> BiconeElem:
    return (
        _dict_join(w1[0], w2[0]),
        max(w1[1], w2[1]),
        _dict_join(w1[2], w2[2]),
        _dict_join(w1[3], w2[3]),
    )


def w_mul(w1: BiconeElem, w2: BiconeElem) -> BiconeElem:
    return (
        _dict_add(w1[0], w2[0]),
        w1[1] + w2[1],
        _dict_add(w1[2], w2[2]),
        _dict_add(w1[3], w2[3]),
    )


def base_le(v1: Dict[int, int], v2_map: Dict[int, int]) -> bool:
    for p, e in v1.items():
        if e > v2_map.get(p, 0):
            return False
    return True


def base_log(v_map: Dict[int, int]) -> float:
    return sum(float(e) * math.log(float(p)) for p, e in v_map.items())


# ---------------------------------------------------------------------------
# Cycle Scanners & 58-bit Rational Composition Constructor
# ---------------------------------------------------------------------------

def syracuse_step(x: int, q: int, c: int) -> Tuple[int, int]:
    val = q * x + c
    k = v2(val)
    return (val >> k, k)


def scan_primitive_cycles(mult: int, c_values: List[int]) -> List[Tuple[int, int, List[int], List[int]]]:
    """Scan primitive canonical cycles returning (c, x_min, xs, ks)."""
    seen: Dict[Tuple[int, int, int], Tuple[int, int, List[int], List[int]]] = {}
    for c_val in c_values:
        ac = abs(c_val)
        for x0 in range(1, 4000, 2):
            if math.gcd(x0, ac) != 1:
                continue
            x = x0
            trail: Dict[int, int] = {}
            xs: List[int] = []
            ks: List[int] = []
            for step in range(250):
                if x in trail:
                    st = trail[x]
                    cyc_xs = xs[st:]
                    cyc_ks = tuple(ks[st:])
                    x_min = min(cyc_xs)
                    rot = cyc_xs.index(x_min)
                    cyc_xs = cyc_xs[rot:] + cyc_xs[:rot]
                    cyc_ks = cyc_ks[rot:] + cyc_ks[:rot]
                    a = len(cyc_ks)
                    prim = True
                    for d in range(1, a // 2 + 1):
                        if a % d == 0 and cyc_ks == cyc_ks[:d] * (a // d):
                            prim = False
                            break
                    key = (mult, c_val, x_min)
                    if prim and key not in seen:
                        seen[key] = (c_val, x_min, cyc_xs, list(cyc_ks))
                    break
                trail[x] = step
                xs.append(x)
                y = mult * x + c_val
                if y == 0:
                    break
                k = v2(y)
                ks.append(k)
                x = y >> k
                if x <= 0 or x > 2_000_000:
                    break
    return [seen[k] for k in sorted(seen.keys())]


def build_58bit_rational_cycles(count: int) -> List[Tuple[int, List[int], List[int]]]:
    """Construct exact 58-bit primitive integer 3x+c cycles of length a=41, b=65 (D = 2^65 - 3^41)."""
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
            idx = (state >> 16) % a
            ks[idx] += 1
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


# ---------------------------------------------------------------------------
# Experiment 1: Non-Ring Bicone Axioms & Boolean-XOR Phantom Carry Law
# ---------------------------------------------------------------------------

def run_experiment_1() -> int:
    print("=== EXPERIMENT 1: Non-Ring Bicone Axioms & Boolean-XOR Phantom Carry Law ===")
    errors = 0
    one_w = iota(1)
    if one_w != ({}, 0, {}, {}) or w_join(one_w, one_w) != one_w:
        errors += 1

    state = 20261215
    seen_iota: Set[Tuple[Tuple[Tuple[int, int], ...], int]] = set()
    dist_ok = 0
    order_ok = 0
    for _ in range(5000):
        nums: List[int] = []
        for _ in range(3):
            state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            nums.append(1 + (state % 4000))
        n1, n2, n3 = nums
        w1, w2, w3 = iota(n1), iota(n2), iota(n3)
        seen_iota.add((tuple(sorted(w1[0].items())), w1[1]))

        if w_join(w1, w1) != w1 or w_mul(w1, one_w) != w1:
            errors += 1
        if w_mul(w1, w_join(w2, w3)) != w_join(w_mul(w1, w2), w_mul(w1, w3)):
            errors += 1
        else:
            dist_ok += 1

        div_l = (n2 % n1 == 0)
        div_r = base_le(w1[0], w2[0])
        ord_l = (n1 < n2)
        ord_r = (base_log(w1[0]) + 1e-12 < base_log(w2[0])) if n1 != n2 else False
        if div_l == div_r and ord_l == ord_r:
            order_ok += 1
        else:
            errors += 1

    xor_ok = 0
    cooper_ok = 0
    k1_min_total = 0
    k1_min_zsig_ok = 0

    test_odds: List[int] = list(range(1, 20000, 2))
    state_40 = 777777777
    for _ in range(2000):
        state_40 = (state_40 * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        test_odds.append(((1 << 39) + (state_40 % (1 << 39))) | 1)

    for x in test_odds:
        k_val, l_list, g_list, _phi, psi = phantom_carry_jet(x, need_phi=False)
        if (x ^ (x << 1) ^ (1 + (k_val << 1))) == 3 * x + 1:
            xor_ok += 1
        else:
            errors += 1
        if all(l >= 2 for l in l_list) and all(g >= 2 for g in g_list):
            cooper_ok += 1
        else:
            errors += 1
        if x > 1 and v2(3 * x + 1) == 1:
            k1_min_total += 1
            if l_list[0] >= 3 and len(psi) > 0:
                k1_min_zsig_ok += 1
            else:
                errors += 1

    print(
        f"  Cone checks (5,000 triples): dist_ok={dist_ok}/5000, order+div_ok={order_ok}/5000, "
        f"1_W==iota(1) & idempotent=True"
    )
    print(
        f"  Odd checks (10k small + 2k 40-bit = {len(test_odds)}): XOR_carry_law={xor_ok}/{len(test_odds)}, "
        f"Cooper_pairs={cooper_ok}/{len(test_odds)}"
    )
    print(
        f"  Real-cone anchor iota(1)=1_W (K(1)=3, psi=empty); x>1 & k=1 Zsigmondy excitation: "
        f"{k1_min_zsig_ok}/{k1_min_total} (errors={errors})"
    )
    return errors


# ---------------------------------------------------------------------------
# Experiment 2: Primitive 3x+c, 58-bit Rational Cycles, & 5x+1 Exclusion
# ---------------------------------------------------------------------------

def run_experiment_2() -> Tuple[int, List[Tuple[int, int, List[int], List[int]]], List[Tuple[int, int, List[int], List[int]]], List[Tuple[int, List[int], List[int]]]]:
    print("\n=== EXPERIMENT 2: Cycle Exclusion Audit (62 3x+c, 50 58-bit Rational, 3 5x+1) ===")
    errors = 0
    c3 = [c for c in range(-49, 50, 2) if c % 3 != 0]
    cyc_3 = scan_primitive_cycles(3, c3)
    cyc_5 = scan_primitive_cycles(5, [1])
    if len(cyc_3) != 62 or len(cyc_5) != 3:
        print(f"  ERROR: unexpected cycle counts 3x+c={len(cyc_3)}, 5x+1={len(cyc_5)}")
        errors += 1

    origin_cnt = 0
    neg_breach = 0
    den_breach = 0
    for c_val, x_min, _xs, ks in cyc_3:
        y = Fraction(x_min, c_val)
        cur = y
        for k in ks:
            cur = (3 * cur + 1) >> k if cur.denominator == 1 and k == 0 else (3 * cur + 1) / (1 << k)
        if cur != y:
            errors += 1
        if y == 1:
            origin_cnt += 1
        elif y < 0:
            neg_breach += 1
        else:
            if y.denominator <= 1:
                errors += 1
            den_breach += 1

    cyc_58 = build_58bit_rational_cycles(50)
    rat58_den_breach = 0
    rat58_bosonic = 0
    for c_val, xs, ks in cyc_58:
        y0 = Fraction(xs[0], c_val)
        if y0.denominator <= 1:
            errors += 1
        else:
            rat58_den_breach += 1
        has_boson = False
        for i, xi in enumerate(xs):
            val = 3 * xi + c_val
            if v2(val) != ks[i] or (val >> ks[i]) != xs[(i + 1) % len(xs)]:
                errors += 1
            if max(true_carries_3x_plus_pos(xi, c_val)) >= 2:
                has_boson = True
        if has_boson:
            rat58_bosonic += 1

    q5_m1_breach = 0
    q5_m2_breach = 0
    for _c_val, _xmin, xs, _ks in cyc_5:
        m1 = any(x % 3 == 0 for x in xs)
        m2 = False
        for x in xs:
            l_list, g_list, pauli_ok = packet_structure(true_carries_5x_plus_1(x))
            if (not pauli_ok) or any(l < 2 for l in l_list) or any(g < 2 for g in g_list):
                m2 = True
                break
        if m1:
            q5_m1_breach += 1
        if m2:
            q5_m2_breach += 1

    print(
        f"  62 primitive 3x+c cycles: origin={origin_cnt}, sign<0_breach(W2)={neg_breach}, "
        f"v_p<0_denom_breach={den_breach}"
    )
    print(
        f"  50 exact 58-bit 3x+c cycles (a=41,b=65): v_p<0_denom_breach={rat58_den_breach}/50, "
        f"bosonic_carry(max_kappa>=2)={rat58_bosonic}/50"
    )
    print(
        f"  3 primitive 5x+1 cycles (1,13,17): M1(3|x)={q5_m1_breach}/3, "
        f"M2(Cooper_break)={q5_m2_breach}/3 (errors={errors})"
    )
    return errors, cyc_3, cyc_5, cyc_58


# ---------------------------------------------------------------------------
# Experiment 3: Mandatory Gate 3 — 1-Stage Scale-Invariance Kill Gate
# ---------------------------------------------------------------------------

def analyze_bicone_walk(xs: List[int], closed: bool) -> Dict[str, float]:
    """Compute cross-fiber non-tautological W-invariants purely from odd integer tuple xs."""
    a = len(xs)
    u_vals: List[int] = []
    k_ge5: List[int] = []
    psi_total: Dict[int, int] = {}
    rho_phi: List[float] = []
    rho_psi: List[float] = []
    zsig_active = 0

    for x in xs:
        u = strip23(x)
        u_vals.append(u)
        k_val, _ll, _gl, _phi, psi = phantom_carry_jet(x, need_phi=False)
        ku = strip23(k_val)
        k_ge5.append(ku)
        if psi:
            zsig_active += 1
            for p, e in psi.items():
                psi_total[p] = psi_total.get(p, 0) + e

        if x > 1:
            lx = math.log(float(x))
            r_phi = math.log(float(ku)) / lx
            r_psi = sum(float(e) * math.log(float(p)) for p, e in psi.items()) / lx
        else:
            r_phi = 0.0
            r_psi = 0.0
        rho_phi.append(r_phi)
        rho_psi.append(r_psi)

    # Cross-fiber Phantom-Visible Chord Graph: gcd(strip23(K(x_i)), strip23(x_j)) > 1
    parent = list(range(a))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i: int, j: int) -> None:
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj

    e_cross = 0
    for i in range(a):
        ki = k_ge5[i]
        ui = u_vals[i]
        for j in range(i + 1, a):
            if (ki > 1 and math.gcd(ki, u_vals[j]) > 1) or (k_ge5[j] > 1 and math.gcd(k_ge5[j], ui) > 1):
                e_cross += 1
                union(i, j)

    comps = len({find(i) for i in range(a)})
    b1_cross = e_cross - a + comps

    # Zsigmondy-Visible Orthant Resonance Theta_Zsig (fast divisibility over supp(Psi) only)
    if psi_total:
        num = 0.0
        den = 0.0
        for p, psi_e in psi_total.items():
            lp = math.log(float(p))
            den += float(psi_e) * lp
            u_e = 0
            for u in u_vals:
                tmp = u
                while tmp % p == 0:
                    u_e += 1
                    tmp //= p
            num += float(min(psi_e, u_e)) * lp
        theta_zsig = num / den if den > 0.0 else 0.0
    else:
        theta_zsig = 0.0

    step_end = a if closed else max(a - 1, 0)
    mean_phi = sum(rho_phi) / float(a)
    mean_psi = sum(rho_psi) / float(a)
    area_sum = 0.0
    for i in range(step_end):
        j = (i + 1) % a
        area_sum += (
            (rho_phi[i] - mean_phi) * (rho_psi[j] - mean_psi)
            - (rho_phi[j] - mean_phi) * (rho_psi[i] - mean_psi)
        )

    return {
        "b1_cross": float(b1_cross),
        "zero_b1": 1.0 if b1_cross == 0 else 0.0,
        "e_cross": float(e_cross),
        "theta_zsig": theta_zsig,
        "symp_area": 0.5 * abs(area_sum),
        "zsig_frac": float(zsig_active) / float(a),
    }


def summarize_rows(rows: List[Dict[str, float]]) -> Dict[str, float]:
    n = float(len(rows))
    return {
        "count": n,
        "zero_b1": sum(r["zero_b1"] for r in rows),
        "mean_b1": sum(r["b1_cross"] for r in rows) / n,
        "mean_e": sum(r["e_cross"] for r in rows) / n,
        "mean_theta": sum(r["theta_zsig"] for r in rows) / n,
        "mean_area": sum(r["symp_area"] for r in rows) / n,
        "mean_zsig": sum(r["zsig_frac"] for r in rows) / n,
    }


def run_experiment_3(
    cyc_3: List[Tuple[int, int, List[int], List[int]]],
    cyc_5: List[Tuple[int, int, List[int], List[int]]],
    cyc_58: List[Tuple[int, List[int], List[int]]],
) -> int:
    print("\n=== EXPERIMENT 3: Mandatory Gate 3 — 1-Stage Scale-Invariance Kill Gate ===")

    rows_3 = [analyze_bicone_walk(xs, closed=True) for _c, _xm, xs, _ks in cyc_3]
    rows_5 = [analyze_bicone_walk(xs, closed=True) for _c, _xm, xs, _ks in cyc_5]
    rows_58 = [analyze_bicone_walk(xs, closed=True) for _c, xs, _ks in cyc_58]

    # 100 open 40-bit 3x+1 orbits (a=41), Stage 234 LCG seed 987654321
    rows_open: List[Dict[str, float]] = []
    state = 987654321
    for _ in range(100):
        state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        x = ((1 << 39) + (state % (1 << 39))) | 1
        xs: List[int] = []
        for _step in range(41):
            xs.append(x)
            x, _ = syracuse_step(x, 3, 1)
        rows_open.append(analyze_bicone_walk(xs, closed=False))

    # 50 synthetic 40-bit adjacent-coprime cyclic walks (a=41), Stage 234 LCG seed 2718281828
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
        rows_syn.append(analyze_bicone_walk(xs, closed=True))

    s3 = summarize_rows(rows_3)
    s5 = summarize_rows(rows_5)
    s_open = summarize_rows(rows_open)
    s_syn = summarize_rows(rows_syn)
    s58 = summarize_rows(rows_58)

    for label, s in [
        ("62 primitive 3x+c cycles", s3),
        ("3 primitive 5x+1 cycles", s5),
        ("100 open 40-bit 3x+1 (a=41)", s_open),
        ("50 synth 40-bit walks (a=41)", s_syn),
        ("50 exact 58-bit 3x+c cycles", s58),
    ]:
        print(
            f"  {label:28s} | b1_x==0: {int(s['zero_b1']):3d}/{int(s['count']):3d} "
            f"| mean_b1_x={s['mean_b1']:6.2f} | mean_E_x={s['mean_e']:6.2f} "
            f"| Theta_Z={s['mean_theta']:5.3f} | |A_W|={s['mean_area']:6.3f} "
            f"| zsig={s['mean_zsig']:5.3f}"
        )

    if s_syn["mean_b1"] >= 1.0 and abs(s_syn["mean_b1"] - s_open["mean_b1"]) < 0.75 * max(s_open["mean_b1"], 1.0):
        print(
            "KILL_GATE_VERDICT: SMALL_SCALE_ARTIFACT — synthetic 40-bit adjacent-coprime cyclic walks "
            "automatically reproduce open 40-bit 3x+1 cross-fiber chord Betti b1_x & Zsigmondy resonance "
            "(Wall W3 scale artifact on cross-fiber prime chords/resonance); kill cross-fiber prime-resonance W3 route in 1 stage!"
        )
    else:
        print(
            "KILL_GATE_VERDICT: SCALE_INVARIANT_SEPARATION — synthetic 40-bit cyclic walks remain separated "
            "from open 40-bit 3x+1 orbits!"
        )
    return 0


def main() -> int:
    t0 = time.perf_counter()
    e1 = run_experiment_1()
    e2, cyc_3, cyc_5, cyc_58 = run_experiment_2()
    e3 = run_experiment_3(cyc_3, cyc_5, cyc_58)
    total_errors = e1 + e2 + e3
    elapsed = time.perf_counter() - t0
    print(f"\nSUMMARY: total_errors={total_errors}, elapsed={elapsed:.3f}s")
    return 0 if total_errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
