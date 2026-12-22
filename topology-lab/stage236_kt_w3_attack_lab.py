#!/usr/bin/env python3
"""Stage 236 lab: adversarial attack on Axiom Kt-W3 (zero-finding for W(v) = 0 mod 2^b - 3^a).

CORE_AXES: x > 0 and c = 1 enter through the zero-set identity (D | W(v) iff W(v)/D is a positive integer cycle point) and the cycle product bound x_min <= c / (q (rho^{1/a} - 1)), rho = 2^b / q^a.
KILL_GATE_1_STAGE: Stage 236 - Axiom Kt-W3 is dead as an axiom with content if (i) a complete zero-finder runs in poly(a) seeds at every critical shape and (ii) the same axiom form holds on 3x-1, 3x+5 and 5x+1 with only the threshold a_0 changing.

Prior art, not claimed here: rational cycles x(v) = W(v)/D and the integrality criterion
(Boehm and Sontacchi 1978; Lagarias 1990), the inverse parity-vector conjugacy
(Bernstein and Lagarias 1996), the large-deviation rate 0.079319 (Lagarias and Weiss 1992),
the product bound on the least cycle element (Crandall 1978; Eliahou 1993).

Python 3.9 standard library only. Run: python3 topology-lab/stage236_kt_w3_attack_lab.py
"""

import itertools
import math
import sys
import time
from math import comb, gcd
from typing import Dict, List, Tuple

errors = 0


def check(cond: bool, label: str) -> None:
    global errors
    if not cond:
        errors += 1
        print(f"ERROR: {label}")


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def crit_b(a: int, q: int = 3) -> int:
    """Least b with 2^b > q^a."""
    return (q ** a).bit_length()


def w_eval(v: Tuple[int, ...], q: int = 3) -> int:
    w = 0
    s = 0
    for k in v:
        w = w * q + (1 << s)
        s += k
    return w


# ------------------------------------------------------------ enumeration engines
def prefix_layers(parts: int, smax: int, q: int, mod: int = 0) -> List[Dict[int, List[int]]]:
    """P[i][s] = all W_i over (k_0..k_{i-1}) with sum s, leaving room for the remaining parts."""
    layers: List[Dict[int, List[int]]] = [{0: [0]}]
    for i in range(parts):
        nxt: Dict[int, List[int]] = {}
        for s, lst in layers[-1].items():
            add = 1 << s
            vals = [(q * w + add) % mod for w in lst] if mod else [q * w + add for w in lst]
            for k in range(1, smax - s - (parts - 1 - i) + 1):
                d = nxt.get(s + k)
                if d is None:
                    nxt[s + k] = list(vals)
                else:
                    d.extend(vals)
        layers.append(nxt)
    return layers


def brute_w(a: int, b: int, q: int = 3) -> List[int]:
    """M0: W(v) for every composition of b into a parts."""
    out: List[int] = []
    for s, lst in prefix_layers(a - 1, b - 1, q)[a - 1].items():
        add = 1 << s
        out.extend([q * w + add for w in lst])
    return out


def mitm_count(a: int, b: int, q: int, m: int) -> Tuple[int, int]:
    """Number of compositions v of b into a parts with W(v) = 0 mod m, by split halves:
    W = q^{a-h} W_left + 2^t W_right with t = s_h. Returns (count, table entries built)."""
    if m == 1:
        return comb(b - 1, a - 1), 0
    h = a // 2
    r = a - h
    left = prefix_layers(h, b - r, q, m)[h]
    right = prefix_layers(r - 1, b - h - 1, q, m)[r - 1]
    qr = pow(q, r, m)
    zeros = 0
    built = 0
    for t, lst in left.items():
        room = b - t
        mult = (-qr * pow(pow(2, t, m), -1, m)) % m
        tab: Dict[int, int] = {}
        for w in lst:
            key = (w * mult) % m
            tab[key] = tab.get(key, 0) + 1
        built += len(lst)
        for s2, rl in right.items():
            if s2 > room - 1:
                continue
            add = (1 << s2) % m
            for w in rl:
                zeros += tab.get((q * w + add) % m, 0)
    return zeros, built


def mitm_zero_count(a: int, b: int, q: int = 3, c: int = 1) -> Tuple[int, int]:
    """M1: number of compositions v with D | c W(v)."""
    big_d = abs((1 << b) - q ** a)
    return mitm_count(a, b, q, big_d // gcd(big_d, abs(c)))


def w_max(a: int, b: int, q: int = 3) -> int:
    return q ** (a - 1) + sum(q ** (a - 1 - i) << (b - a + i) for i in range(1, a))


def lift_zero_count(a: int, b: int, q: int = 3, c: int = 1) -> Tuple[int, int]:
    """M2: zeros counted from the seed side. Every zero v has x(v) = c W(v)/D <= c W_max/D,
    and v is read off the orbit of x(v), so count odd x up to that bound whose orbit closes
    after exactly a steps with shift sum b. Returns (zeros, seeds tried)."""
    big_d = (1 << b) - q ** a
    bound = abs(c) * w_max(a, b, q) // abs(big_d)
    zeros = 0
    for x0 in range(1, bound + 1, 2):
        x = x0
        s = 0
        for _ in range(a):
            y = q * x + c
            if y <= 0:
                s = -1
                break
            k = (y & -y).bit_length() - 1
            x = y >> k
            s += k
            if s > b:
                break
        if x == x0 and s == b:
            zeros += 1
    return zeros, (bound + 1) // 2


def xmin_bound(a: int, b: int, q: int = 3, c: int = 1) -> int:
    """Product bound: prod(q + c/x_i) = 2^b gives x_min <= |c| / (q |rho^{1/a} - 1|)."""
    big_d = (1 << b) - q ** a
    e = math.expm1(math.log1p(big_d / q ** a) / a)
    return int(abs(c) / (q * abs(e)) * (1 + 1e-9)) + 1


def seed_cycles(a: int, b: int, q: int = 3, c: int = 1) -> Tuple[int, List[Tuple[int, int]]]:
    """M3: complete list of cycles of shape (a, b): odd seeds up to the product bound,
    abandoned as soon as the orbit dips below the seed. Returns (bound, [(x_min, period)])."""
    bound = xmin_bound(a, b, q, c)
    found: List[Tuple[int, int]] = []
    for x0 in range(1, bound + 1, 2):
        x = x0
        s = 0
        period = 0
        ok = True
        for i in range(a):
            y = q * x + c
            if y <= 0:
                ok = False
                break
            k = (y & -y).bit_length() - 1
            x = y >> k
            s += k
            if x < x0 or s > b:
                ok = False
                break
            if x == x0 and period == 0:
                period = i + 1
        if ok and x == x0 and s == b:
            found.append((x0, period))
    return bound, found


def census(q: int, c_values: List[int], x_limit: int = 8000, max_steps: int = 250):
    """Primitive cycles of qx+c with least element below x_limit, length <= max_steps and
    gcd(x, c) = 1. 'top' is the largest element, kept to reproduce the Stage 230 window
    (least element below 4000 and no element above 2,000,000)."""
    out = []
    for c in c_values:
        for x0 in range(1, x_limit, 2):
            if gcd(x0, abs(c)) != 1:
                continue
            x = x0
            top = x0
            ks: List[int] = []
            for _ in range(max_steps):
                y = q * x + c
                if y <= 0:
                    break
                k = (y & -y).bit_length() - 1
                x = y >> k
                ks.append(k)
                if x < x0:
                    break
                if x > top:
                    top = x
                if x == x0:
                    out.append({"q": q, "c": c, "x": x0, "a": len(ks), "b": sum(ks), "v": tuple(ks),
                                "top": top})
                    break
    return out


def divisors(n: int) -> List[int]:
    fac = []
    m = n
    p = 3
    while p * p <= m:
        while m % p == 0:
            fac.append(p)
            m //= p
        p += 2
    if m > 1:
        fac.append(m)
    ds = {1}
    for p in fac:
        ds |= {d * p for d in ds}
    return sorted(ds)


def log2_comb(n: int, k: int) -> float:
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)) / math.log(2)


def main() -> int:
    t0 = time.time()
    print("=== EXPERIMENT 1: the zero set is the set of integer cycle points (exhaustive, small shapes) ===")
    tested = zeros = bad = 0
    for q, c in ((3, 1), (3, -1), (3, 5), (3, 7), (3, -7), (5, 1)):
        for a in range(1, 8):
            for b in range(a, min(2 * a + 4, 15)):
                big_d = (1 << b) - q ** a
                for cuts in itertools.combinations(range(1, b), a - 1):
                    v = tuple(j - i for i, j in zip((0,) + cuts, cuts + (b,)))
                    tested += 1
                    w = w_eval(v, q)
                    if (c * w) % big_d:
                        continue
                    zeros += 1
                    x = x0 = c * w // big_d
                    good = True
                    for k in v:
                        y = q * x + c
                        if y == 0 or v2(y) != k:
                            good = False
                            break
                        x = y >> k
                    if not (good and x == x0):
                        bad += 1
    check(bad == 0 and zeros > 0, "zero set = integer cycle points")
    print(f"compositions tested: {tested} | zeros of c W(v) = 0 mod D: {zeros} | zeros whose orbit does "
          f"not realise v: {bad}")
    rot_bad = 0
    seed = 12345
    for _ in range(300):
        seed = (seed * 1103515245 + 12345) % (1 << 31)
        a = 2 + seed % 30
        v = []
        for _ in range(a):
            seed = (seed * 1103515245 + 12345) % (1 << 31)
            v.append(1 + (seed >> 8) % 4)
        v = tuple(v)
        big_d = (1 << sum(v)) - 3 ** a
        if (w_eval(v[1:] + v[:1]) << v[0]) != 3 * w_eval(v) + big_d:
            rot_bad += 1
    check(rot_bad == 0, "rotation identity")
    print(f"rotation identity 2^(k_0) W(sigma v) = 3 W(v) + D: 300 random words, mismatches = {rot_bad}")

    print()
    print("=== EXPERIMENT 2: four complete zero-finders on critical 3x+1 shapes, b = ceil(a log2 3) ===")
    print("  a |  b | log2 #comps | M1 table (log2) | M2 seeds | M3 seeds | zeros M0/M1/M2/M3")
    t_m = {"M0": 0.0, "M1": 0.0, "M2": 0.0, "M3": 0.0}
    brute_cache: Dict[int, List[int]] = {}
    max_m3 = 0
    for a in range(12, 33):
        b = crit_b(a)
        big_d = (1 << b) - 3 ** a
        z0 = z1 = z2 = "-"
        tab = "-"
        seeds2 = "-"
        if a in (12, 14):
            t = time.time()
            ws = brute_w(a, b)
            check(len(ws) == comb(b - 1, a - 1), f"brute count a={a}")
            z0 = sum(1 for w in ws if w % big_d == 0)
            brute_cache[a] = ws
            t_m["M0"] += time.time() - t
        if a in (12, 14, 16, 18, 20):
            t = time.time()
            z1, built = mitm_zero_count(a, b)
            tab = f"{math.log2(built):.1f}"
            t_m["M1"] += time.time() - t
        if a <= 24:
            t = time.time()
            z2, seeds2 = lift_zero_count(a, b)
            t_m["M2"] += time.time() - t
        t = time.time()
        bound, found = seed_cycles(a, b)
        t_m["M3"] += time.time() - t
        z3 = sum(p for _, p in found)
        max_m3 = max(max_m3, (bound + 1) // 2)
        for z in (z0, z1, z2):
            check(z == "-" or z == z3, f"zero counts agree at a={a}")
        check(z3 == 0, f"no zero at critical 3x+1 shape a={a}")
        print(f" {a:2d} | {b:2d} | {log2_comb(b - 1, a - 1):11.1f} | {tab:>15} | {seeds2!s:>8} | "
              f"{(bound + 1) // 2:8d} | {z0}/{z1}/{z2}/{z3}")
    print("time: " + ", ".join(f"{k} {v:.3f}s" for k, v in t_m.items()) +
          f" | largest M3 seed count over a = 12..32: {max_m3}")

    print("non-vacuous agreement on shapes that do carry zeros (zeros = sum of cycle periods):")
    for q, c, a, b in ((3, 1, 12, 24), (3, -1, 2, 3), (3, -1, 7, 11), (3, -1, 14, 22), (3, 5, 12, 20),
                       (3, 5, 17, 27), (5, 1, 2, 5), (5, 1, 3, 7), (5, 1, 6, 14)):
        z1, _ = mitm_zero_count(a, b, q, c)
        z2, _ = lift_zero_count(a, b, q, c)
        bound, found = seed_cycles(a, b, q, c)
        z3 = sum(p for _, p in found)
        check(z1 == z2 == z3 and z3 > 0, f"sibling zero counts {q}x{c:+d} ({a},{b})")
        print(f"  {q}x{c:+d} shape ({a},{b}): M1 = {z1}, M2 = {z2}, M3 = {z3} from cycles "
              f"{[x for x, _ in found]} (seed bound {bound}, {comb(b - 1, a - 1)} compositions)")

    print()
    print("=== EXPERIMENT 3: gcd(W(v), D) on non-zeros, and what cyclic symmetry buys ===")
    print("for d | D the set {v : d | W(v)} is closed under rotation (rotation identity), so counts move")
    print("in blocks of a words; z = (count - n/d) / sqrt(a n/d)")
    small_bias: List[Tuple[int, int, float, float]] = []
    for a, b in ((14, 23), (17, 27), (19, 31)):
        big_d = (1 << b) - 3 ** a
        n = comb(b - 1, a - 1)
        ds = [d for d in divisors(big_d) if d > 1]
        print(f"a={a}, b={b} (coprime shape), D={big_d}, n={n}, divisors with n/d >= 5: d | #(d | W) | n/d | z")
        worst = 0.0
        for d in ds:
            if n / d < 5:
                continue
            cnt, _ = mitm_count(a, b, 3, d)
            z = (cnt - n / d) / math.sqrt(a * n / d)
            if d > 16:
                worst = max(worst, abs(z))
            else:
                small_bias.append((a, d, cnt / (n / d) - 1, z))
            print(f"   {d:10d} | {cnt:8d} | {n / d:11.2f} | {z:+.2f}")
            if a == 14:
                check(cnt == sum(1 for w in brute_cache[14] if w % d == 0), f"MITM mod {d} = brute")
        check(worst < 4, f"divisor counts follow n/d for d > 16 at coprime shape a={a}")
    for a, d, rel, z in small_bias:
        print(f"   tiny modulus d={d} at a={a}: count is off n/d by {100 * rel:+.2f}% (z = {z:+.2f})")
    check(all(abs(rel) < 0.1 for _, _, rel, _ in small_bias), "tiny-modulus bias stays below 10%")
    a, b = 12, 20
    big_d = (1 << b) - 3 ** a
    ws = brute_cache[12]
    n = len(ws)
    print(f"a=12, b=20 (gcd 4), D={big_d} = 5 * 59 * 1753 with 1753 = 2^10 + 3^6, n={n}: d | #(d | W) | n/d | z")
    for d in [d for d in divisors(big_d) if d > 1]:
        cnt = sum(1 for w in ws if w % d == 0)
        print(f"   {d:10d} | {cnt:8d} | {n / d:11.2f} | {(cnt - n / d) / math.sqrt(a * n / d):+.2f}")
    squares = 0
    sq_hits = 0
    for cuts in itertools.combinations(range(1, 10), 5):
        u = tuple(j - i for i, j in zip((0,) + cuts, cuts + (10,)))
        squares += 1
        sq_hits += (w_eval(u + u) == (3 ** 6 + 2 ** 10) * w_eval(u))
    check(squares == 126 and sq_hits == 126, "square words uu: W(uu) = (3^6 + 2^10) W(u)")
    print(f"   the excess at 1753 is the {squares} square words uu: W(uu) = (3^6 + 2^10) W(u) on all {sq_hits}")
    pow_bad = 0
    seed = 777
    for _ in range(200):
        seed = (seed * 1103515245 + 12345) % (1 << 31)
        la = 2 + seed % 9
        u = []
        for _ in range(la):
            seed = (seed * 1103515245 + 12345) % (1 << 31)
            u.append(1 + (seed >> 8) % 4)
        u = tuple(u)
        lb = sum(u)
        for m in (2, 3, 4):
            if w_eval(u * m) * ((1 << lb) - 3 ** la) != w_eval(u) * ((1 << (m * lb)) - 3 ** (m * la)):
                pow_bad += 1
    check(pow_bad == 0, "power-word identity")
    print(f"   power words: W(u^m) (2^b' - 3^a') = W(u) (2^(m b') - 3^(m a')), 600 cases, mismatches = {pow_bad};")
    print("   so D_m | W(u^m) iff D_1 | W(u): symmetry hands back the same problem at the smaller shape")
    z5, _ = mitm_zero_count(12, 20, 3, 5)
    check(z5 == 6, "D/5 hits at a=12 are the 3x+5 cycles 19 and 23 repeated")
    print("   the 6 words with (D/5) | W are the 3x+5 cycles of 19 and 23 run four times")

    print()
    print("=== EXPERIMENT 4: scale (G3) - size of the complete seed search vs the composition count ===")
    print("       a |       b | log2 X_min bound | log2 #comps")
    for a in (41, 306, 15601, 79335):
        b = crit_b(a)
        bound = xmin_bound(a, b)
        check(bound < (1 << 71), f"seed bound below 2^71 at a={a}")
        note = ""
        if a <= 306:
            t = time.time()
            _, found = seed_cycles(a, b)
            check(found == [], f"no 3x+1 cycle of shape ({a},{b})")
            note = f" | M3 run: {len(found)} cycles in {time.time() - t:.3f}s"
        print(f" {a:7d} | {b:7d} | {math.log2(bound):16.2f} | {log2_comb(b - 1, a - 1):11.0f}{note}")
    best = (0.0, 0)
    p3 = 3 ** 11
    for a in range(12, 3001):
        p3 *= 3
        b = p3.bit_length()
        e = math.expm1(math.log1p(((1 << b) - p3) / p3) / a)
        ex = math.log(1 / (3 * e)) / math.log(a)
        if ex > best[0]:
            best = (ex, a)
    print(f"largest exponent log_a(X_min) over critical shapes 12 <= a <= 3000: {best[0]:.3f} at a = {best[1]}")
    check(best[0] < 14.3, "seed bound is below a^14.3 on the range")
    a_min = 205632218873398596256
    print(f"at a = {a_min}: search cost <= a^15.3 = 2^{15.3 * math.log2(a_min):.0f} steps "
          f"(a^14.3 seeds, a steps each), composition count = 2^(1.5 a) = 2^({1.5 * a_min:.3e})")

    print()
    print("=== EXPERIMENT 5: sibling discrimination (G2) ===")
    c3 = [c for c in range(-49, 50, 2) if c % 3 != 0]
    cyc3 = census(3, c3)
    cyc5 = census(5, [1])
    old = [r for r in cyc3 if r["x"] < 4000 and r["top"] <= 2_000_000]
    check(len(old) == 62 and max(r["a"] for r in old) == 26, "Stage 230 window reproduces 62 cycles, longest 26")
    check(len(cyc3) == 65, f"65 primitive 3x+c cycles with least element below 8000, found {len(cyc3)}")
    check(sorted(r["x"] for r in cyc5) == [1, 13, 17], "5x+1 cycles 1, 13, 17")
    new = sorted((r["c"], r["x"], r["a"], r["b"], r["top"]) for r in cyc3 if r not in old)
    print(f"Stage 230 window (x_min < 4000, no element above 2,000,000): {len(old)} cycles, longest a = "
          f"{max(r['a'] for r in old)}")
    print(f"window x_min < 8000, no cap on elements: {len(cyc3)} cycles; the 3 missed (c, x_min, a, b, largest "
          f"element): {new}")
    bad_id = bad_bound = bad_m3 = 0
    max_desc = 0.0
    total_seeds = 0
    per_c: Dict[int, int] = {}
    known = {(r["q"], r["c"], r["x"]) for r in cyc3 + cyc5}
    outside = set()
    for r in cyc3 + cyc5:
        q, c, x, a, b, v = r["q"], r["c"], r["x"], r["a"], r["b"], r["v"]
        big_d = (1 << b) - q ** a
        if c * w_eval(v, q) != x * big_d:
            bad_id += 1
        lhs = (q * x + c) ** a
        rhs = (1 << b) * x ** a
        if not (lhs >= rhs if c > 0 else lhs <= rhs):
            bad_bound += 1
        bound, found = seed_cycles(a, b, q, c)
        total_seeds += (bound + 1) // 2
        prim = [y for y, p in found if p == a and gcd(y, abs(c)) == 1]
        if x not in prim:
            bad_m3 += 1
        outside |= {(q, c, y) for y in prim if (q, c, y) not in known}
        max_desc = max(max_desc, math.log2(x) + math.log2(abs(c)) + math.log2(a))
        if q == 3:
            per_c[c] = max(per_c.get(c, 0), a)
    check(bad_id == 0, "census cycles are zeros: c W(v) = x_min D")
    check(bad_bound == 0, "exact product inequality at x_min")
    check(bad_m3 == 0, "M3 recovers every census cycle at its own shape")
    check(not outside, "M3 finds no primitive cycle outside the census at the census shapes")
    print(f"every one is a zero c W(v) = x_min D: failures {bad_id}; exact product inequality failures {bad_bound}")
    print(f"M3 at each cycle's own shape: misses {bad_m3}, seeds tried in total {total_seeds}, "
          f"cycles outside the census at those shapes: {len(outside)}")
    print(f"description length of a zero, log2 x_min + log2 |c| + log2 a: at most {max_desc:.2f} bits on all 68")
    b41 = crit_b(41)
    bound29, found29 = seed_cycles(41, b41, 3, 29)
    bound1, found1 = seed_cycles(41, b41, 3, 1)
    d41 = (1 << b41) - 3 ** 41
    check([y for y, _ in found29] == [3811, 7055] and found1 == [], "critical shape (41,65): 3x+29 vs 3x+1")
    check(d41 % 29 == 0, "29 | 2^65 - 3^41")
    print(f"critical convergent shape (41,65), log2 D = {math.log2(d41):.1f}, 2^{log2_comb(64, 40):.0f} compositions:")
    print(f"  3x+29: complete search of {(bound29 + 1) // 2} seeds -> cycles {[y for y, _ in found29]} "
          f"({sum(p for _, p in found29)} zeros of W(v) = 0 mod D/29)")
    print(f"  3x+1 : complete search of {(bound1 + 1) // 2} seeds -> cycles {found1}")
    thresholds = sorted(set(per_c.values()))
    print(f"axiom form on 3x+c holds iff a_0 > longest cycle; longest cycle per c takes the values {thresholds}")
    print("  " + " ".join(f"{c:+d}:{per_c[c]}" for c in sorted(per_c)))
    check(per_c[1] == 1 and per_c[-1] == 7 and per_c[5] == 17 and per_c[29] == 41, "thresholds for c = 1, -1, 5, 29")

    print("planted zeros at any length: Sturmian word v (description O(log a)), c_red = D / gcd(W(v), D)")
    for a in (41, 57, 100, 200):
        b = crit_b(a)
        v = tuple((i + 1) * b // a - i * b // a for i in range(a))
        big_d = (1 << b) - 3 ** a
        w = w_eval(v)
        g = gcd(w, big_d)
        c_red = big_d // g
        x = x0 = w // g
        good = True
        for k in v:
            y = 3 * x + c_red
            if v2(y) != k:
                good = False
                break
            x = y >> k
        check(good and x == x0 and gcd(x0, c_red) == 1, f"planted cycle a={a}")
        print(f"  a={a}, b={b}: 3x+c_red has a primitive cycle with word v; log2 c_red = "
              f"{math.log2(c_red):.1f} of log2 D = {math.log2(big_d):.1f}")

    print()
    elapsed = time.time() - t0
    print(f"total_errors={errors} elapsed={elapsed:.3f}s")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
