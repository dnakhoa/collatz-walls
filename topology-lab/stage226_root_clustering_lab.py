#!/usr/bin/env python3
"""Stage 226 lab: 2-adic root clustering around +-3, and the second-operator audit.

Neither the Collatz conjecture nor Erdos's ternary conjecture is proved here.

Checks (pure Python, exact integer / rational arithmetic):
  C1  Valuation ceiling V(L) for bases 3 and -3 against L and log2(3) L.
  C2  Newton polygon of Q(w) = P(z0 + w): slopes, the scale lemma, and the
      concentration bounds that come from P(1) and P(-1) being small.
  C3  Siblings: the same polygon at p = 5 and p = 7.
  C4  Residues of P(+-3) modulo 2^k: counts against 2^(L-k).
  D1  Factorizations of the known solutions; low-degree multipliers.
  D2  Carry-free products of balanced ternary expansions of powers of two.
  D3  The identity behind 64, and the cyclotomic search.
  D4  Substitution z -> z^3: powers of two with base-27 digits in {0, 1}.
"""
import sys
import time

from fractions import Fraction
from itertools import product

ERRORS = 0


def check(name, ok, extra=""):
    global ERRORS
    print(("PASS  " if ok else "FAIL  ") + name + (("   " + extra) if extra else ""))
    if not ok:
        ERRORS += 1


def vp(x, p=2):
    x = abs(x)
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def peval(c, z):
    r = 0
    for x in reversed(c):
        r = r * z + x
    return r


def polymul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


# ------------------------------------------------------------------ C1
def sub_sums(terms):
    vals = [0]
    for t in terms:
        vals += [v + t for v in vals]
    return vals


def vmax(L, b):
    """max v_2 over nonzero sums of distinct b^k, k < L (meet in the middle)."""
    h = L // 2
    A = sub_sums([b ** k for k in range(h)])
    B = [-x for x in sub_sums([b ** k for k in range(h, L)]) if x]
    best = max([vp(a) for a in A if a], default=-1)
    lo, hi = 0, 2 * L + 4
    while lo < hi:
        k = (lo + hi + 1) // 2
        m = (1 << k) - 1
        S = {a & m for a in A}
        if any((x & m) in S for x in B):
            lo = k
        else:
            hi = k - 1
    return max(best, lo)


def run_c1(LMAX=38):
    out = {}
    for b in (3, -3):
        V = [vmax(L, b) for L in range(1, LMAX + 1)]
        out[b] = V
        ex = [V[L - 1] - L for L in range(1, LMAX + 1)]
        tail = [f"{V[L - 1] / (L - 1):.3f}" for L in (10, 20, 30, LMAX)]
        print(f"      base {b:+d}: V(L) - L in [{min(ex)}, {max(ex)}], mean {sum(ex) / len(ex):+.2f};"
              f" V(L)/(L-1) at L = 10, 20, 30, {LMAX}: {tail}")
    V3, Vm = out[3], out[-3]
    check("C1 base 3: V(1), V(2), V(6) = 0, 2, 8 (the three solutions) and V(38) = 47",
          (V3[0], V3[1], V3[5], V3[37]) == (0, 2, 8, 47), str(V3))
    check("C1 base -3: V(1), V(2), V(5) = 0, 1, 6 (the three solutions)",
          (Vm[0], Vm[1], Vm[4]) == (0, 1, 6), str(Vm))
    # a power of two with L digits needs V(L) >= log2 of the smallest L-digit value
    full3 = [L for L in range(1, LMAX + 1) if 1 << V3[L - 1] >= 3 ** (L - 1)]
    fullm = [L for L in range(1, LMAX + 1) if 8 * (1 << Vm[L - 1]) > 5 * 3 ** (L - 1)]
    check("C1 V(L) reaches the size of an L-digit number only at L = 1, 2, 6 (base 3)",
          full3 == [1, 2, 6], str(full3))
    check("C1 and only at L = 1, 2, 5 (base -3)", fullm == [1, 2, 5], str(fullm))
    slope3 = V3[-1] / (LMAX - 1)
    slopem = Vm[-1] / (LMAX - 1)
    check("C1 V(L)/(L-1) at the largest L is below log2(3) = 1.585 for both bases",
          slope3 < 1.585 and slopem < 1.585, f"{slope3:.3f}, {slopem:.3f}")


# ------------------------------------------------------------------ C2
def taylor(coefs, z0):
    c = list(coefs)
    n = len(c)
    for i in range(n):
        for j in range(n - 2, i - 1, -1):
            c[j] += z0 * c[j + 1]
    return c


def slopes_of(c, p):
    """Valuations v_p(z0 - alpha_k) of the roots, from the Newton polygon of c."""
    pts = [(r, vp(x, p)) for r, x in enumerate(c) if x]
    hull = []
    for q in pts:
        while len(hull) >= 2:
            (ax, ay), (bx, by) = hull[-2], hull[-1]
            if (bx - ax) * (q[1] - ay) - (by - ay) * (q[0] - ax) <= 0:
                hull.pop()
            else:
                break
        hull.append(q)
    out = []
    for (r0, v0), (r1, v1) in zip(hull, hull[1:]):
        out += [Fraction(v0 - v1, r1 - r0)] * (r1 - r0)
    return out


def mult_z_plus_1_mod2(coefs):
    q = [x & 1 for x in coefs]
    m = 0
    while len(q) > 1 and sum(q) % 2 == 0:
        # divide by (z + 1) over F_2
        out = [0] * (len(q) - 1)
        carry = 0
        for i in range(len(q) - 1, 0, -1):
            carry ^= q[i]
            out[i - 1] = carry
        q = out
        m += 1
    return m


def run_c2(DMAX=14):
    probes = [1, -1, 5, -5, 7, 11, -13, 19]
    bad = {"sum": 0, "mu": 0, "lemma": 0, "thm": 0, "size": 0, "count": 0}
    n_polys = 0
    best = {3: {}, -3: {}}
    maxN = {3: [0, 0], -3: [0, 0]}
    for D in range(1, DMAX + 1):
        for w in range(1 << (D - 1)):
            coefs = [1] + [(w >> i) & 1 for i in range(D - 1)] + [1]
            s = sum(coefs)
            a = peval(coefs, -1)
            mu = mult_z_plus_1_mod2(coefs)
            if not (s <= D + 1 and abs(a) <= (D + 2) // 2):
                bad["size"] += 1
            for z0 in (3, -3):
                n_polys += 1
                c = taylor(coefs, z0)
                sl = slopes_of(c, 2)
                n = vp(c[0])
                if sum(sl) != n or len(sl) != D:
                    bad["sum"] += 1
                if sum(1 for x in sl if x > 0) != mu or min(r for r, x in enumerate(c) if x & 1) != mu:
                    bad["mu"] += 1
                for z1 in probes:
                    val = peval(coefs, z1)
                    if val:
                        t = vp(z0 - z1)
                        if sum(min(x, t) for x in sl) > vp(val):
                            bad["lemma"] += 1
                N1 = sum(1 for x in sl if x > 1)
                N2 = sum(1 for x in sl if x > 2)
                far1 = sum(x for x in sl if x <= 1)
                far2 = sum(x for x in sl if x <= 2)
                maxN[z0][0] = max(maxN[z0][0], N1)
                maxN[z0][1] = max(maxN[z0][1], N2)
                if z0 == 3:
                    ok = N1 + far1 <= vp(s) and (a == 0 or 2 * N2 + far2 <= vp(a))
                else:
                    ok = 2 * N2 + far2 <= vp(s) and (a == 0 or N1 + far1 <= vp(a))
                if not ok:
                    bad["thm"] += 1
                # counts of close roots that follow from the bounds
                if z0 == 3:
                    okc = (1 << N1) <= D + 1 and (a == 0 or (1 << (2 * N2)) <= (D + 2) // 2)
                else:
                    okc = (1 << (2 * N2)) <= D + 1
                if not okc:
                    bad["count"] += 1
                if n > best[z0].get(D, (-1,))[0]:
                    best[z0][D] = (n, sorted(sl, reverse=True)[:3], s, a)
    check(f"C2 slopes sum to v_2(P(z0)) on all 0/1 polynomials of degree <= {DMAX}, z0 = 3 and -3",
          bad["sum"] == 0, f"cases={n_polys}")
    check("C2 number of roots in the residue disc = multiplicity of (1 + z) in P mod 2",
          bad["mu"] == 0)
    check("C2 scale lemma: sum_k min(v_k, t) <= v_2(P(z1)) at 8 probe points", bad["lemma"] == 0)
    check("C2 sizes: P(1) <= D + 1 and |P(-1)| <= (D + 2)/2", bad["size"] == 0)
    check("C2 concentration bounds at z0 = 3 (from P(1), and from P(-1) when nonzero) and at z0 = -3",
          bad["thm"] == 0)
    check("C2 counts: 2^N_1 <= D + 1 at z0 = 3 (and 4^N_2 <= (D + 2)/2 when P(-1) != 0); 4^N_2 <= D + 1 at z0 = -3",
          bad["count"] == 0, f"largest N_1, N_2 seen: base 3 {maxN[3]}, base -3 {maxN[-3]}")
    for z0 in (3, -3):
        row = ", ".join(f"D={D}: n={v[0]} top={[str(x) for x in v[1]]}" for D, v in sorted(best[z0].items())
                        if D in (1, 4, 5, 8, 11, 14))
        print(f"      largest v_2(P({z0:+d})) per degree, with its three largest root valuations: {row}")
    # the known solutions
    sols = {"1+z at 3": ([1, 1], 3), "256 at 3": ([1, 1, 1, 0, 0, 1], 3),
            "1+z at -3": ([1, 1], -3), "64 at -3": ([1, 0, 1, 1, 1], -3)}
    got = {k: [str(x) for x in sorted(slopes_of(taylor(c, z0), 2), reverse=True)] for k, (c, z0) in sols.items()}
    check("C2 root valuations of the solutions: [2], [6,2,0,0,0], [1], [6,0,0,0]",
          got == {"1+z at 3": ["2"], "256 at 3": ["6", "2", "0", "0", "0"],
                  "1+z at -3": ["1"], "64 at -3": ["6", "0", "0", "0"]}, str(got))
    # the residue disc can hold every root while few are beyond scale 1
    ones = [1] * 8
    sl = slopes_of(taylor(ones, 3), 2)
    check("C2 all-ones polynomial of degree 7: 7 roots in the disc, 1 beyond scale 1",
          sum(1 for x in sl if x > 0) == 7 and sum(1 for x in sl if x > 1) == 1,
          str(sorted(str(x) for x in sl)))


# ------------------------------------------------------------------ C3
def run_c3(DMAX=12):
    table = {}
    for p in (2, 5, 7):
        row = []
        for D in (4, 8, DMAX):
            m = Fraction(0)
            for w in range(1 << (D - 1)):
                coefs = [1] + [(w >> i) & 1 for i in range(D - 1)] + [1]
                sl = slopes_of(taylor(coefs, 3), p)
                m = max(m, sum(min(x, 1) for x in sl))
            row.append(str(m))
        table[p] = row
    check("C3 largest mass at scale 1 around z0 = 3, degrees 4, 8, 12, for p = 2, 5, 7", True, str(table))
    c = [0] * 11
    c[0] = c[10] = 1
    sl = slopes_of(taylor(c, 3), 5)
    check("C3 1 + z^10 has 5 roots in the 5-adic residue disc of 3 (half its degree)",
          sum(1 for x in sl if x > 0) == 5, str(sorted(set(str(x) for x in sl))))


# ------------------------------------------------------------------ C4
def run_c4(L=20):
    out = {}
    worst = 0.0
    for b in (3, -3):
        vals = sub_sums([b ** k for k in range(L)])
        hist = [0] * 80
        for v in vals:
            if v:
                hist[vp(v)] += 1
        row = []
        cum = sum(hist)
        for k in range(0, 15):
            e = 2 ** (L - k)
            z = (cum - e) / e ** 0.5
            row.append(round(z, 1))
            if k >= 3:
                worst = max(worst, abs(z))
            cum -= hist[k]
        out[b] = row
    check(f"C4 number of {L}-digit words with 2^k | P(+-3) against 2^(L-k), in standard errors, k <= 14:"
          " all within 3.5",
          worst < 3.5, str(out))


# ------------------------------------------------------------------ D1
def bt(N):
    d = []
    while N:
        r = N % 3
        if r == 2:
            r = -1
        d.append(r)
        N = (N - r) // 3
    return d


def is01(c):
    return all(x in (0, 1) for x in c)


def run_d1():
    W = [1, 0, 1, -1, 1]
    # irreducibility of W over Z: no factor of degree 1 or 2 with small coefficients
    fac = []
    for q in product(range(-4, 5), repeat=3):
        if q[2] == 0 and q[1] == 0:
            continue
        f = [x for x in q]
        while f and f[-1] == 0:
            f.pop()
        if len(f) < 2 or f[-1] != 1:
            continue
        # exact division test
        num = W[:]
        quo = []
        ok = True
        while len(num) >= len(f):
            k = num[-1]
            quo.append(k)
            for i in range(len(f)):
                num[len(num) - len(f) + i] -= k * f[i]
            num.pop()
        if any(num):
            ok = False
        if ok:
            fac.append(f)
    check("D1 1 + z^2 - z^3 + z^4 has no monic integer factor of degree 1 or 2", fac == [], str(fac))
    check("D1 it is 1 + z^2 Phi_6(z), and its twist is 1 + z^2 Phi_3(z)",
          W == [1, 0, 1, -1, 1] and polymul([0, 0, 1], [1, -1, 1])[2:] == [1, -1, 1])
    # multipliers with coefficients in {-2..2}, degree <= 6, constant term 1
    srcs = {3: [[1], [1, 1], [1, 1, 1, 0, 0, 1]], -3: [[1], [1, 1], [1, 0, 1, 1, 1]]}
    n_mult = {3: 0, -3: 0}
    hits = {3: [], -3: []}
    for tail in product(range(-2, 3), repeat=6):
        F = [1] + list(tail)
        while F[-1] == 0 and len(F) > 1:
            F.pop()
        for z0 in (3, -3):
            v = abs(peval(F, z0))
            if v == 0 or v & (v - 1):
                continue
            n_mult[z0] += 1
            if F == [1]:
                continue
            for P in srcs[z0]:
                if is01(polymul(F, P)):
                    hits[z0].append(("".join("T" if x < 0 else str(x) for x in F) if all(abs(x) <= 1 for x in F) else str(F),
                                     "".join(map(str, P))))
    want3 = sorted([("11", "1"), ("111001", "1"), ("101T1", "11")])
    wantm = sorted([("11", "1"), ("10111", "1")])
    check("D1 multipliers F (coefficients -2..2, degree <= 6) with F(3) = +-2^j sending a solution to a 0/1 word:"
          " 1+z on 1, 256 on 1, and 1+z^2-z^3+z^4 on 1+z",
          sorted(hits[3]) == want3, f"multipliers={n_mult[3]} hits={sorted(hits[3])}")
    check("D1 same at -3: only 1+z on 1 and 64 on 1",
          sorted(hits[-3]) == wantm, f"multipliers={n_mult[-3]} hits={sorted(hits[-3])}")
    # domains on which a multiplier keeps 0/1 words 0/1
    dom = {}
    for name, F in (("1+z", [1, 1]), ("1+z^2-z^3+z^4", W), ("1+z^2+z^3+z^4", [1, 0, 1, 1, 1])):
        row = []
        for L in (4, 8, 12, 16):
            cnt = 0
            for w in range(1 << (L - 1)):
                P = [1] + [(w >> i) & 1 for i in range(L - 1)]
                if is01(polymul(F, P)):
                    cnt += 1
            row.append(cnt)
        dom[name] = row
    check("D1 number of 0/1 words of length 4, 8, 12, 16 kept 0/1 by each multiplier", True, str(dom))
    return dom


# ------------------------------------------------------------------ D2
def run_d2(M=600):
    X = 1 << 16
    K = [sum(d * X ** i for i, d in enumerate(bt(1 << m))) for m in range(2 * M + 1)]
    pairs = []
    for a in range(1, M + 1):
        Ka = K[a]
        for b in range(a, M + 1):
            if Ka * K[b] == K[a + b]:
                pairs.append((a, b))
    check(f"D2 carry-free products BT(2^a) BT(2^b) = BT(2^(a+b)), 1 <= a <= b <= {M}",
          pairs == [(1, 2), (1, 3), (1, 8), (2, 3), (2, 6), (2, 9), (2, 16), (3, 6), (3, 8), (5, 6)],
          str(pairs))
    dec = sorted({a + b for a, b in pairs})
    check("D2 exponents a + b that occur (both factors <= 600):"
          " 3, 4, 5, 8, 9, 11, 18", dec == [3, 4, 5, 8, 9, 11, 18], str(dec))
    W = [1, 0, 1, -1, 1]
    f11 = polymul(polymul([-1, 1], polymul([1, 1], [1, 1])), W)
    check("D2 BT(2^11) = (z - 1)(z + 1)^2 (1 + z^2 - z^3 + z^4)", f11 == bt(1 << 11))
    return pairs


# ------------------------------------------------------------------ D3
def cyclo_value(m, z):
    """Phi_m(z) from prod_{d | m} (z^d - 1)^mu(m/d)."""
    num, den = 1, 1
    for d in range(1, m + 1):
        if m % d:
            continue
        q = m // d
        mu = 1
        x = q
        f = 2
        while f * f <= x:
            if x % f == 0:
                x //= f
                if x % f == 0:
                    mu = 0
                    break
                mu = -mu
            f += 1
        if mu and x > 1:
            mu = -mu
        if mu == 1:
            num *= z ** d - 1
        elif mu == -1:
            den *= z ** d - 1
    return num // den


def run_d3(JMAX=400, MMAX=600):
    # (z - 1)^6 - 1 = z (z - 2) (z^2 - 3z + 3) (z^2 - z + 1)
    lhs = [1]
    for _ in range(6):
        lhs = polymul(lhs, [-1, 1])
    lhs[0] -= 1
    rhs = polymul(polymul([0, 1], [-2, 1]), polymul([3, -3, 1], [1, -1, 1]))
    check("D3 (z-1)^6 - 1 = z (z-2) (z^2-3z+3) Phi_6(z)", lhs == rhs)
    good = [b for b in range(-50, 51) if b - 2 == 1 and b * b - 3 * b + 3 == b]
    alt = [b for b in range(-50, 51) if abs(b) >= 2 and (b - 2) * (b * b - 3 * b + 3) in (b, -b, 1, -1, b * b, -b * b)]
    check("D3 z - 2 = 1 and z^2 - 3z + 3 = z hold together only at z = 3",
          good == [3], f"bases with (z-2)(z^2-3z+3) = +-1, +-z, +-z^2: {alt}")
    sq = polymul([-1, 0, 1], [-1, 0, 1])
    W = [1, 0, 1, -1, 1]
    diff = [x - y for x, y in zip(W, sq)]
    check("D3 1 + z^2 - z^3 + z^4 = (z^2 - 1)^2 + z^2 (3 - z): 64 is the square of 9 - 1 with one carry",
          diff == polymul([0, 0, 1], [3, -1]) + [0])
    hits = []
    for z0 in (3, -3):
        table = {}
        for m in range(1, MMAX + 1):
            table.setdefault(cyclo_value(m, z0), []).append(m)
        for j in range(0, JMAX + 1):
            for sign in (1, -1):
                N = sign * (1 << j) - 1
                if N == 0:
                    continue
                k = vp(N, 3)
                R = N // z0 ** k
                if R * z0 ** k != N:
                    continue
                for m in table.get(R, []):
                    hits.append((z0, sign * (1 << j), k, m))
    check(f"D3 all +-2^j = 1 + z^k Phi_m(z) at z = +-3, j <= {JMAX}, m <= {MMAX}", True, str(hits))
    return hits


# ------------------------------------------------------------------ D4
def lift_search(base, N):
    per = 1
    while pow(2, per, base) != 1:
        per += 1
    cands = [r for r in range(per) if pow(2, r, base) <= 1]
    mod = per
    j = 1
    nodes = len(cands)
    while True:
        j += 1
        p = base ** j
        q = base ** (j - 1)
        new = []
        for r in cands:
            n = r
            for _ in range(base):
                if n > N:
                    break
                if pow(2, n, p) // q <= 1:
                    new.append(n)
                n += mod
        mod *= base
        cands = new
        nodes += len(new)
        if (mod > N and all(n <= p.bit_length() - 1 for n in cands)) or j > 400:
            return cands, nodes


def run_d4(N=10 ** 18):
    c, nodes = lift_search(27, N)
    check("D4 2^n with base-27 digits in {0,1}, n <= 10^18: only n = 0", c == [0], f"nodes={nodes}")


def main():
    t0 = time.time()
    run_c1()
    run_c2()
    run_c3()
    run_c4()
    run_d1()
    run_d2()
    run_d3()
    run_d4()
    print(f"total_errors={ERRORS}  elapsed={time.time() - t0:.1f}s")
    return 1 if ERRORS else 0


if __name__ == "__main__":
    sys.exit(main())
