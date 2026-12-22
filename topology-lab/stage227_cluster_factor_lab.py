#!/usr/bin/env python3
"""Stage 227 lab: the cluster factor, root-of-unity probes, and the Liouville gap.

Neither the Collatz conjecture nor Erdos's ternary conjecture is proved here.

Checks (pure Python, exact integer / rational arithmetic, fixed random seed):
  B1  Teichmuller probes: omega(g) in Z_p and its depth t_p = v_p(g^(p-1) - 1).
  B2  Probe inequality at every prime: sum_k min(v_k, t_p) <= v_p(P(omega))
      <= v_p(Norm P(zeta_e)) <= phi(e) log_p(P(1)), all 0/1 polynomials of degree <= 12.
  B3  Roots of unity near g: v_p(Phi_m(g)) for m <= 240 (the deepest probe has depth t_p).
  B4  Solutions whose deep root is the probe itself; sibling census p^n in base 3.
  B5  Base 5 with digits {0,1,2}: the Stage 226 bounds, checked numerically.
  B6  Powers u^m of 0/1 words: digit k is m mod 3; cubes of 1 + 3^k and of odd repunits; census.
  A1  Near-record words for 3 <= L <= 38, bases 3 and -3: Newton polygon anatomy.
  A2  Anatomy of words within 2 of the best against moderately deep control words.
  A3  Explicit factorization P = P_cl * R over Z_2 (mod 2^K) for near-record words.
  A4  Rational approximations of the deep root: Newton step, lattice minima.
"""
import math
import random
import sys
import time

from fractions import Fraction

from stage226_root_clustering_lab import peval, slopes_of, taylor, vp

ERRORS = 0


def check(name, ok, extra=""):
    global ERRORS
    print(("PASS  " if ok else "FAIL  ") + name + (("   " + extra) if extra else ""))
    if not ok:
        ERRORS += 1


# ------------------------------------------------------------------ B: probes
def mobius(n):
    mu, d = 1, 2
    while d * d <= n:
        if n % d == 0:
            n //= d
            if n % d == 0:
                return 0
            mu = -mu
        d += 1
    return -mu if n > 1 else mu


def phi(n):
    return sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)


def cyclo_value(m, g):
    """Phi_m(g) from the Moebius product."""
    val = Fraction(1)
    for d in range(1, m + 1):
        if m % d == 0:
            mu = mobius(m // d)
            if mu == 1:
                val *= g ** d - 1
            elif mu == -1:
                val /= g ** d - 1
    assert val.denominator == 1
    return int(val)


def polydivmod(a, b):
    """a = q b + r for monic b (lists, low degree first)."""
    a = list(a)
    q = [0] * max(len(a) - len(b) + 1, 1)
    for i in range(len(a) - len(b), -1, -1):
        q[i] = a[i + len(b) - 1]
        if q[i]:
            for j, y in enumerate(b):
                a[i + j] -= q[i] * y
    return q, a[:len(b) - 1]


_CYC = {}


def cyclo(m):
    if m not in _CYC:
        num = [-1] + [0] * (m - 1) + [1]
        for d in range(1, m):
            if m % d == 0:
                num, rem = polydivmod(num, cyclo(d))
                assert not any(rem)
        _CYC[m] = num
    return _CYC[m]


def det(M):
    M = [[Fraction(x) for x in row] for row in M]
    n, d = len(M), Fraction(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] != 0), None)
        if piv is None:
            return 0
        if piv != i:
            M[i], M[piv] = M[piv], M[i]
            d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            if f:
                for col in range(i, n):
                    M[r][col] -= f * M[i][col]
    assert d.denominator == 1
    return int(d)


def cyclo_norm(c, e):
    """Norm from Q(zeta_e) of P(zeta_e) = product over primitive e-th roots of unity."""
    f = cyclo(e)
    n = len(f) - 1
    _, r = polydivmod(list(c) + [0] * max(0, n + 1 - len(c)), f)
    cols = []
    for _ in range(n):
        cols.append(r + [0] * (n - len(r)))
        _, r = polydivmod([0] + cols[-1], f)
    return det([[cols[j][i] for j in range(n)] for i in range(n)])


def probe(g, p, K=14):
    """(e, t_p, omega mod p^K): the root of unity of Z_p congruent to g, and its depth."""
    if p == 2:
        w = 1 if g % 4 == 1 else -1
        return (1 if w == 1 else 2), vp(g - w, 2), w
    M = p ** K
    w = pow(g % M, p ** (K - 1), M)
    e = next(k for k in range(1, p) if pow(g, k, p) == 1)
    return e, vp(g ** (p - 1) - 1, p), w


def run_b1():
    rows = []
    ok = True
    for g, p in ((3, 2), (-3, 2), (5, 2), (7, 2), (3, 5), (3, 7), (3, 11), (3, 13), (-3, 5), (-3, 7),
                 (2, 5), (2, 7), (2, 1093)):
        e, t, w = probe(g, p)
        M = p ** 14
        depth = vp((g - w) % M if p > 2 else g - w, p)
        order_ok = pow(w, e, M) == 1 if p > 2 else w ** e == 1
        ok &= depth == t and order_ok
        rows.append((g, p, e, t))
    check("B1 omega(g) has order e = ord_p(g) and v_p(g - omega) = v_p(g^(p-1) - 1)", ok,
          "(g, p, e, t_p) = " + str(rows))
    check("B1 depth 2 occurs at (3, 2) and at the Wieferich pair (3, 11); (2, 1093) is the base-2 Wieferich prime",
          probe(3, 2)[1] == 2 and probe(3, 11)[1] == 2 and probe(2, 1093)[1] == 2 and probe(3, 5)[1] == 1)


def all_words(D):
    """0/1 polynomials of exact degree D with constant term 1."""
    if D == 0:
        yield [1]
        return
    for m in range(1 << (D - 1)):
        yield [1] + [(m >> k) & 1 for k in range(D - 1)] + [1]


def run_b2(DMAX=12):
    pairs = ((3, 2), (3, 5), (3, 7), (3, 11), (3, 13), (-3, 5), (-3, 7))
    K = 14
    bad_scale = bad_norm = bad_arch = cases = vanish = 0
    table = {gp: {} for gp in pairs}
    for g, p in pairs:
        e, t, w = probe(g, p, K)
        M = p ** K
        for D in range(1, DMAX + 1):
            best_mass = best_disc = 0
            for c in all_words(D):
                sl = slopes_of(taylor(c, g), p)
                mass = sum(min(x, t) for x in sl)
                disc = sum(1 for x in sl if x > 0)
                N = cyclo_norm(c, e)
                if N == 0:
                    vanish += 1
                    continue
                cases += 1
                best_mass = max(best_mass, mass)
                best_disc = max(best_disc, disc)
                pw = peval(c, w) % M if p > 2 else peval(c, w)
                vw = vp(pw, p) if pw else K
                if mass > vw:
                    bad_scale += 1
                if vw > vp(N, p):
                    bad_norm += 1
                if abs(N) > sum(c) ** phi(e):
                    bad_arch += 1
            table[(g, p)][D] = (best_mass, best_disc)
    check(f"B2 probe inequality sum_k min(v_k, t_p) <= v_p(P(omega)), {cases} cases at 7 pairs (g, p)",
          bad_scale == 0, f"violations {bad_scale}; P(zeta_e) = 0 in {vanish} further cases")
    check("B2 v_p(P(omega)) <= v_p(Norm P(zeta_e))", bad_norm == 0, f"violations {bad_norm}")
    check("B2 |Norm P(zeta_e)| <= P(1)^phi(e)", bad_arch == 0, f"violations {bad_arch}")
    for gp in pairs:
        e, t, _ = probe(*gp)
        row = [str(table[gp][D][0]) for D in (4, 8, 12)]
        disc = [table[gp][D][1] for D in (4, 8, 12)]
        bound = [f"{phi(e) * math.log(D + 1, gp[1]):.2f}" for D in (4, 8, 12)]
        print(f"      (g, p) = {gp}: t_p = {t}, e = {e}; largest mass at D = 4, 8, 12: {row}"
              f" (bound phi(e) log_p(D+1): {bound}); most roots in the residue disc: {disc}")
    worst = max(table[gp][D][0] - phi(probe(*gp)[0]) * math.log(D + 1, gp[1])
                for gp in pairs for D in range(1, DMAX + 1))
    check("B2 when P(zeta_e) != 0 the mass never exceeds phi(e) log_p(D+1), at any of the 7 pairs", worst <= 1e-9,
          f"largest excess {worst:.3f}")


def run_b3(MMAX=240):
    ok = True
    rows = []
    for g, p in ((3, 2), (-3, 2), (7, 2), (3, 5), (3, 7), (3, 11), (3, 13), (2, 7)):
        e, t, _ = probe(g, p)
        pos = {}
        for m in range(1, MMAX + 1):
            v = vp(cyclo_value(m, g), p)
            if v:
                pos[m] = v
        if p == 2:
            expect = {1: vp(g - 1, 2), 2: vp(g + 1, 2)}
            j = 4
            while j <= MMAX:
                expect[j] = 1
                j *= 2
        else:
            expect = {e: t}
            m = e * p
            while m <= MMAX:
                expect[m] = 1
                m *= p
        ok &= pos == expect and max(pos.values()) == t
        rows.append((g, p, sorted(pos.items())[:4]))
    check("B3 v_p(Phi_m(g)) > 0 only for m = e p^j; it is t_p at the probe and 1 on each p-power twist (m <= 240)",
          ok, str(rows))


def digits_ok(n, base=3, allowed=(0, 1)):
    while n:
        n, r = divmod(n, base)
        if r not in allowed:
            return False
    return True


def run_b4():
    # solutions whose deep root is the probe: P cyclotomic
    c = [1, 1]
    check("B4 4 = P(3) with P = 1 + z: its root -1 is the 2-adic probe of 3", peval(c, 3) == 4 and peval(c, probe(3, 2)[2]) == 0)
    c5 = [1] * 5
    e, t, w = probe(3, 11)
    check("B4 121 = 11^2 = 11111 in base 3 = Phi_5(3): the probe omega(3) in Z_11 is a root, at depth t = 2",
          peval(c5, 3) == 121 and peval(c5, w) % 11 ** 14 == 0 and e == 5 and t == 2
          and slopes_of(taylor(c5, 3), 11) == [2, 0, 0, 0])
    c3 = [1] * 3
    check("B4 13 = 111 in base 3 = Phi_3(3), and 1093 = 1111111 in base 3 = Phi_7(3)",
          peval(c3, 3) == 13 and peval([1] * 7, 3) == 1093 and peval(c3, probe(3, 13)[2]) % 13 ** 14 == 0)
    W = [1, 0, 1, -1, 1]
    no_cyc = all(cyclo_norm(W, m) != 0 for m in range(1, 31))
    check("B4 64 = W(3), W = 1 + z^2 - z^3 + z^4: one root at depth 6, and no root of unity of order <= 30 is a root",
          peval(W, 3) == 64 and slopes_of(taylor(W, 3), 2) == [6, 0, 0, 0] and no_cyc)
    census = {}
    for p in [q for q in range(2, 400) if q != 3 and all(q % d for d in range(2, int(q ** 0.5) + 1))]:
        x, hits = 1, []
        for n in range(0, 1501):
            if digits_ok(x):
                hits.append(n)
            x *= p
        if len(hits) > 1:
            census[p] = hits
    expect = {2: [0, 2, 8], 11: [0, 2, 6], 13: [0, 1, 3], 19: [0, 2], 29: [0, 2], 31: [0, 1], 37: [0, 1], 83: [0, 2],
              109: [0, 1], 163: [0, 2], 271: [0, 1, 3], 283: [0, 1], 337: [0, 1]}
    check("B4 p^n with ternary digits in {0,1}, primes p < 400, n <= 1500: 13 primes have a solution with n >= 1;"
          " 5 and 7 have none; 2, 11, 13, 271 have two", census == expect, str(census))


def run_b5(DMAX=7):
    bad = cases = 0
    best = {}
    for D in range(1, DMAX + 1):
        top = 0
        for m in range(3 ** (D - 1)):
            mid, x = [], m
            for _ in range(D - 1):
                x, r = divmod(x, 3)
                mid.append(r)
            for c0 in (1, 2):
                for lead in (1, 2):
                    c = [c0] + mid + [lead]
                    sl = slopes_of(taylor(c, 5), 2)
                    p1, pm = peval(c, 1), peval(c, -1)
                    cases += 1
                    if sum(min(x, 2) for x in sl) > vp(p1) - vp(lead):
                        bad += 1
                    if pm and sum(min(x, 1) for x in sl) > vp(pm) - vp(lead):
                        bad += 1
                    top = max(top, vp(peval(c, 5)))
        best[D] = top
    check(f"B5 base 5, digits {{0,1,2}}: sum min(v_k, 2) <= v_2(P(1)) - v_2(lead) and the scale-1 bound at -1 ({cases} polynomials)",
          bad == 0, f"violations {bad}; largest v_2(P(5)) by degree {best}")


# ------------------------------------------------------------------ A: near-record words
def run_b6(LMAX=12, MMAX=10, KMAX=60):
    """Powers u^m of 0/1 words: which stay 0/1 in base 3."""
    print("\nB6  powers of 0/1 words")
    hits, bad_digit, cases = {}, 0, 0
    for L in range(2, LMAX + 1):
        for mask in range((1 << (L - 1)) | 1, 1 << L, 2):        # low and top digit 1
            u = sum(3**i for i in range(L) if mask >> i & 1)
            k = next(i for i in range(1, L) if mask >> i & 1)       # u = 1 + 3^k w, w = 1 mod 3
            x = u
            for m in range(2, MMAX + 1):
                x *= u
                cases += 1
                bad_digit += (x // 3**k) % 3 != m % 3
                if digits_ok(x):
                    hits.setdefault(m, []).append(u)
    check(f"B6 digit k of u^m is m mod 3 for u = 1 + 3^k w, w = 1 mod 3 ({cases} cases), so m = 2 mod 3 never gives a 0/1 word",
          bad_digit == 0 and not any(m % 3 == 2 for m in hits), f"violations {bad_digit}")
    two_term = all(digits_ok((1 + 3**k) ** 3) for k in range(2, KMAX + 1)) and not digits_ok(4**3)
    check(f"B6 (1 + 3^k)^3 = 1 + 3^(k+1) + 3^(2k+1) + 3^(3k) is a 0/1 word for 2 <= k <= {KMAX}, and fails at k = 1 (27 + 27)", two_term)
    check(f"B6 0/1 words of length <= {LMAX}, 2 <= m <= {MMAX}: cubes of 23 words, the fourth power of 4 only, nothing else",
          {m: len(v) for m, v in hits.items()} == {3: 23, 4: 1} and hits[4] == [4]
          and {13, 121, 271} <= set(hits[3]), str({m: len(v) for m, v in hits.items()}))
    rep = lambda r: (3**r - 1) // 2
    odd_ok = all(digits_ok(rep(r) ** 3) for r in range(1, 62, 2))
    split = all(rep(r) ** 3 == sum(9**i for i in range((r + 1) // 2)) + 3 ** (2 * r + 1) * sum(9**i for i in range((r - 1) // 2))
                for r in range(1, 62, 2))
    even_bad = [r for r in range(2, 61, 2) if digits_ok(rep(r) ** 3)]
    check("B6 the cube of the repunit (3^r - 1)/2 is a 0/1 word for every odd r <= 61: ones at even places 0..r-1 and odd places"
          " 2r+1..3r-2; for even r <= 60 it never is", odd_ok and split and even_bad == [], f"even r with a 0/1 cube: {even_bad}")
    check("B6 13^3, 11^6 = 121^3 and 1093^3 are repunit cubes (r = 3, 5, 7); 271 = 101001_3 is not a repunit; 256 = 4^4 is no cube",
          rep(3) == 13 and rep(5) == 121 and rep(7) == 1093 and 271 == 1 + 27 + 243 and digits_ok(271**3))
    multi = sorted(u for u in hits.get(3, []) if bin(sum(1 << i for i in range(40) if (u // 3**i) % 3)).count("1") >= 3)
    print(f"      cubes of words with at least three ones: {multi}")


def half_sums(powers):
    vals = [0]
    for t in powers:
        vals += [v + t for v in vals]
    return vals


def near_records(L, b, slack=1):
    """Words with exactly L digits, low digit 1 and top digit 1, within `slack` of the best v_2."""
    h = L // 2
    A = [1 + x for x in half_sums([b ** k for k in range(1, h)])]
    B = [b ** (L - 1) + x for x in half_sums([b ** k for k in range(h, L - 1)])]
    lo, hi = 0, 2 * L + 4
    while lo < hi:
        k = (lo + hi + 1) // 2
        m = (1 << k) - 1
        S = {a & m for a in A}
        if any(((-x) & m) in S for x in B):
            lo = k
        else:
            hi = k - 1
    m = (1 << max(lo - slack, 0)) - 1
    idx = {}
    for i, a in enumerate(A):
        idx.setdefault(a & m, []).append(i)
    out = []
    for j, x in enumerate(B):
        for i in idx.get((-x) & m, ()):
            word = 1 | (i << 1) | (j << h) | (1 << (L - 1))
            out.append((vp(A[i] + x), word))
    out.sort(reverse=True)
    return lo, out


def anatomy(word, L, b):
    c = [(word >> k) & 1 for k in range(L)]
    tc = taylor(c, b)
    sl = slopes_of(tc, 2)
    n = vp(tc[0])
    s = sum(c)
    pm = peval(c, -1)
    pos = [x for x in sl if x > 0]
    cl = [x for x in sl if x > 1]
    return dict(c=c, tc=tc, sl=sl, n=n, s=s, pm=pm, pos=pos, cl=cl, L=L, b=b,
                vc1=vp(tc[1]) if tc[1] else 99)


def collect(LMAX, per_L=4):
    """recs: the best per_L words within 1 of the best valuation; wide: every word within 2 of it."""
    recs, wide, best = [], [], {}
    for b in (3, -3):
        for L in range(3, LMAX + 1):
            v, ws = near_records(L, b, slack=2)
            best[(b, L)] = v
            top = [(n, w) for n, w in ws if n >= v - 1][:per_L]
            recs += [anatomy(w, L, b) for n, w in top]
            if L >= 12:
                wide += [anatomy(w, L, b) for n, w in ws]
    return recs, wide, best


def controls(LMAX, per_L=30, depth=6, seed=227):
    rng = random.Random(seed)
    out = []
    for b in (3, -3):
        for L in range(12, LMAX + 1):
            pw = [b ** k for k in range(L)]
            got = 0
            while got < per_L:
                word = 1 | (rng.getrandbits(L - 2) << 1) | (1 << (L - 1))
                val = sum(pw[k] for k in range(L) if (word >> k) & 1)
                if val % (1 << depth) == 0:
                    out.append(anatomy(word, L, b))
                    got += 1
    return out


def mean_se(xs):
    n = len(xs)
    m = sum(xs) / n
    var = sum((x - m) ** 2 for x in xs) / (n - 1)
    return m, math.sqrt(var / n)


def run_a1(recs, best, LMAX):
    ok_sum = all(sum(r["sl"]) == r["n"] for r in recs)
    check(f"A1 near-record words, 3 <= L <= {LMAX}, bases 3 and -3: {len(recs)} words; slopes sum to v_2(P(g))", ok_sum)
    bad = 0
    for r in recs:
        t1, t2 = (1, 2) if r["b"] == 3 else (2, 1)        # depth of the probes +1 and -1
        if sum(min(x, t1) for x in r["sl"]) > vp(r["s"]):
            bad += 1
        if r["pm"] and sum(min(x, t2) for x in r["sl"]) > vp(r["pm"]):
            bad += 1
        if len(r["cl"]) > vp(r["s"]):
            bad += 1
    check("A1 Stage 226 bounds on every near-record word (probes +1 and -1; cluster size <= v_2(P(1)))", bad == 0,
          f"violations {bad}")
    for b in (3, -3):
        rr = [r for r in recs if r["b"] == b and r["L"] >= 12]
        iso = sum(1 for r in rr if r["sl"].count(r["sl"][0]) == 1)
        share, se = mean_se([float(r["sl"][0]) / r["n"] for r in rr])
        sizes = {}
        for r in rr:
            sizes[len(r["cl"])] = sizes.get(len(r["cl"]), 0) + 1
        rest = max(r["n"] - r["sl"][0] for r in rr)
        gap = [(L, round((math.log2(abs(peval(r["c"], b))) - r["n"]) / L, 3))
               for L in (6, 12, 20, 30, LMAX) for r in [next(x for x in recs if x["b"] == b and x["L"] == L)]]
        print(f"      base {b:+d}, L >= 12: {len(rr)} words; deepest root alone at its depth in {iso};"
              f" share of v_2(P(g)) on it {share:.3f} +- {se:.3f}; cluster sizes {dict(sorted(sizes.items()))};"
              f" largest v_2(P(g)) off the deepest root: {rest}")
        print(f"      base {b:+d}: (L, log2(odd part)/L) for the best word: {gap}")
    iso_all = all(r["sl"].count(r["sl"][0]) == 1 for r in recs if r["L"] >= 12)
    check("A1 observed: for L >= 12 the deepest root of every near-record word is alone at its depth (so it lies in Q_2)", iso_all)
    check("A1 v_2(P(g)) minus the cluster's share is at most v_2(P(1)) - (cluster size), on every near-record word",
          all(r["n"] - sum(r["cl"]) <= vp(r["s"]) - len(r["cl"]) for r in recs),
          f"largest value off the deepest root alone: {max(r['n'] - r['sl'][0] for r in recs)}")
    full = sorted({(r["b"], r["L"], r["n"]) for r in recs if abs(peval(r["c"], r["b"])) == 1 << r["n"]})
    check("A1 powers of two among the near-record words: 4, 256 (base 3) and 64 (base -3) only",
          full == [(-3, 5, 6), (3, 6, 8)] or full == [(-3, 5, 6), (3, 2, 2), (3, 6, 8)], str(full))


def run_a2(wide, ctrl):
    feats = (("v_2(P(1))", lambda r: vp(r["s"])),
             ("cluster size", lambda r: len(r["cl"])),
             ("P(-1) = 0", lambda r: 1.0 if r["pm"] == 0 else 0.0),
             ("v_2(P'(g))", lambda r: min(r["vc1"], 12)),
             ("roots in the residue disc", lambda r: len(r["pos"])))
    worst = 0.0
    sizes = []
    for b in (3, -3):
        rr = [r for r in wide if r["b"] == b]
        cc = [r for r in ctrl if r["b"] == b]
        sizes.append((len(rr), len(cc)))
        for name, f in feats:
            m1, s1 = mean_se([f(r) for r in rr])
            m0, s0 = mean_se([f(r) for r in cc])
            if s1 == 0 and s0 == 0:
                z = 0.0 if m1 == m0 else float("inf")
            else:
                z = (m1 - m0) / math.sqrt(s1 * s1 + s0 * s0)
            worst = max(worst, abs(z))
            print(f"      base {b:+d} {name:26s} near-record {m1:.3f} +- {s1:.3f}   control {m0:.3f} +- {s0:.3f}   z = {z:+.2f}")
    check(f"A2 small-scale anatomy, words within 2 of the best against control words with 2^6 | P(g), by base (sizes {sizes}):"
          " all ten means within 3.3 standard errors (1% level for ten comparisons)", worst < 3.3, f"largest |z| = {worst:.2f}")


def inv_mod_2k(a, K):
    return pow(a, -1, 1 << K)


def root_near(tc, r, K):
    """The root of Q(w) = sum tc[i] w^i on the length-1 segment starting at index r, modulo 2^K."""
    M = 1 << (K + 96)
    v0, v1 = vp(tc[r]), vp(tc[r + 1])
    lam = v0 - v1
    w = (-(tc[r] >> v0) * inv_mod_2k(tc[r + 1] >> v1, K + 96) << lam) % M
    for _ in range(60):
        q = peval(tc, w) % M
        if q == 0:
            break
        dq = peval([i * x for i, x in enumerate(tc)][1:], w) % M
        vd = vp(dq)
        if vp(q) < vd:
            return None
        step = ((q >> vd) * inv_mod_2k(dq >> vd, K + 96)) % M
        if step % (1 << (K + 8)) == 0:
            break
        w = (w - step) % M
    w %= 1 << K
    return w if peval(tc, w) % (1 << K) == 0 else None


def run_a3(recs, K=160):
    done = skipped = bad = minus_one = 0
    far = 0
    for r in recs:
        if r["L"] < 12:
            continue
        cl = r["cl"]
        simple = all(x.denominator == 1 for x in cl) and len(set(cl)) == len(cl)
        if not simple or not cl:
            skipped += 1
            continue
        tc, sl = r["tc"], r["sl"]
        roots = [root_near(tc, i, K) for i in range(len(cl))]
        if any(w is None for w in roots):
            bad += 1
            continue
        M = 1 << K
        if any(vp(w) != cl[i] for i, w in enumerate(roots)):
            bad += 1
            continue
        pcl = [1]
        for w in roots:                          # P_cl(w) = prod (w - root)
            pcl = [(a - w * b2) % M for a, b2 in zip([0] + pcl, pcl + [0])]
        quo = [0] * (len(tc) - len(roots))
        rem = [x % M for x in tc]
        for i in range(len(quo) - 1, -1, -1):
            quo[i] = rem[i + len(roots)]
            for j, y in enumerate(pcl):
                rem[i + j] = (rem[i + j] - quo[i] * y) % M
        if any(x % (1 << (K - 40)) for x in rem[:len(roots)]):
            bad += 1
            continue
        done += 1
        vr = vp(quo[0]) if quo[0] else K
        if vr != r["n"] - sum(cl) or vr > vp(r["s"]) - len(cl):
            far += 1
        if r["b"] == 3 and r["pm"] == 0:
            minus_one += any((w + 4) % M == 0 for w in roots)
        r["roots"] = roots
    check(f"A3 P = P_cl R modulo 2^{K} for {done} near-record words with simple rational cluster roots"
          f" ({skipped} others have a repeated or fractional slope and are not factored here)", bad == 0 and done > 0,
          f"failures {bad}")
    check("A3 v_2(R(g)) = v_2(P(g)) - v_2(P_cl(g)) and it is at most v_2(P(1)) - deg P_cl", far == 0, f"violations {far}")
    n_m1 = sum(1 for r in recs if r["L"] >= 12 and r["b"] == 3 and r["pm"] == 0 and "roots" in r)
    check("A3 base 3: whenever P(-1) = 0 the cluster contains the exact root -1 (w = -4)", minus_one == n_m1 and n_m1 > 0,
          f"{minus_one} of {n_m1}")


def lam1(alpha, K):
    """log2 of the shortest nonzero vector of {(a, b): a = b alpha mod 2^K}."""
    u, v = (1 << K, 0), (alpha % (1 << K), 1)
    nu, nv = u[0] ** 2 + u[1] ** 2, v[0] ** 2 + v[1] ** 2
    while True:
        if nv < nu:
            u, v, nu, nv = v, u, nv, nu
        dot = u[0] * v[0] + u[1] * v[1]
        m = (2 * dot + nu) // (2 * nu)
        if m == 0:
            return 0.5 * math.log2(nu)
        v = (v[0] - m * u[0], v[1] - m * u[1])
        nv = v[0] ** 2 + v[1] ** 2


def run_a4(recs, seed=2270):
    rng = random.Random(seed)
    newton_bad = 0
    g_rec, g_rnd = [], []
    used = 0
    for r in recs:
        if "roots" not in r:
            continue
        used += 1
        g, tc, sl = r["b"], r["tc"], r["sl"]
        w = r["roots"][0]
        top = int(sl[0])
        second = sl[1] if len(sl) > 1 else Fraction(0)
        # Newton step from g: the rational number -Q(0)/Q'(0)
        step = Fraction(-tc[0], tc[1])
        diff = (step.numerator - w * step.denominator) % (1 << 150)
        agree = vp(diff) if diff else 150
        if agree - vp(step.denominator) < min(2 * top - second, 150 - vp(step.denominator) - 2):
            newton_bad += 1
        alpha = g + w
        for extra in (40, 64, 88):
            K = 2 * top + extra
            if K > 150:
                continue
            g_rec.append(K / 2 - lam1(alpha, K))
            fake = g + ((rng.getrandbits(K) | 1) << top)
            g_rnd.append(K / 2 - lam1(fake, K))
    check(f"A4 the Newton step g - P(g)/P'(g) agrees with the deep root to depth 2 v_top - v_second ({used} words)",
          newton_bad == 0, f"violations {newton_bad}")
    m1, s1 = mean_se(g_rec)
    m0, s0 = mean_se(g_rnd)
    z = (m1 - m0) / math.sqrt(s1 * s1 + s0 * s0)
    print(f"      K/2 - log2(lambda_1) at K = 2 v_top + 40, 64, 88: deep roots {m1:.3f} +- {s1:.3f} ({len(g_rec)} values),"
          f" random units at the same depth {m0:.3f} +- {s0:.3f}, z = {z:+.2f}; largest {max(g_rec):.2f} vs {max(g_rnd):.2f}")
    check("A4 beyond depth 2 v_top the deep root has no better rational approximations than a random 2-adic unit"
          " (means within 3 standard errors)", abs(z) < 3.0, f"z = {z:+.2f}")


def main():
    t0 = time.time()
    LMAX = 38
    run_b1()
    run_b2()
    run_b3()
    run_b4()
    run_b5()
    run_b6()
    recs, wide, best = collect(LMAX)
    run_a1(recs, best, LMAX)
    run_a2(wide, controls(LMAX))
    run_a3(recs)
    run_a4(recs)
    print(f"total_errors={ERRORS}  elapsed={time.time() - t0:.1f}s")
    return 1 if ERRORS else 0


if __name__ == "__main__":
    sys.exit(main())
