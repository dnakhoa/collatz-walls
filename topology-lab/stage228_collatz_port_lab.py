#!/usr/bin/env python3
"""Stage 228 lab: the second zero and the scale lemma, ported to Collatz.

Neither the Collatz conjecture nor Erdos's ternary conjecture is proved here.

Checks (pure Python, exact integer / rational arithmetic):
  F1a  The 2-adic solenoid Sol_2, the kernel {0, tau+, tau-} of tripling, words.
  F1b  Vacuum classes: the map is linear on them; the 3-part decays; T(-1/3) = 0.
  F1c  Census of rational cycles (period <= 14): denominators, vacua, integer cycles.
  F1d  Negation = bit complement conjugates 3x+1 and 3x-1 and preserves the structure.
  F1e  Siblings as sectors: 3x+5 and 5x+1.
  F1f  The lifted map on Sol_2 and its periodic points off the 2-adic fibre.
  F1g  The lock where tripling makes no carry (no two adjacent ones): exclusion,
       vacua, depth bound, and the census of powers of 3.
  F2a  The cycle polynomial W_v(t): degree, leading coefficient, values at 0, -1, 1.
  F2b  Newton polygon of W_v at t = 2 in C_p for the real cycles.
  F2c  The probes 0, 1, -1 and the root-of-unity probe omega(2): what they see.
  F2d  Residues of W_v(2) modulo primes dividing 2^b - 3^a.
"""
import math
import sys
import time

from fractions import Fraction as Fr

from stage226_root_clustering_lab import peval, slopes_of, taylor, vp
from stage227_cluster_factor_lab import cyclo_norm, phi, probe

ERRORS = 0


def check(name, ok, extra=""):
    global ERRORS
    print(("PASS  " if ok else "FAIL  ") + name + (("   " + extra) if extra else ""))
    if not ok:
        ERRORS += 1


# ------------------------------------------------------------------ maps
def par(y):
    """Parity of a rational with odd denominator, as a 2-adic integer."""
    return y.numerator & 1


def T(x, mult=3, add=1):
    return x / 2 if par(x) == 0 else (mult * x + add) / 2


def orbit_cycle(x0, mult=3, add=1, limit=400):
    xs, x = [], Fr(x0)
    for _ in range(limit):
        xs.append(x)
        x = T(x, mult, add)
        if x == xs[0]:
            return xs
    return None


def odd_positions(v):
    return [i for i, bit in enumerate(v) if bit]


def w_value(v, mult=3):
    s = odd_positions(v)
    a = len(s)
    return sum(mult ** (a - 1 - j) * 2 ** sj for j, sj in enumerate(s))


# ------------------------------------------------------------------ Sol_2 on rational points
def norm(P):
    xi, y = P
    k = math.floor(xi)
    return (xi - k, y + k)


def add(P, Q):
    return norm((P[0] + Q[0], P[1] + Q[1]))


def times(k, P):
    return norm((k * P[0], k * P[1]))


def half(P):
    xi, y = P
    return (xi / 2, y / 2) if par(y) == 0 else ((xi + 1) / 2, (y - 1) / 2)


def That(P, mult=3, c=1):
    """The piecewise affine map of Sol_2 chosen by the digit at position 0."""
    if par(P[1]) == 0:
        return half(P)
    return half(norm((mult * P[0], mult * P[1] + c)))


ZERO = (Fr(0), Fr(0))
TAU_P = (Fr(1, 3), Fr(-1, 3))
TAU_M = (Fr(2, 3), Fr(-2, 3))


def run_f1a():
    check("F1a 3 tau+ = 3 tau- = 0, tau+ + tau- = 0, 2 tau+ = tau-, and halving inverts doubling",
          times(3, TAU_P) == ZERO and times(3, TAU_M) == ZERO and add(TAU_P, TAU_M) == ZERO
          and times(2, TAU_P) == TAU_M and half(times(2, TAU_P)) == TAU_P)
    K = 40
    left = [((-Fr(1, 3) * 1).numerator * pow(3, -1, 1 << K) % (1 << K) >> k) & 1 for k in range(K)]
    x, right = Fr(1, 3), []
    for _ in range(K):
        x *= 2
        right.append(int(x >= 1))
        x -= int(x >= 1)
    check("F1a tau+ is the word ...10101.01010...: ones exactly at the even positions",
          left == [1 - (k & 1) for k in range(K)] and right == [k & 1 for k in range(K)])
    ker = []
    for q in range(1, 46, 2):
        for a in range(q):
            if math.gcd(a, q) == 1 or (a == 0 and q == 1):
                P = norm((Fr(a, q), Fr(-a, q)))
                if times(3, P) == ZERO:
                    ker.append(P)
    check("F1a among torsion points of order <= 45 the kernel of tripling is {0, tau+, tau-}",
          sorted(ker) == sorted([ZERO, TAU_P, TAU_M]))
    ker5 = [a for a in range(5) if times(5, norm((Fr(a, 5), Fr(-a, 5)))) == ZERO]
    check("F1a the kernel of multiplication by 5 is the 5 torsion points of order dividing 5", ker5 == [0, 1, 2, 3, 4])


def vac(x):
    """Vacuum class of a rational 2-adic integer: -x modulo 1 (its periodic left tail)."""
    y = -x
    return y - math.floor(y)


def halve_class(f):
    q = f.denominator
    return Fr(f.numerator * pow(2, -1, q) % q, q) if q > 1 else Fr(0)


def run_f1b():
    bad = cases = 0
    for mult, c in ((3, 1), (3, -1), (3, 5), (5, 1)):
        for q in range(1, 46, 2):
            for N in range(-60, 61):
                x = Fr(N, q)
                want = halve_class(vac(x) * (mult if par(x) else 1) % 1)
                cases += 1
                if vac(T(x, mult, c)) != want:
                    bad += 1
    check(f"F1b the vacuum class of T(x) is (3 or 1) times that of x, divided by 2: {cases} cases over 3x+1, 3x-1, 3x+5, 5x+1",
          bad == 0, f"violations {bad}")
    bad = cases = 0
    for k in range(1, 6):
        for N in range(-40, 41):
            if N % 3 == 0:
                continue
            for q in (1, 5, 7):
                x, odd_steps, k3 = Fr(N, 3 ** k * q), 0, k
                for _ in range(400):
                    if vp(x.denominator, 3) == 0:
                        break
                    if par(x):
                        odd_steps += 1
                        if vp(T(x).denominator, 3) != vp(x.denominator, 3) - 1:
                            bad += 1
                    elif vp(T(x).denominator, 3) != vp(x.denominator, 3):
                        bad += 1
                    x = T(x)
                cases += 1
                if odd_steps != k:
                    bad += 1
    check(f"F1b a point with 3^k in its denominator loses one factor 3 at each odd step and none at an even step ({cases} points)",
          bad == 0, f"violations {bad}")
    check("F1b T(-1/3) = 0 and T(1/3) = 1: the second zeros are preimages of the integers",
          T(Fr(-1, 3)) == 0 and T(Fr(1, 3)) == 1)


def necklaces(b):
    seen = set()
    for m in range(1, 1 << b):
        v = tuple((m >> k) & 1 for k in range(b))
        rots = [v[i:] + v[:i] for i in range(b)]
        if min(rots) in seen:
            continue
        if any(rots[i] == v for i in range(1, b)):
            continue                                  # not primitive
        seen.add(min(rots))
        yield next(r for r in rots if r[0] == 1)


def run_f1c(BMAX=14):
    bad = count = 0
    orders = set()
    integer_cycles = set()
    three = 0
    for b in range(1, BMAX + 1):
        for v in necklaces(b):
            a = sum(v)
            D = 2 ** b - 3 ** a
            x0 = Fr(w_value(v), D)
            count += 1
            x, itin = x0, []
            for _ in range(b):
                itin.append(par(x))
                x = T(x)
            if x != x0 or tuple(itin) != v:
                bad += 1
            q = x0.denominator
            if D % q or math.gcd(q, 6) != 1 or vac(x0).denominator != q:
                bad += 1
            if q % 3 == 0:
                three += 1
            orders.add(q)
            if q == 1:
                integer_cycles.add(min(orbit_cycle(x0), key=abs))
    check(f"F1c all {count} primitive parity necklaces of period <= {BMAX}: x = W/D is a cycle with that itinerary,"
          " its denominator divides D and is prime to 6, and equals the order of its vacuum", bad == 0, f"violations {bad}")
    check("F1c no cycle has a vacuum of order divisible by 3: tau+ and tau- are never the left tail of a cycle", three == 0)
    check("F1c integer cycles found: those through 1, -1, -5, -17 only",
          {int(x) for x in integer_cycles} == {1, -1, -5, -17}, str(sorted(int(x) for x in integer_cycles)))
    print(f"      distinct vacuum orders among these cycles: {len(orders)}; smallest beyond 1: {sorted(orders)[1:8]}")


def bits(P, K):
    """Digits of a rational point at positions K-1 .. 0 (2-adic part) and -1 .. -K (real part)."""
    xi, y = P
    left = [(y.numerator * pow(y.denominator, -1, 1 << K) % (1 << K) >> k) & 1 for k in range(K)]
    right, x = [], xi
    for _ in range(K):
        x *= 2
        right.append(int(x >= 1))
        x -= int(x >= 1)
    return left, right


def run_f1d():
    bad = cases = 0
    for q in range(1, 46, 2):
        for N in range(-60, 61):
            x = Fr(N, q)
            cases += 1
            if -T(-x, 3, 1) != T(x, 3, -1):
                bad += 1
    check(f"F1d -T_(3x+1)(-x) = T_(3x-1)(x) on {cases} rational 2-adic integers", bad == 0)
    bad = cases = 0
    for q in (3, 5, 7, 9, 11, 15, 23):
        for a in range(1, q):
            for N in (-7, -2, 0, 1, 6, 19):
                P = (Fr(a, q), Fr(N, 5))
                l0, r0 = bits(P, 32)
                l1, r1 = bits(norm((-P[0], -P[1])), 32)
                cases += 1
                if [1 - d for d in l0] != l1 or [1 - d for d in r0] != r1:
                    bad += 1
    check(f"F1d the two-sided word of -u is the bit complement of the word of u ({cases} points with a non-dyadic real part)",
          bad == 0, f"violations {bad}")
    neg = lambda P: norm((-P[0], -P[1]))
    check("F1d negation fixes 0, swaps tau+ and tau-, and maps the cycles of 3x+1 through -1, -5, -17 to the cycles of 3x-1 through 1, 5, 17",
          neg(TAU_P) == TAU_M and neg(ZERO) == ZERO
          and all(orbit_cycle(-n, 3, 1) is not None and orbit_cycle(n, 3, -1) is not None
                  and [-x for x in orbit_cycle(-n, 3, 1)] == orbit_cycle(n, 3, -1) for n in (1, 5, 17)))


def run_f1e():
    rows, ok = [], True
    for start in (1, 19, 23, 187, 347):
        cyc = orbit_cycle(start, 3, 5)
        v = tuple(par(x) for x in cyc)
        a, b = sum(v), len(v)
        D = 2 ** b - 3 ** a
        x0 = Fr(start, 5)
        ok &= orbit_cycle(x0, 3, 1) == [x / 5 for x in cyc] and D * start == 5 * w_value(v)
        ok &= vac(x0).denominator == 5
        rows.append((start, a, b, D))
    check("F1e 3x+5 on integers prime to 5 is 3x+1 on the sector with a vacuum of order 5: cycles through 1, 19, 23, 187, 347",
          ok, "(start, a, b, D) = " + str(rows))
    check("F1e the cycles through 187 and 347 have (a, b) = (17, 27) and D = 5 * 1015513",
          rows[3][1:] == (17, 27, 5 * 1015513) and rows[4][1:] == (17, 27, 5 * 1015513))
    rows, ok = [], True
    for start in (1, 13, 17):
        cyc = orbit_cycle(start, 5, 1)
        v = tuple(par(x) for x in cyc)
        a, b = sum(v), len(v)
        D = 2 ** b - 5 ** a
        ok &= D * start == w_value(v, 5)
        rows.append((start, a, b, D))
    check("F1e 5x+1: cycles through 1, 13, 17 satisfy (2^b - 5^a) x = W", ok, "(start, a, b, D) = " + str(rows))


def off_fibre(v, D):
    """Periodic points (j/|D|, .) of the lifted map with itinerary v and j != 0 (integer recursion)."""
    aD, sols = abs(D), []
    for j0 in range(2, aD, 2):
        j, ok = j0, True
        for bit in v:
            if j & 1:
                ok = False
                break
            if bit:
                j = 3 * j // 2
                if j >= aD:
                    j -= aD
            else:
                j //= 2
        if ok and j == j0:
            sols.append(j0)
    return sols


def run_f1f(BMAX=9, BBRUTE=6):
    bad = cases = 0
    for q in range(1, 30, 2):
        for N in range(-40, 41):
            x = Fr(N, q)
            cases += 1
            if That((Fr(0), x)) != (Fr(0), T(x)):
                bad += 1
            fl = math.floor(x)
            real = x / 2 if fl % 2 == 0 else (3 * x + 1) / 2
            img = That((x - fl, Fr(fl)))
            if img[0] + img[1] != real:
                bad += 1
    check(f"F1f the lifted map is T on the 2-adic fibre and floor-parity Collatz on the real line ({cases} points each)",
          bad == 0, f"violations {bad}")
    # brute force against the integer recursion
    mism = 0
    for b in range(1, BBRUTE + 1):
        for m in range(1, 1 << b):
            v = tuple((m >> k) & 1 for k in range(b))
            a = sum(v)
            D = 2 ** b - 3 ** a
            sols = []
            for j in range(1, abs(D)):
                xi = Fr(j, abs(D))
                # the real sum of a periodic point with itinerary v is the rational cycle point of v
                x0 = cycle_point(v)
                P = (xi, x0 - xi)
                Q, ok = P, True
                for bit in v:
                    if par(Q[1]) != bit:
                        ok = False
                        break
                    Q = That(Q)
                if ok and Q == P:
                    sols.append(j)
            if sols != off_fibre(v, D):
                mism += 1
    check(f"F1f periodic points off the fibre: integer recursion agrees with brute force for every itinerary of length <= {BBRUTE}",
          mism == 0, f"mismatches {mism}")
    pos = negc = 0
    found = []
    for b in range(1, BMAX + 1):
        for m in range(1, 1 << b):
            v = tuple((m >> k) & 1 for k in range(b))
            D = 2 ** b - 3 ** sum(v)
            sols = off_fibre(v, D)
            if D > 0:
                pos += len(sols)
            else:
                negc += len(sols)
                if sols and len(found) < 4:
                    found.append((v, D, sols))
    check(f"F1f for D = 2^b - 3^a > 0 the lifted map has no periodic point off the 2-adic fibre (all itineraries, b <= {BMAX})",
          pos == 0, f"found {pos}")
    print(f"      for D < 0 it has {negc} such points (b <= {BMAX}); first: {found[:2]}")
    return negc


def cycle_point(v):
    """The rational 2-adic cycle point with itinerary v (v may start with 0)."""
    # x_{i+1} = (3^{v_i} x_i + v_i)/2, so 2^b x_b = 3^a x_0 + S with S built step by step
    S = 0
    for i, bit in enumerate(v):
        if bit:
            S = 3 * S + 2 ** i
    return Fr(S, 2 ** len(v) - 3 ** sum(v))


# ------------------------------------------------------------------ F2
def binom_row(m):
    row = [1]
    for k in range(m):
        row.append(row[-1] * (m - k) // (k + 1))
    return row


def w_poly(v, lift=(1, 1)):
    """W_v(t) = sum_j M(t)^(a-1-j) t^(s_j) with the multiplier M(t) = lift (default t + 1)."""
    s = odd_positions(v)
    a = len(s)
    out = [0] * (max(s) + (len(lift) - 1) * (a - 1) + 1)
    pw = [1]
    pows = [pw]
    for _ in range(a - 1):
        nxt = [0] * (len(pw) + len(lift) - 1)
        for i, x in enumerate(pw):
            for j, y in enumerate(lift):
                nxt[i + j] += x * y
        pw = nxt
        pows.append(pw)
    for j, sj in enumerate(s):
        for i, x in enumerate(pows[a - 1 - j]):
            out[sj + i] += x
    while out[-1] == 0:
        out.pop()
    return out


def run_f2a(BMAX=12):
    bad = cases = 0
    for b in range(1, BMAX + 1):
        for m in range(1 << (b - 1)):
            v = (1,) + tuple((m >> k) & 1 for k in range(b - 1))
            s = odd_positions(v)
            a = len(s)
            W = w_poly(v)
            run = 1
            while run < a and s[a - 1 - run] == s[a - 1] - run:
                run += 1
            cases += 1
            if (len(W) - 1 != s[-1] or W[-1] != run or peval(W, 0) != 1 or peval(W, -1) != (-1) ** s[-1]
                    or peval(W, 1) != 2 ** a - 1 or peval(W, 2) != w_value(v)):
                bad += 1
    check(f"F2a W_v(t): degree s_last, leading coefficient = length of the last run of odd steps, W(0) = 1,"
          f" W(-1) = (-1)^s_last, W(1) = 2^a - 1, W(2) = the cycle numerator ({cases} itineraries)", bad == 0, f"violations {bad}")
    bad = 0
    for start, lift in ((13, (3, 1)), (13, (1, 2)), (13, (1, 0, 1)), (17, (3, 1)), (17, (1, 0, 1))):
        cyc = orbit_cycle(start, 5, 1)
        v = tuple(par(x) for x in cyc)
        if peval(w_poly(v, lift), 2) != w_value(v, 5):
            bad += 1
    check("F2a for 5x+1 the lifts 5 = t + 3 = 2t + 1 = t^2 + 1 give three different polynomials with the same value at 2", bad == 0)


def prime_factors(n):
    n, out, d = abs(n), [], 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def run_f2b():
    rows, ok = [], True
    cases = (("3x+1", 1, 1, 3), ("3x-1 via -5", -5, 1, 3), ("3x-1 via -17", -17, 1, 3), ("3x+5", 19, 5, 3),
             ("3x+5", 23, 5, 3), ("3x+5", 187, 5, 3), ("3x+5", 347, 5, 3))
    for name, start, c, mult in cases:
        cyc = orbit_cycle(start, mult, c)
        odd_start = next(x for x in cyc if par(x))
        cyc = orbit_cycle(odd_start, mult, c)
        v = tuple(par(x) for x in cyc)
        a, b = sum(v), len(v)
        D = 2 ** b - 3 ** a
        W = w_poly(v)
        ok &= D * odd_start == c * peval(W, 2)
        for p in sorted(set(prime_factors(D))):
            if p < 5:
                continue
            sl = slopes_of(taylor(W, 2), p)
            pos = [x for x in sl if x > 0]
            ok &= sum(sl) == vp(peval(W, 2), p) - vp(W[-1], p)
            rows.append((name, int(odd_start), (a, b), p, vp(D, p), vp(peval(W, 2), p), [str(x) for x in pos]))
    check("F2b real cycles: D x = c W_v(2), and the slopes of W_v(2 + w) in C_p sum to v_p(W_v(2)) - v_p(lead)", ok)
    for r in rows:
        print(f"      {r[0]:13s} x = {r[1]:4d} (a, b) = {r[2]}: p = {r[3]}, v_p(D) = {r[4]}, v_p(W) = {r[5]},"
              f" roots of W_v in the residue disc of 2: {r[6]}")
    need = [r for r in rows if r[3] in (139, 71, 14303)]
    check("F2b 2^27 - 3^17 = 5 * 71 * 14303 (so 1015513 = 71 * 14303 is not prime)", 2 ** 27 - 3 ** 17 == 5 * 71 * 14303)
    check("F2b at p = 139 (cycle of -17) and p = 71, 14303 (cycles of 187, 347) W_v has exactly one root"
          " in the residue disc of 2, at depth 1", len(need) == 5 and all(r[6] == ["1"] for r in need))


def run_f2c(BMAX=12):
    ok = all(vp(2 - t1, p) == 0 for p in (5, 7, 11, 13, 139, 1015513) for t1 in (0, 1, -1))
    check("F2c for p >= 5 the probes 0, 1, -1 are at depth v_p(2 - t) = 0 from 2: the scale lemma is empty there", ok)
    bad = cases = 0
    for b in range(1, BMAX + 1):
        for m in range(1 << (b - 1)):
            v = (1,) + tuple((m >> k) & 1 for k in range(b - 1))
            W = w_poly(v)
            tc = taylor(W, 2)
            cases += 1
            for p, t1 in ((2, 0), (3, -1)):
                sl = slopes_of(tc, p)
                if sum(min(x, 1) for x in sl) > vp(peval(W, t1), p) - vp(W[-1], p):
                    bad += 1
            if math.gcd(peval(W, 2), 6) != 1:
                bad += 1
    check(f"F2c at p = 2 (probe 0) and p = 3 (probe -1) the scale lemma holds and says gcd(W_v(2), 6) = 1 ({cases} itineraries)",
          bad == 0, f"violations {bad}")
    # root-of-unity probe omega(2)
    bad = taut = cases = 0
    growth = {}
    for p in (5, 7, 11, 13, 31):
        e, t, w = probe(2, p)
        M = p ** 14
        logs = []
        for b in range(1, BMAX + 1):
            for m in range(1 << (b - 1)):
                v = (1,) + tuple((m >> k) & 1 for k in range(b - 1))
                W = w_poly(v)
                sl = slopes_of(taylor(W, 2), p)
                pw = peval(W, w) % M
                vw = vp(pw, p) if pw else 14
                cases += 1
                if sum(min(x, t) for x in sl) > vw - vp(W[-1], p):
                    bad += 1
                if (vw > 0) != (peval(W, 2) % p == 0):
                    taut += 1
                if b == BMAX:
                    N = cyclo_norm(W, e)
                    if N:
                        logs.append(math.log(abs(N), p) / sum(v))
        growth[p] = (e, t, round(sum(logs) / len(logs), 3))
    check(f"F2c root-of-unity probe omega(2) in Z_p: probe inequality on {cases} cases, p in (5, 7, 11, 13, 31)", bad == 0,
          f"violations {bad}")
    check("F2c at depth t_p = 1 the probe sees exactly the residue: p | W_v(omega) iff p | W_v(2)", taut == 0)
    print(f"      p: (e, t_p, mean of log_p|Norm W_v(zeta_e)| / a at b = {BMAX}): {growth}")
    wief = [p for p in range(5, 20000) if all(p % q for q in range(2, int(p ** 0.5) + 1)) and pow(2, p - 1, p * p) == 1]
    check("F2c the probe depth t_p = v_p(2^(p-1) - 1) is 1 for every prime 5 <= p < 20000 except 1093 and 3511", wief == [1093, 3511])
    # two-variable probe at p = 139
    p = 139
    e2 = next(k for k in range(1, p) if pow(2, k, p) == 1)
    e3 = next(k for k in range(1, p) if pow(3, k, p) == 1)
    E = e2 * e3 // math.gcd(e2, e3)
    print(f"      two-variable probe at p = 139: ord(2) = {e2}, ord(3) = {e3}, field degree phi({E}) = {phi(E)};"
          f" the norm bound a^phi = 7^{phi(E)} against p = 139 is empty")
    check("F2c for 5x+1 at p = 3 (2 = 5 = -1): 3 | W iff sum_j (-1)^(j + s_j) = 0 mod 3; both real cycles have all gaps odd",
          all(sum((-1) ** (j + s) for j, s in enumerate(odd_positions(tuple(par(x) for x in orbit_cycle(st, 5, 1))))) % 3 == 0
              and all((y - x) % 2 for x, y in zip(odd_positions(tuple(par(x) for x in orbit_cycle(st, 5, 1))),
                                                  odd_positions(tuple(par(x) for x in orbit_cycle(st, 5, 1)))[1:]))
              for st in (13, 17)))


def primitive(v):
    b = len(v)
    return not any(b % d == 0 and v == v[:d] * (b // d) for d in range(1, b))


def run_f2d(BMAX=16):
    tot_h = tot_e = 0.0
    zs = []
    for b in range(4, BMAX + 1):
        by_a = {}
        for m in range(1 << (b - 1)):
            v = (1,) + tuple((m >> k) & 1 for k in range(b - 1))
            if primitive(v):
                by_a.setdefault(sum(v), []).append(w_value(v))
        for a, ws in by_a.items():
            D = 2 ** b - 3 ** a
            ps = [p for p in set(prime_factors(D)) if p >= 5]
            N = len(ws) // a                       # primitive necklaces: a rotations start with an odd step
            if not ps or max(ps) > N or N < 30:
                continue
            p = max(ps)
            hits = sum(1 for w in ws if w % p == 0)
            assert len(ws) % a == 0 and hits % a == 0
            H, E = hits // a, N / p
            tot_h += H
            tot_e += E
            zs.append((H - E) / math.sqrt(E * (1 - 1 / p)))
    mean = sum(zs) / len(zs)
    rms = math.sqrt(sum(z * z for z in zs) / len(zs))
    ztot = (tot_h - tot_e) / math.sqrt(tot_e)
    print(f"      {len(zs)} pairs (a, b), b <= {BMAX}, primitive necklaces, largest prime p | D:"
          f" zeros {int(tot_h)} against {tot_e:.1f} expected (z = {ztot:+.2f}); per-pair z: mean {mean:+.2f}, rms {rms:.2f},"
          f" largest |z| {max(abs(z) for z in zs):.2f}")
    check("F2d residues of W_v(2) modulo p | D over primitive necklaces: the number of zeros is within 3 standard errors of N/p",
          abs(ztot) < 3.0, f"z = {ztot:+.2f}")


# ------------------------------------------------------------------ F1g: the carry-free lock of tripling
def in_lock(P, K=72):
    """No two adjacent ones in the two-sided word of a rational point (checked on 2K digits)."""
    left, right = bits(P, K)
    word = right[::-1] + left                     # positions -K .. K-1
    return not any(x and y for x, y in zip(word, word[1:]))


def run_f1g():
    # torsion of 3-power order
    tors = []
    for k in range(0, 7):
        for a in range(3 ** k):
            if k == 0 or a % 3:
                if in_lock(norm((Fr(a, 3 ** k), Fr(-a, 3 ** k)))):
                    tors.append((a, 3 ** k))
    check("F1g torsion points of order 3^k, k <= 6, with no two adjacent ones: only 0, tau+, tau-",
          tors == [(0, 1), (1, 3), (2, 3)], str(tors))
    # solitons: tails among the three vacua, core of width 10 at positions -5 .. 4
    lo, hi = -5, 5
    words = []
    for lt in (None, 0, 1):                        # ones at positions >= hi of parity lt
        for rt in (None, 0, 1):                    # ones at positions < lo of parity rt
            y = Fr(0)
            if lt is not None:
                k0 = hi if hi % 2 == lt else hi + 1
                y = Fr(-(2 ** k0), 3)              # sum of 2^k over k >= k0, k = k0 mod 2, in Z_2
            xi = Fr(0)
            if rt is not None:
                k1 = lo - 1 if (lo - 1) % 2 == rt else lo - 2
                xi = Fr(4, 3) * Fr(2) ** k1        # sum of 2^k over k <= k1, k = k1 mod 2
            for core in range(1 << (hi - lo)):
                P = norm((xi + Fr(core % (1 << -lo), 1 << -lo), y + (core >> -lo)))
                if in_lock(P):
                    words.append(P)
    exc = other = 0
    for P in words:
        for tau in (TAU_P, TAU_M):
            Q = add(P, tau)
            if in_lock(Q):
                if P in (ZERO, TAU_P, TAU_M):
                    continue
                trip = times(3, P)                 # the real number -2^m is the point (xi, y) with y an integer
                m = -(trip[0] + trip[1])
                if (trip[1].denominator == 1 and m > 0 and 1 in (m.numerator, m.denominator)
                        and (m.numerator * m.denominator) & (m.numerator * m.denominator - 1) == 0):
                    exc += 1
                else:
                    other += 1
    check(f"F1g exclusion on {len(words)} words (tails among the three vacua, core width 10): if c and c + tau have no"
          " adjacent ones then c is in the kernel, or 3c = -2^m (the wall -2^m/3 and the phase slip)", other == 0 and exc > 0,
          f"wall pairs {exc}, other exceptions {other}")
    h = (Fr(0), Fr(-1, 3))
    slip = add(h, TAU_P)
    check("F1g the wall -1/3 (word ...0101|0) and -1/3 + tau+ (the phase slip ...1010.0101...) both lie in the lock,"
          " -1/3 + tau- does not, and 3 times each is -1",
          in_lock(h) and in_lock(slip) and not in_lock(add(h, TAU_M)) and times(3, h) == times(3, slip) == (Fr(0), Fr(-1))
          and slip == (Fr(1, 3), Fr(-2, 3)))
    x, hits, base4 = 1, [], []
    sector = {(sg, a): [] for sg in (1, -1) for a in (0, 1)}
    for n in range(0, 4001):
        if x & (x >> 1) == 0:
            hits.append(n)
        if all((x >> k) & 1 == 0 for k in range(1, x.bit_length(), 2)):
            base4.append(n)
        for sg, a in sector:
            N = sg * x << a
            M = 1 << (N.bit_length() + 24)
            y = (3 * N - 1) * pow(3, -1, M) % M      # 2-adic part of tau+ + N, low digits
            if y & (y >> 1) == 0:
                sector[(sg, a)].append(n)
        x *= 3
    check("F1g 3^n with no two adjacent ones in binary, n <= 4000: n = 0, 2, 4 (1, 9 = 1001, 81 = 1010001)", hits == [0, 2, 4],
          str(hits))
    check("F1g sector tau+ | tau+: tau+ + N has no adjacent ones for N = +-3^n 2^a (a = 0, 1; n <= 4000) only at N = -1, -3, -81",
          sector == {(1, 0): [], (1, 1): [], (-1, 0): [0, 1, 4], (-1, 1): []}, str(sector))
    check("F1g 3^n with base-4 digits in {0,1}, n <= 4000: n = 0, 4 (81 = 1 + 16 + 64; these are holes in tau+)",
          base4 == [0, 4], str(base4))


def main():
    t0 = time.time()
    run_f1a()
    run_f1b()
    run_f1c()
    run_f1d()
    run_f1e()
    run_f1f()
    run_f1g()
    run_f2a()
    run_f2b()
    run_f2c()
    run_f2d()
    print(f"total_errors={ERRORS}  elapsed={time.time() - t0:.1f}s")
    return 1 if ERRORS else 0


if __name__ == "__main__":
    sys.exit(main())
