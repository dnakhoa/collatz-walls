#!/usr/bin/env python3
"""
Stage 245: the uniformizer fibration.  Collatz as the fibre t = 2 of a family of maps on Z[t]/(P).

CORE_AXES: on R_P = Z[t]/(P), P monic, P(0) = +-2, the map S_P^c is x -> x/t (x even) or
  ((1+t)x + c)/t (x odd); Collatz is P = t - 2, c = 1.  A word w of shape (a, b) has the fixed point
  c N_w(t) / D(t), D = t^b - (1+t)^a.  Positivity is D(2) > 0 (the point t = 2 lies outside the curve
  |t|^b = |1+t|^a).  All-prime integrality is D | c N_w in R_P, with c = 1; no size estimate is used.
KILL_GATE_1_STAGE: (a) the transport lemma (D | c N_w in R_P  <=>  D(2) | c N_w(2), for every
  P = (t-2) + t k D) must reproduce, word by word, the integer cycles of 3x+1, 3x-1 and 3x+5 and no
  others: one mismatch kills the stage.  (b) As a way round wall W3 the route is dead if no hyperbolic
  fibre of degree <= 4 carries a shape with D | (t - 2) and |Norm D| > 1.

Usage:  python3 stage245_uniformizer_fibration_lab.py        (all four parts, about a minute)
"""
import itertools
import math
import sys
from fractions import Fraction

import numpy as np

CHECKS = 0
ERRORS = 0


def check(cond, what):
    global CHECKS, ERRORS
    CHECKS += 1
    if not cond:
        ERRORS += 1
        print("  FAIL:", what, flush=True)


# ---------- polynomials (lists of ints, low degree first) ----------
def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def ppow(a, n):
    out = [1]
    for _ in range(n):
        out = pmul(out, a)
    return out


def peval(a, x):
    v = 0
    for c in reversed(a):
        v = v * x + c
    return v


def pmod(a, P):
    """a mod P for monic P; result has length deg P."""
    d = len(P) - 1
    a = list(a) + [0] * max(0, d - len(a))
    for i in range(len(a) - 1, d - 1, -1):
        q = a[i]
        if q:
            for j in range(d + 1):
                a[i - d + j] -= q * P[j]
    return a[:d]


def D_poly(a, b):
    return padd(([0] * b) + [1], [-x for x in ppow([1, 1], a)])


def N_poly(w):
    ones = [i for i, bit in enumerate(w) if bit]
    a = len(ones)
    out = [0]
    for i, s in enumerate(ones):
        out = padd(out, pmul(ppow([1, 1], a - 1 - i), ([0] * s) + [1]))
    return out


# ---------- the ring R_P and the map ----------
class Ring:
    def __init__(self, P):
        assert P[-1] == 1 and abs(P[0]) == 2
        self.P = P
        self.d = len(P) - 1
        self.g = P[1:]  # P = t g + P(0)

    def red(self, a):
        return pmod(a, self.P)

    def div_t(self, x):
        q = -x[0] // self.P[0]
        assert -q * self.P[0] == x[0]
        return [(x[i + 1] if i + 1 < self.d else 0) + q * self.g[i] for i in range(self.d)]

    def step(self, x, c):
        if x[0] % 2 == 0:
            return self.div_t(x), 0
        y = self.red(padd(pmul([1, 1], x), [c]))
        return self.div_t(y), 1

    def mulmat(self, e):
        cols = [self.red(pmul(e, ([0] * j) + [1])) for j in range(self.d)]
        return [[cols[j][i] for j in range(self.d)] for i in range(self.d)]


def inverse(M):
    n = len(M)
    A = [[Fraction(v) for v in row] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    det = Fraction(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return None, 0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        det *= A[col][col]
        inv = 1 / A[col][col]
        A[col] = [v * inv for v in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [v - f * u for v, u in zip(A[r], A[col])]
    return [row[n:] for row in A], det


def matvec(M, v):
    return [sum(m * x for m, x in zip(row, v)) for row in M]


# ---------- Part A: fibres where the conjecture's analogue is a theorem ----------
def part_a():
    print("Part A. Fibres with a proof (every orbit enters a bounded set).")
    out = {}
    for name, P, bound in (("t^2+2t+2 (t = -1+i)", [2, 2, 1], None), ("t^2+t+2 (t = (-1+sqrt(-7))/2)", [2, 1, 1], 2 / (math.sqrt(2) - 1))):
        R = Ring(P)
        root = np.roots(P[::-1])[0]
        for c in (1, -1, 5):
            cycles = set()
            worst = 0.0
            for u in range(-25, 26):
                for v in range(-25, 26):
                    x = [u, v]
                    seen = {}
                    for n in range(4000):
                        key = tuple(x)
                        if key in seen:
                            break
                        seen[key] = n
                        x, _ = R.step(x, c)
                    else:
                        check(False, f"{name} c={c}: orbit of {u},{v} did not close")
                        continue
                    start = seen[tuple(x)]
                    cyc = [k for k, n in seen.items() if n >= start]
                    cycles.add(min(cyc))
                    worst = max(worst, max(abs(k[0] + k[1] * root) for k in cyc))
            if bound is not None:
                check(worst <= abs(c) * (bound + 2) + 1e-9, f"{name} c={c}: cycle outside the proved disc")
            out[(name, c)] = (len(cycles), worst)
            print(f"  {name:32s} c={c:+d}: 2601 starts, all periodic, {len(cycles)} cycles, largest |x| on a cycle {worst:.3f}")
    # contrast: t = sqrt(2), multiplier 1 + sqrt(2); the real place expands on average
    # (predicted rate with fair parities: log(1 + sqrt 2)/2 - log(2)/2 = +0.0941 per step)
    R = Ring([-2, 0, 1])
    x = [3 ** 40, 5 ** 30]
    s2 = math.sqrt(2)
    v0 = abs(x[0] + x[1] * s2)
    for _ in range(300):
        x, _ = R.step(x, 1)
    rate = (math.log(abs(x[0] + x[1] * s2)) - math.log(v0)) / 300
    print(f"  contrast t^2-2 (t = sqrt 2): mean log growth per step at the real place {rate:+.4f} (predicted +0.0941)")
    check(abs(rate - 0.0941) < 0.03, "sqrt(2) fibre growth rate off the prediction")
    return out


# ---------- Part B: the transport lemma, word by word, on 3x+1 and its siblings ----------
def part_b(bmax=10):
    print(f"Part B. Transport lemma on every word of length <= {bmax}, c in (+1, -1, +5), two deformations.")
    found = {1: set(), -1: set(), 5: set()}
    words = 0
    for b in range(1, bmax + 1):
        for a in range(1, b):
            D = D_poly(a, b)
            D2 = peval(D, 2)
            for k in ([1], [1, 1]):
                P = padd([-2, 1], pmul([0] + k, D))
                R = Ring(P)
                MD = R.mulmat(R.red(D))
                inv, det = inverse(MD)
                check(inv is not None and abs(det) == abs(D2), f"Norm D != D(2) at {(a, b, k)}")
                _, det_t = inverse(R.mulmat([0, 1]))
                check(abs(det_t) == 2, f"Norm t != 2 at {(a, b, k)}")
                for pos in itertools.combinations(range(b), a):
                    w = [0] * b
                    for p in pos:
                        w[p] = 1
                    N = N_poly(w)
                    N2 = peval(N, 2)
                    for c in (1, -1, 5):
                        words += 1
                        y = matvec(inv, R.red([c * v for v in N]))
                        integral = all(v.denominator == 1 for v in y)
                        truth = (c * N2) % abs(D2) == 0
                        check(integral == truth, f"transport mismatch at {(a, b, k, w, c)}")
                        if integral:
                            x = [int(v) for v in y]
                            par = []
                            for _ in range(b):
                                x, bit = R.step(x, c)
                                par.append(bit)
                            check(par == w and x == [int(v) for v in y], f"lifted cycle does not close at {(a, b, k, w, c)}")
                            found[c].add(c * N2 // D2)
    print(f"  {words} (word, c, deformation) cases")
    for c in (1, -1, 5):
        vals = sorted(found[c])
        print(f"  c={c:+d}: integer cycle points seen at t = 2: {vals}")
    def orbit_points(c, bmax):
        pts = set()
        for x0 in range(-400, 401):
            x, seen = x0, []
            for _ in range(200):
                if x in seen:
                    cyc = seen[seen.index(x):]
                    if len(cyc) <= bmax and 0 < sum(v % 2 for v in cyc) < len(cyc):
                        pts.update(cyc)
                    break
                seen.append(x)
                x = x // 2 if x % 2 == 0 else (3 * x + c) // 2
        return pts
    for c in (1, -1, 5):
        direct = orbit_points(c, bmax)
        check(direct <= found[c], f"c={c}: a cycle found by iteration is missing: {sorted(direct - found[c])}")
        check(all(abs(v) > 400 or v in direct for v in found[c]), f"c={c}: transport reports a point that is not on a cycle")
    return found


# ---------- Part C: the conserved charge ----------
def part_c():
    print("Part C. Charge: product over the places of |1 - mu(rho)|, mu = (1+t)^a / t^b, against |1 - 3^a/2^b|.")
    worst = 0.0
    for (a, b) in ((1, 2), (2, 4), (3, 5), (5, 8), (7, 11), (7, 12), (10, 16)):
        D = D_poly(a, b)
        P = padd([-2, 1], pmul([0, 1], D))
        roots = np.roots(np.array(P[::-1], dtype=float))
        lhs = sum(math.log(abs(1 - (1 + r) ** a / r ** b)) for r in roots)
        rhs = math.log(abs(1 - 3.0 ** a / 2.0 ** b))
        worst = max(worst, abs(lhs - rhs))
        res = sum(1 for r in roots if abs(b * math.log(abs(r)) - a * math.log(abs(1 + r))) < 1.0)
        print(f"  shape {(a, b)}: {len(roots)} places, log-charge {lhs:+.6f} vs {rhs:+.6f}; {res} places within 1 of the curve |t|^b = |1+t|^a")
    check(worst < 1e-5, f"charge law off by {worst}")


# ---------- Part D: can a hyperbolic fibre carry a shape? ----------
def part_d(coef=8, bmax=40):
    print(f"Part D. Hyperbolic fibres of degree 2..4, coefficients in [-{coef}, {coef}], shapes b <= {bmax}.")
    tame = hyper = 0
    hits = []
    examples = []
    for deg in (2, 3, 4):
        for mid in itertools.product(range(-coef, coef + 1), repeat=deg - 1):
            for p0 in (2, -2):
                P = [p0] + list(mid) + [1]
                roots = np.roots(np.array(P[::-1], dtype=float))
                if min(abs(roots[i] - roots[j]) for i in range(deg) for j in range(i)) < 1e-7:
                    continue
                kinds = []
                for r in roots:
                    m, m1 = abs(r), abs(1 + r)
                    if m > 1 + 1e-9 and m1 < m - 1e-9:
                        kinds.append("T")
                    elif m < 1 - 1e-9 and m1 > m + 1e-9:
                        kinds.append("E")
                    else:
                        kinds.append("x")
                if "x" in kinds:
                    continue
                hyper += 1
                if "E" not in kinds:
                    tame += 1
                    examples.append(P)
                P2 = abs(peval(P, 2))
                R = None
                for b in range(2, bmax + 1):
                    for a in range(1, b):
                        logn = sum(math.log(abs(r ** b - (1 + r) ** a) + 1e-300) for r in roots)
                        if logn > math.log(P2 + 0.5) + 1e-6:
                            continue
                        R = R or Ring(P)
                        inv, det = inverse(R.mulmat(R.red(D_poly(a, b))))
                        if inv is None:
                            continue
                        y = matvec(inv, R.red([-2, 1]))
                        if all(v.denominator == 1 for v in y):
                            hits.append((P, a, b, int(abs(det))))
    big = [h for h in hits if h[3] > 1]
    print(f"  hyperbolic fibres: {hyper}, of which uniformly contracting at every place: {tame}")
    print(f"  uniformly contracting examples: {examples[:8]}")
    print(f"  (fibre, shape) pairs with D | (t - 2): {len(hits)}; with |Norm D| > 1: {len(big)}")
    for h in sorted(big, key=lambda h: (h[2], h[1]))[:12]:
        print(f"    P = {h[0]}, shape {(h[1], h[2])}, Norm D = {h[3]}, D(2) = {2 ** h[2] - 3 ** h[1]}")
    print(f"  largest b among those with |Norm D| > 1: {max((h[2] for h in big), default=None)}")
    return hyper, tame, hits


if __name__ == "__main__":
    part_a()
    found = part_b()
    part_c()
    part_d()
    print(f"checks={CHECKS} total_errors={ERRORS}")
    sys.exit(1 if ERRORS else 0)
