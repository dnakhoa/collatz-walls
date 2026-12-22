"""Candidate C1 (cyclotomic lift) and C2 (Gersonides bound) test on cycles of x/2, (3x+d)/2.

Parameters fixed before running:
  d in {+-1, +-5, +-7, ..., +-199} with gcd(d,6)=1
  starts: 1 <= x <= 3000 with gcd(x,d)=1 (positive starts; negative d covers 3x-|d| i.e. negative cycles of 3x+|d|)
  step cap 100000, abort orbit if |x| > 10**40
  keep primitive cycles (members coprime to d); dedupe by min element
For each cycle with gcd(n,k)=1: every prime p | M=2^n-3^k with p not dividing 6d also divides c_w.
  s = 3^a 2^b mod p with a n + b k = 1 (so s^k=2, s^n=3 mod p); r = ord_p(s)
  F(x) = sum_m x^{e_m}, e_m = n(k-m) + k p_m ; c_w = F(s) mod p (checked)
  Hypothesis C1 predicts F(zeta_r) = 0 exactly (Phi_r | F mod x^r - 1).
  We record |F(zeta_r)|.
C2 data: log2|M| / log2|d| over primitive cycles.
"""
import math, cmath, signal, sys
import site; sys.path.append(site.getusersitepackages())  # sympy lives in the user site; needed when run with -I
from sympy import factorint, n_order
from math import gcd

def T(x, d):
    return x // 2 if x % 2 == 0 else (3 * x + d) // 2

class TO(Exception):
    pass

def handler(s, f):
    raise TO()

signal.signal(signal.SIGALRM, handler)

def find_cycles(d, X=3000):
    cyc = {}
    for x0 in range(1, X + 1):
        if gcd(x0, d) != 1:
            continue
        seen = {}
        x = x0
        i = 0
        while x not in seen and i < 100000 and abs(x) < 10**40:
            seen[x] = i
            x = T(x, d)
            i += 1
        if x in seen:
            # cycle containing x
            c = [x]
            y = T(x, d)
            while y != x:
                c.append(y)
                y = T(y, d)
            m = min(c, key=abs)
            if gcd(m, d) == 1 and m != 0:
                cyc[m] = c
    return cyc

def word_from(xmin, d, n):
    w = []
    x = xmin
    for _ in range(n):
        w.append(x & 1)
        x = T(x, d)
    return w

rows = []
for D in range(1, 200, 2):
    if D % 3 == 0:
        continue
    for d in (D, -D):
        for m, c in find_cycles(d).items():
            n = len(c)
            w = word_from(m, d, n)
            k = sum(w)
            ps = [i for i, b in enumerate(w) if b]
            cw = sum(3 ** (k - j - 1) * 2 ** ps[j] for j in range(k))
            M = 2 ** n - 3 ** k
            assert m * M == d * cw, (d, m)
            rows.append((d, m, n, k, M, cw, ps))

print("primitive cycles found:", len(rows))
# C2 data
big = sorted(rows, key=lambda r: -math.log2(abs(r[4])) / max(1.0, math.log2(abs(r[0]))))
print("C2: largest log2|M|/log2|d| (d>1 only), top 8: d, xmin, n, k, log2|M|")
cnt = 0
for r in big:
    if abs(r[0]) > 1:
        print("  ", r[0], r[1], r[2], r[3], round(math.log2(abs(r[4])), 1), round(math.log2(abs(r[4])) / math.log2(abs(r[0])), 2))
        cnt += 1
        if cnt >= 8:
            break
print("C2: d=+-1 cycles: ", [(r[0], r[1], r[2], r[4]) for r in rows if abs(r[0]) == 1])

# C1
tested = zero = skipped = 0
examples = []
for d, m, n, k, M, cw, ps in rows:
    if k == 0 or gcd(n, k) != 1 or abs(M) == 1:
        skipped += 1
        continue
    signal.alarm(5)
    try:
        fac = factorint(abs(M))
        signal.alarm(0)
    except TO:
        skipped += 1
        continue
    # a n + b k = 1
    def eg(a, b):
        if b == 0:
            return (1, 0)
        q, r_ = divmod(a, b)
        s_, t_ = eg(b, r_)
        return (t_, s_ - q * t_)
    a, b = eg(n, k)
    assert a * n + b * k == 1
    es = [n * (k - j - 1) + k * ps[j] for j in range(k)]
    for p in fac:
        if p in (2, 3) or d % p == 0:
            continue
        s = (pow(3, a, p) * pow(2, b, p)) % p
        assert pow(s, k, p) == 2 % p and pow(s, n, p) == 3 % p
        assert sum(pow(s, e, p) for e in es) % p == cw % p == 0
        signal.alarm(5)
        try:
            r = n_order(s, p)
            signal.alarm(0)
        except TO:
            continue
        F = sum(cmath.exp(2j * math.pi * (e % r) / r) for e in es)
        tested += 1
        if abs(F) < 1e-7:
            zero += 1
            examples.append((d, m, n, k, p, r))
        elif len(examples) < 0:
            pass
        if (d, m) in [(-1, 17)] or (d == 1 and m == -17):
            print("  3x-1 cycle 17: p=%d r=%d |F(zeta_r)|=%.4f" % (p, r, abs(F)))
print("C1: (cycle, prime) pairs tested:", tested, " cyclotomically explained:", zero, " skipped cycles:", skipped)
print("C1 explained examples (first 15):", examples[:15])
