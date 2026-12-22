#!/usr/bin/env python3
"""Checks for OPEN_BARRIER.md, Section 38, item 19.

T(y) = y/2 (even), (3y+1)/2 (odd).  For n and J: k = number of odd steps
among the first J, t_0 < ... < t_{k-1} their times,
c = sum_i 3^(k-1-i) 2^(t_i), so 2^J T^J(n) = 3^k n + c.

1. 2-adic formula: with nt = -c/3^k mod 2^(J+m), nt = n mod 2^J and the
   digits above J are -3^(-k) T^J(n) mod 2^m.
2. Partial fractions: nt/2^(J+m) = -c/(3^k 2^(J+m)) - F/3^k mod 1,
   F = -c 2^-(J+m) mod 3^k.
3. Exactness: 0 <= T^J(n) < 3^k for n < 2^J, and the same with q^k for
   the sibling maps (3,-1) and (5,1).
4. Floor identity: floor(T^J(n)/3^k) = floor(n/2^J) for every n.
5. The map n mod 2^J -> (k, T^J(n)) is NOT injective (collision counts).
6. Lemma R: closed form of the renewal sum against a direct double sum
   and against 2/log(4/3).
7. Hypothesis J (open): count deviations and total variation of the joint
   law of (n mod 3^a, T^J(n) mod 3^b); numerical record only.
8. Siblings: the reflection n -> 2^J - n carries 3x+1 to 3x-1 exactly, so
   Hypothesis J is one statement for both; its gap for 5x+1 also falls.
9. The digit identity and one-gap step behind J for small moduli.

Exit status 0 iff every check passes.  Runs in a few seconds.
"""
import random
import sys
from fractions import Fraction as Fr
from math import ceil, exp, floor, lgamma, log, sqrt

ok_all = True


def report(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")


def run(n, J, q=3, c=1):
    y, k, ts = n, 0, []
    for t in range(J):
        if y & 1:
            ts.append(t)
            y = (q * y + c) >> 1
            k += 1
        else:
            y >>= 1
    return y, k, ts


rng = random.Random(38)

# 1 and 2
bad1 = bad2 = 0
for _ in range(5000):
    J = rng.randrange(3, 30)
    m = rng.randrange(1, 10)
    n = rng.getrandbits(J)
    y, k, ts = run(n, J)
    c = sum(3 ** (k - 1 - i) * 2 ** t for i, t in enumerate(ts))
    M = 2 ** (J + m)
    nt = (-c * pow(3, -k, M)) % M
    if nt % (1 << J) != n or (nt >> J) != (-pow(3, -k, 1 << m) * y) % (1 << m):
        bad1 += 1
    F = (-c * pow(2, -(J + m), 3 ** k)) % (3 ** k) if k else 0
    if (Fr(-c, 3 ** k * M) - Fr(F, 3 ** k)) % 1 * M != nt:
        bad2 += 1
report("1. 2-adic formula", bad1 == 0, f"({bad1} failures of 5000)")
report("2. partial fractions", bad2 == 0, f"({bad2} failures of 5000)")

# 3
for q, c in ((3, 1), (3, -1), (5, 1)):
    bad = 0
    for J in (8, 12):
        for n in range(1 << J):
            y, k, _ = run(n, J, q, c)
            bad += not (0 <= y < q ** k or (k == 0 and y == 0))
    report(f"3. exactness for {q}x{c:+d}", bad == 0, f"({bad} exceptions)")

# 4
bad = 0
for _ in range(20000):
    J = rng.randrange(1, 40)
    n = rng.getrandbits(rng.randrange(1, 90))
    y, k, _ = run(n, J)
    bad += (y // 3 ** k) != (n >> J)
report("4. floor identity", bad == 0, f"({bad} failures of 20000)")

# 5
expected = {4: 4, 8: 129, 12: 2561}
got = {}
for J in expected:
    seen = set()
    coll = 0
    for n in range(1 << J):
        y, k, _ = run(n, J)
        if (k, y) in seen:
            coll += 1
        seen.add((k, y))
    got[J] = coll
report("5. non-injectivity counts", got == expected, str(got))

# 6
l2, l3, mu = log(2), log(3), log(4 / 3)


def lp(k, a):
    return lgamma(a) - lgamma(k) - lgamma(a - k + 1) - a * l2


def closed(L):
    k0 = L / mu
    tot = 0.0
    for k in range(max(1, int(k0 - 40 * sqrt(k0))), int(k0 + 40 * sqrt(k0))):
        x = (L + k * l3) / l2
        a = floor(x) + 1
        if a >= k:
            tot += exp(lp(k, a)) * 2 ** (2 - (x - floor(x)))
    return tot


def direct(L):
    k0 = L / mu
    tot = 0.0
    for k in range(max(1, int(k0 - 40 * sqrt(k0))), int(k0 + 40 * sqrt(k0))):
        lo = (L + k * l3) / l2
        for a in range(max(k, ceil(lo) - 1), ceil(lo) + 3):
            u = a * l2 - k * l3 - L
            if 0 < u <= l2:
                tot += exp(lp(k, a)) * 2 * exp(u)
    return tot


vals = [(L, closed(L), direct(L)) for L in (320, 640, 1000.3, 5000.7)]
agree = all(abs(c - d) < 1e-9 for _, c, d in vals)
near = all(abs(c - 2 / mu) < 0.01 for _, c, _ in vals)
report("6. Lemma R closed form = direct sum", agree)
report("6. Lemma R within 0.01 of 2/mu", near,
       " ".join(f"{c:.4f}" for _, c, _ in vals) + f" vs {2 / mu:.4f}")

# 7  Hypothesis J: joint law of (n mod 3^a, T^J(n) mod 3^b) over n < 2^J
import numpy as np


def iterate_all(J):
    n = np.arange(1 << J, dtype=np.int64)
    y = n.copy()
    k = np.zeros(1 << J, dtype=np.int64)
    for _ in range(J):
        o = (y & 1) == 1
        y = np.where(o, (3 * y + 1) >> 1, y >> 1)
        k += o
    return n, y, k


def max_dev(n, y, ma, mb):
    A, B = 3 ** ma, 3 ** mb
    jt = np.bincount((n % A) * B + (y % B), minlength=A * B).reshape(A, B).astype(float)
    e = np.outer(jt.sum(1), jt.sum(0)) / jt.sum()
    return float(np.abs(jt - e).max())


def tv_given_k(n, y, k, J, ma, mb):
    A, B = 3 ** ma, 3 ** mb
    sel = np.abs(k - J / 2) <= np.sqrt(J)
    kk = k[sel] - k[sel].min()
    nk = int(kk.max()) + 1
    jt = np.bincount((kk * A + n[sel] % A) * B + y[sel] % B,
                     minlength=nk * A * B).reshape(nk, A, B).astype(float)
    N = jt.sum()
    prod = jt.sum(2, keepdims=True) * jt.sum(1, keepdims=True) / np.maximum(
        jt.sum((1, 2), keepdims=True), 1)
    return float(0.5 * np.abs(jt - prod).sum() / N)


devs = {}
for J in (12, 16, 20):
    n, y, k = iterate_all(J)
    devs[J] = (round(max_dev(n, y, 1, 1), 1), round(max_dev(n, y, 2, 2), 1))
    if J == 20:
        tv = tv_given_k(n, y, k, J, 3, 3)
want = {12: (6.1, 9.0), 16: (8.9, 23.7), 20: (38.6, 176.7)}
report("7. J: largest count deviations as recorded", devs == want, str(devs))
grow = devs[20][1] > 4 * devs[12][1] and devs[20][1] < 2 ** 10
report("7. J: deviation grows with J but stays below sqrt(2^J)", grow)
report("7. J: TV from product given k, (3,3) at J=20, below 0.03", tv < 0.03, f"{tv:.4f}")

# 8  Siblings: the reflection n -> 2^J - n carries 3x+1 to 3x-1 exactly,
#    so Hypothesis J is the same statement for both; 5x+1 for comparison.


def iterate_map(q, c, start, J):
    y = start.copy()
    k = np.zeros_like(start)
    for _ in range(J):
        o = (y & 1) == 1
        y = np.where(o, (q * y + c) >> 1, y >> 1)
        k += o
    return y, k


Jr = 14
nn = np.arange(1, 1 << Jr, dtype=np.int64)
yp, kp = iterate_map(3, 1, nn, Jr)
ym, km = iterate_map(3, -1, (1 << Jr) - nn, Jr)
report("8. reflection: same parity count and T-^J(2^J-n) = 3^k - T+^J(n)",
       bool((kp == km).all() and (ym == 3 ** kp - yp).all()))


def tv_map(q, c, J, ma, mb):
    n = np.arange(1 << J, dtype=np.int64)
    y, k = iterate_map(q, c, n, J)
    A, B = q ** ma, q ** mb
    sel = np.abs(k - J / 2) <= np.sqrt(J)
    kk = k[sel] - k[sel].min()
    nk = int(kk.max()) + 1
    jt = np.bincount((kk * A + n[sel] % A) * B + y[sel] % B,
                     minlength=nk * A * B).reshape(nk, A, B).astype(float)
    prod = jt.sum(2, keepdims=True) * jt.sum(1, keepdims=True) / np.maximum(
        jt.sum((1, 2), keepdims=True), 1)
    return float(0.5 * np.abs(jt - prod).sum() / jt.sum())


tp, tm = tv_map(3, 1, 16, 2, 2), tv_map(3, -1, 16, 2, 2)
t5a, t5b = tv_map(5, 1, 16, 1, 1), tv_map(5, 1, 20, 1, 1)
report("8. J gap equal for 3x+1 and 3x-1 at J=16, (2,2)", abs(tp - tm) < 1e-12,
       f"{tp:.4f} {tm:.4f}")
report("8. J gap for 5x+1 falls from J=16 to J=20, (1,1)", t5b < t5a,
       f"{t5a:.4f} {t5b:.4f}")

# 9  Tenth look: the residue n mod 3^a is a block of 3-adic digits of
#    X = c 2^-J just beyond position k; and the one-gap step for Tao's F.
bad = tot = 0
for J9 in (6, 10, 12):
    for a9 in (1, 2, 3):
        for n9 in range(1 << J9):
            y9, k9, c9 = n9, 0, 0
            for j in range(J9):
                if y9 & 1:
                    y9, c9, k9 = (3 * y9 + 1) >> 1, 3 * c9 + (1 << j), k9 + 1
                else:
                    y9 >>= 1
            M9 = 3 ** (k9 + a9)
            X9 = c9 * pow(1 << J9, -1, M9) % M9
            tot += 1
            if X9 % 3 ** k9 != y9 or (-(1 << J9) * (X9 // 3 ** k9) - n9) % 3 ** a9:
                bad += 1
report("9. digit identity: T^J(n) = X mod 3^k, n = -2^J u mod 3^a", bad == 0,
       f"{tot} cases")


def tao_F(gs, extra=3):
    nn = len(gs)
    M = 3 ** (nn + extra)
    tot_, tail = 0, 0
    for m in range(nn, 0, -1):
        tail += gs[m - 1]
        tot_ += 3 ** (nn - m) * pow(2, -tail, M)
    return tot_ % M


random.seed(9)
bad = 0
for _ in range(2000):
    kk = random.randint(1, 12)
    g = [random.randint(1, 5) for _ in range(kk + 1)]
    M = 3 ** (kk + 3)
    bad += tao_F(g, 2) % M != (tao_F(g[1:]) + 3 ** kk * pow(2, -sum(g), M)) % M
report("9. one-gap step: F_(k+1) = F_k + 3^k 2^-(a_0+t) in Z_3", bad == 0)

print("ALL PASS" if ok_all else "SOME FAILED")
sys.exit(0 if ok_all else 1)
