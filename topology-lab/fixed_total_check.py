#!/usr/bin/env python3
"""Checks for ledger Section 36: Syracuse atoms with the total valuation fixed, and predecessor counts.

Words w = (w_1, ..., w_d) of positive integers, A(w) their sum, sigma_w = sum_i 3^(i-1) 2^-(w_1+...+w_i),
B(w) = 2^A(w) sigma_w.  Letters independent with P(w_i = j) = 2^-j.

Asserted:
  (1) Words and predecessors.  For an odd a not divisible by 3, the words with |w| = d, A(w) = A,
      B(w) = 2^A a mod 3^d and B(w) < 2^A a correspond one to one to the odd n >= 1 whose Syracuse orbit
      reaches a at step d exactly with total valuation A, by n = (2^A a - B(w)) / 3^d; the valuations along
      the orbit are w_d, ..., w_1.  Checked against a direct search over n for a in {1, 5, 7, 11, 13}.
  (2) The twisted Fourier bound.  For xi not divisible by 3 and every real theta,
          | E e(-xi sigma_w / 3^n) e(theta A(w)) |  <=  E prod_j | f(3^(2j-2) 2^-(b_1+...+b_j), b_j) |,
      b_j = w_(2j-1) + w_(2j), f(x, b) = E( chi(x (2^(w_2) + 3)) | w_1 + w_2 = b )  (Tao, (7.4)-(7.5)):
      conditioning on the pair sums fixes the total, so the phase e(theta A) leaves the conditional mean.
      Checked at n = 4 (letters up to 24) on a grid of theta.
  (3) Joint law by exact recursion: V_n(r, A) = 3^n P(sigma_w = r mod 3^n, A(w) = A) sums to
      nu_n(A) = P(A(w) = A) over r, and to V_n(r) over A.
  (4) The joint oscillation of Proposition 36.3 at depth min(NMAX, 10) dominates Tao's oscillation and is < 2.
  (5) The reduction step of the written-out proof (ledger Section 36, item 15, Step 0): with the law at
      depth j lifted to depth n by a convolution in the total, sum |q_m' - q_m| <= J(m, m') for m < m' <= n.
      Floating point, at n = min(NMAX, 9).
Printed (floating point; a sanity check, NOT evidence for the limit): the smallest ratio V_n(r, A) / nu_n(A)
over units r, for A = 2n and A = 2n +- round(sqrt(n)), n <= NMAX (it is 0 at these depths: a class holds
about (4/3)^n / sqrt(n) words of a given total, and many classes are empty; see fixed_total_count.c).

Usage: python3 fixed_total_check.py [NMAX=11]
"""
import cmath
import itertools
import math
import sys
from fractions import Fraction as Fr

import numpy as np


def B(w):
    A = sum(w); part = 0; s = 0
    for i, a in enumerate(w):
        part += a; s += 3 ** i * 2 ** (A - part)
    return s


def syr(n):
    m = 3 * n + 1; v = 0
    while m % 2 == 0:
        m //= 2; v += 1
    return m, v


def words_fixed(d, A):
    def rec(prefix, left, rest):
        if left == 1:
            yield tuple(prefix) + (rest,); return
        for x in range(1, rest - (left - 1) + 1):
            yield from rec(prefix + [x], left - 1, rest - x)
    if A >= d: yield from rec([], d, A)


# (1) words and predecessors
total_words = 0
for a in (1, 5, 7, 11, 13):
    for d in range(1, 6):
        for A in range(d, 2 * d + 6):
            ns = []
            for w in words_fixed(d, A):
                num = 2 ** A * a - B(w)
                if num > 0 and num % 3 ** d == 0:
                    n = num // 3 ** d
                    assert n % 2 == 1
                    x = n; vals = []
                    for _ in range(d):                       # the Syracuse orbit of n, d steps
                        x, v = syr(x); vals.append(v)
                    assert x == a and tuple(reversed(vals)) == w, (a, w, n)
                    ns.append(n)
            assert len(ns) == len(set(ns))
            # direct search: odd n with Syr^d(n) = a and total valuation A; such n are < 2^A a / 3^d
            bound = 2 ** A * a // 3 ** d + 1
            direct = []
            for n in range(1, bound + 1, 2):
                x = n; tot = 0
                for _ in range(d):
                    x, v = syr(x); tot += v
                if x == a and tot == A: direct.append(n)
            assert sorted(ns) == direct, (a, d, A)
            total_words += len(ns)
print("(1) words <-> odd predecessors at fixed (steps, total valuation): exact, %d predecessors checked" % total_words)

# (2) twisted Fourier bound at n = 4
n, AMAX = 4, 24
mod = 3 ** n
inv2 = pow(2, -1, mod)
def chi_val(xi, num_mod):               # e(-xi * num / 3^n) for a residue num
    return cmath.exp(-2j * math.pi * xi * (num_mod % mod) / mod)
def fabs(xi, x_mod, b):                 # | E( chi(x (2^(w2) + 3)) | w1 + w2 = b ) |, x a residue (= 3^(2j-2) 2^-(b_1..b_j))
    s = 0
    for w2 in range(1, b):
        s += chi_val(xi, x_mod * (pow(2, w2, mod) + 3))
    return abs(s) / (b - 1)
worst = 0.0
for xi in (1, 2, 4, 5, 7, 40):
    assert xi % 3
    # right side: E prod_j |f|, over pair sums b_1, b_2 (Pascal: P(b) = (b-1) 2^-b)
    rhs = 0.0
    for b1 in range(2, 2 * AMAX + 1):
        x1 = pow(inv2, b1, mod)
        f1 = fabs(xi, x1, b1)
        for b2 in range(2, 2 * AMAX + 1):
            x2 = 9 * pow(inv2, b1 + b2, mod) % mod
            rhs += (b1 - 1) * (b2 - 1) * 2.0 ** (-(b1 + b2)) * f1 * fabs(xi, x2, b2)
    # left side on a grid of theta
    table = {}
    for w in itertools.product(range(1, AMAX + 1), repeat=n):
        A = sum(w)
        sig = B(w) * pow(inv2, A, mod) % mod
        key = (sig, A); table[key] = table.get(key, 0.0) + 2.0 ** (-A)
    for it in range(0, 40):
        th = it / 40.0
        s = sum(p * chi_val(xi, sig) * cmath.exp(2j * math.pi * th * A) for (sig, A), p in table.items())
        assert abs(s) <= rhs + 1e-5, (xi, th, abs(s), rhs)
        worst = max(worst, abs(s) / rhs)
print("(2) twisted Fourier bound at n = 4: holds for 6 frequencies and 40 twists; largest ratio %.3f" % worst)

# (3) joint law by recursion on the first letter:  mu_n(r, A) = sum_v 2^-v mu_(n-1)((2^v r - 1)/3, A - v)
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 11
VMAX = 40
def nu(nn, A):
    return math.comb(A - 1, nn - 1) / 2.0 ** A if A >= nn >= 1 else 0.0
AW = 2 * NMAX + 70                                   # totals kept: 0 .. AW-1
mu = np.zeros((1, AW)); mu[0, 0] = 1.0                # depth 0: the empty word
hist = {}
print("  n   min over units r of V_n(r, A)/nu_n(A) at A = 2n - s, 2n, 2n + s   (s = round(sqrt(n)))    min V_n(r)")
for nn in range(1, NMAX + 1):
    m = 3 ** nn
    r = np.arange(m, dtype=np.int64)
    new = np.zeros((m, AW))
    p2 = np.ones(m, dtype=np.int64)
    for v in range(1, VMAX + 1):
        p2 = (p2 * 2) % (3 * m)                       # 2^v modulo 3^(n+1)
        t = (p2 * r - 1) % (3 * m)
        ok = (t % 3 == 0)
        z = (t // 3) % (m // 3)
        contrib = np.zeros((m, AW))
        contrib[:, v:] = mu[z, :AW - v] * 2.0 ** (-v)
        new += np.where(ok[:, None], contrib, 0.0)
    mu = new
    if nn <= 10: hist[nn] = mu
    units = (r % 3 != 0)
    assert abs(mu.sum() - 1) < 1e-9
    assert mu[~units].sum() == 0
    for A in (2 * nn - 1, 2 * nn, 2 * nn + 3):
        assert abs(mu[:, A].sum() - nu(nn, A)) < 1e-12, (nn, A)
    s = max(1, round(math.sqrt(nn)))
    ratios = []
    for A in (2 * nn - s, 2 * nn, 2 * nn + s):
        ratios.append((m * mu[units, A]).min() / nu(nn, A) if nu(nn, A) > 0 else float("nan"))
    print("%3d   %.5f   %.5f   %.5f      %.5f" % (nn, ratios[0], ratios[1], ratios[2], (m * mu[units].sum(axis=1)).min()))
print("(3) joint law: marginals agree with nu_n and V_n")

# (4) the joint oscillation of Proposition 36.3, in floating point (a sanity check, NOT evidence for its decay):
#     J(m, n) = sum_(r, a) | P(X_n = r, A_n = a) - 3^(m-n) P(X_m = r mod 3^m, A_n = a) |,  next to Tao's
#     oscillation  sum_r | P(X_n = r) - 3^(m-n) P(X_m = r mod 3^m) |.  Always J >= Tao's, and both are < 2.
n4 = max(hist)
nu_tab = np.array([[nu(k, A) for A in range(AW)] for k in range(0, n4 + 1)])
nu_tab[0, 0] = 1.0
print("  n = %d:   m    joint oscillation    oscillation without the total" % n4)
prev = 3.0
for m in range(1, n4):
    base = hist[m]
    conv = np.zeros_like(base)
    for x in range(AW):
        w = nu_tab[n4 - m, x]
        if w > 0: conv[:, x:] += base[:, :AW - x] * w
    idx = np.arange(3 ** n4) % 3 ** m
    joint = np.abs(hist[n4] - conv[idx] / 3 ** (n4 - m)).sum()
    plain = np.abs(hist[n4].sum(axis=1) - base.sum(axis=1)[idx] / 3 ** (n4 - m)).sum()
    assert plain <= joint + 1e-9 and joint < 2
    print("          %2d    %.5f             %.5f" % (m, joint, plain))
print("(4) joint oscillation computed; it dominates the oscillation without the total, as it must")

# (5) Step 0 of the written-out proof of Proposition 36.3 (ledger Section 36, item 15), in floating point:
#     with q_j(Y, a) = 3^(j-n) P(X_j = Y mod 3^j, A_n = a) on Z/3^n x Z, for m < m' <= n
#         sum |q_m' - q_m|  <=  J(m, m')      (a convolution with nu_(n-m') does not increase the sum),
#     and J(m, n) = sum |q_n - q_m|.  Checked for all m < m' <= n at n = min(9, largest depth kept).
n5 = min(9, n4)
def lift(j, n):
    """q_j at depth n."""
    if j == n: return hist[n]
    conv = np.zeros_like(hist[j])
    for x in range(AW):
        w = nu_tab[n - j, x]
        if w > 0: conv[:, x:] += hist[j][:, :AW - x] * w
    return conv[np.arange(3 ** n) % 3 ** j] / 3 ** (n - j)
q = {j: lift(j, n5) for j in range(1, n5 + 1)}
worst5 = 0.0
for m in range(1, n5):
    for mp in range(m + 1, n5 + 1):
        lhs = np.abs(q[mp] - q[m]).sum()
        J = np.abs(hist[mp] - lift(m, mp)).sum()
        assert lhs <= J + 1e-9, (m, mp, lhs, J)
        worst5 = max(worst5, lhs / J)
        if mp == n5: assert abs(lhs - J) < 1e-9
print("(5) reduction step of item 15 at n = %d: sum|q_m' - q_m| <= J(m, m') for all %d pairs; largest ratio %.4f"
      % (n5, n5 * (n5 - 1) // 2, worst5))
print("all assertions hold")
