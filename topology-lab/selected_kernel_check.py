#!/usr/bin/env python3
"""Checks of the two elementary lemmas behind the uniform atom bound (ledger Section 35).

Words w = (a_1, ..., a_d) of positive integers; A(w) = a_1 + ... + a_d; omega(w) = 3^d / 2^A;
    beta_w = sum_{i=1..d} 3^(i-1) / 2^(a_1 + ... + a_i),      Phi_w(x) = omega(w) x + beta_w,
and B(w) = 2^A beta_w is an integer.  The Syracuse law mu_n is the law of beta_w modulo 3^n for n independent
letters with P(a) = 2^-a.  For h on Z/3^q the transport is (T_w h)(r) = omega(w) h(z) if Phi_w(z) = r
modulo 3^(d+q) for some z modulo 3^q, and 0 otherwise.

Asserted, in exact rational arithmetic:
  (1) Fixed-total injectivity: for fixed d and fixed A the map w -> B(w) is injective (all words, d <= 6, A <= 16).
  (2) Weighted residue counting: for a set Gamma of words of length d with 0 <= beta_w <= B0, omega(w) <= Omega
      and L distinct totals, and any h on Z/3^q,
          max_r | sum_{w in Gamma} (T_w h)(r) |  <=  L (B0 + 3^q Omega) mean|h| .
      Checked for windows of totals and random h, with the exact maximum printed beside the bound.
  (3) The full-word identity D_(d+t) = sum over ALL words of length d of T_w D_t, truncated to letters <= AMAX,
      to within the truncation error (D_n(r) = (2/3) 3^n mu_n(r), computed by direct enumeration).
  (4) One inverse step: for every unit r modulo 3^(h+1) and every y modulo 3^q (q <= h) there are v <= 2*3^q
      and z = y modulo 3^q with (3z + 1)/2^v = r modulo 3^(h+1).

  (5) The log-moment bound psi(s) <= (3/2) s^2 for |s| <= 1/5 behind the tail estimate of a block.
  (6) The inequalities for the block sequence used in Section 35 (first 4000 blocks, floating point for logs).
  (7) The increment identity of Proposition 35.3 (c), with (T2), and 35.3 (a), exactly, on toy blocks.

Usage: python3 selected_kernel_check.py
"""
import itertools
import random
from fractions import Fraction as Fr


def words(d, amax_total):
    """all words of length d with total at most amax_total"""
    def rec(prefix, left, budget):
        if left == 0:
            yield tuple(prefix); return
        for a in range(1, budget - (left - 1) + 1):
            prefix.append(a)
            yield from rec(prefix, left - 1, budget - a)
            prefix.pop()
    yield from rec([], d, amax_total)


def B(w):
    A = sum(w); s = 0; part = 0
    for i, a in enumerate(w):
        part += a
        s += 3 ** i * 2 ** (A - part)
    return s


def inv_mod(x, m):
    return pow(x, -1, m)


# (1) fixed-total injectivity
for d in range(1, 7):
    seen = {}
    for w in words(d, 16):
        key = (sum(w), B(w))
        assert key not in seen, (w, seen[key])
        seen[key] = w
print("(1) fixed-total injectivity: holds for d <= 6, totals <= 16")

# (2) weighted residue counting
random.seed(1)
worst = Fr(0)
for d, q, lo, hi in [(3, 1, 4, 8), (4, 1, 6, 10), (4, 2, 7, 9), (5, 2, 8, 12), (6, 2, 11, 13), (6, 3, 10, 14), (7, 2, 12, 16)]:
    Gamma = [w for w in words(d, hi) if sum(w) >= lo]
    mod_out, mod_in = 3 ** (d + q), 3 ** q
    B0 = max(Fr(B(w), 2 ** sum(w)) for w in Gamma)
    Omega = max(Fr(3 ** d, 2 ** sum(w)) for w in Gamma)
    L = len({sum(w) for w in Gamma})
    # coefficient matrix: coef[r][z] = total weight arriving at r from the input residue z
    coef = {}
    for w in Gamma:
        A = sum(w); om = Fr(3 ** d, 2 ** A); i2 = inv_mod(2 ** A, mod_out); Bw = B(w)
        for z in range(mod_in):
            r = (3 ** d * z + Bw) * i2 % mod_out
            coef[(r, z)] = coef.get((r, z), Fr(0)) + om
    bound_coef = L * (B0 + mod_in * Omega) / mod_in
    mx = max(coef.values())
    assert mx <= bound_coef, (d, q, mx, bound_coef)
    for trial in range(5):
        h = [Fr(random.randint(-5, 9)) for _ in range(mod_in)]
        out = {}
        for (r, z), c in coef.items():
            out[r] = out.get(r, Fr(0)) + c * h[z]
        sup = max(abs(x) for x in out.values())
        bound = L * (B0 + mod_in * Omega) * sum(abs(x) for x in h) / mod_in
        assert sup <= bound
        worst = max(worst, sup / bound)
    print("(2) d=%d q=%d totals %d..%d: %5d words, L=%d, largest coefficient %.4f <= bound %.4f"
          % (d, q, lo, hi, len(Gamma), L, float(mx), float(bound_coef)))
print("    largest ratio sup / bound over the random tests: %.3f" % float(worst))


# (3) the full-word identity, truncated
def density(n, amax):
    """D_n(r) = (2/3) 3^n P(beta_w = r mod 3^n), letters truncated at amax (missing mass printed)"""
    mod = 3 ** n; mu = [Fr(0)] * mod
    for w in itertools.product(range(1, amax + 1), repeat=n):
        A = sum(w)
        mu[B(w) * inv_mod(2 ** A, mod) % mod] += Fr(1, 2 ** A)
    return [Fr(2, 3) * mod * x for x in mu], 1 - sum(mu)


AMAX = 9
d, t = 2, 2
Dt, miss_t = density(t, AMAX)
Dn, miss_n = density(d + t, AMAX)
mod_out = 3 ** (d + t)
rhs = [Fr(0)] * mod_out
for w in itertools.product(range(1, AMAX + 1), repeat=d):
    A = sum(w); i2 = inv_mod(2 ** A, mod_out); Bw = B(w); om = Fr(3 ** d, 2 ** A)
    for z in range(3 ** t):
        rhs[(3 ** d * z + Bw) * i2 % mod_out] += om * Dt[z]
err = max(abs(a - b) for a, b in zip(Dn, rhs))
assert err == 0, float(err)                      # the same truncation on both sides: the identity is exact
units = [r for r in range(mod_out) if r % 3]
assert all(Dn[r] == 0 for r in range(mod_out) if r % 3 == 0)
print("(3) full-word identity at d=2, t=2 with letters <= %d: exact (missing mass %.1e); mean over units %.6f"
      % (AMAX, float(miss_n), float(sum(Dn[r] for r in units) / len(units))))

# (4) one inverse step into a prescribed cylinder
for q, h in [(1, 1), (1, 3), (2, 2), (2, 4), (3, 3)]:
    mod = 3 ** (h + 1)
    for y in range(3 ** q):
        for r in range(mod):
            if r % 3 == 0: continue
            ok = False
            for v in range(1, 2 * 3 ** q + 1):
                x = pow(2, v, 3 * mod) * r - 1
                if x % 3 == 0 and (x // 3 - y) % 3 ** q == 0:
                    z = x // 3 % 3 ** h
                    assert (3 * z + 1) * inv_mod(2 ** v, mod) % mod == r
                    ok = True; break
            assert ok, (q, h, y, r)
print("(4) inverse step with v <= 2*3^q into any cylinder of depth q: holds for (q, h) up to (3, 3)")

# (5) the tail bound behind the blocks: psi(s) = log E exp(s (a - 2)) = -s - log(2 - e^s) <= (3/2) s^2 for |s| <= 1/5,
#     which gives P(|A - 2b| > b^(3/5)) <= 2 exp(-b^(1/5) / 6) for a sum A of b letters
import math
for i in range(-2000, 2001):
    sv = i / 10000.0
    assert -sv - math.log(2 - math.exp(sv)) <= 1.5 * sv * sv + 1e-15, sv
print("(5) log-moment bound psi(s) <= 1.5 s^2: holds on a grid of |s| <= 0.2")

# (6) the block sequence b_0 = 10^6, b_(j+1) = b_j + floor(b_j / 100), m_j = ceil(b_j^(3/5)), k_j = floor(b_j / 4):
#     the inequalities used in Section 35, items 5 and 6, for the first NB blocks
NB = 4000
L2_3 = math.log2(3)
b = [10 ** 6]
for j in range(NB + 1):
    b.append(b[-1] + b[-1] // 100)
m = [math.ceil(x ** 0.6) for x in b]
k = [x // 4 for x in b]
d = [0]; Sm = [0]
for j in range(NB + 1):
    d.append(d[-1] + b[j]); Sm.append(Sm[-1] + m[j])
worst = 1.0
for N in range(NB + 1):
    assert 1000 * Sm[N] <= 4 * d[N]                                        # S_N <= 0.004 d_N
    assert b[N] + k[N + 1] <= 2 * b[N]                                       # q_N <= 2 b_N
    assert 100 * (b[N] - b[0]) <= d[N]                                       # b_N - b_0 <= d_N / 100
    assert d[N] * L2_3 - (2 * d[N] - Sm[N]) <= 4 * (b[0] - b[N]) + 1e-6      # omega(w) <= 16^(b_0 - b_N) on Gamma_N
    blk = d[N] * (L2_3 - 2) + Sm[N] + b[N] * (L2_3 - 1)                      # log2 of the block-N part of sigma_w
    assert blk <= (0.59 * b[0] if N == 0 else 0.19 * b[0] if N == 1 else -1000 - N), (N, blk)
    assert 10000 * b[N + 1] >= 10099 * b[N]                                  # b grows by at least 1.0099
    if N >= 70:
        Q1 = d[N] + b[N] + k[N + 1]                                          # Q_(N+1)
        assert d[N] >= 50 * b[N]
        ratio = 1 + (d[N] - Sm[N]) / Q1
        assert ratio >= 1.97
        worst = min(worst, ratio - 1)
print("(6) block inequalities: hold for the first %d blocks; letter-sum ratio at least %.4f from block 70 on" % (NB, 1 + worst))

# (7) the increment identity of Proposition 35.3 (c) and the meaning of g_N in 35.3 (a), on toy blocks:
#     g_(N+1) - g_N o pi = K_(N,q_N)( sum_{u in W_N} T_(u,k') V' - V o pi )  for ANY functions V, V'
def transport(w, t, h):
    """h: list on Z/3^t  ->  list on Z/3^(d+t)"""
    d = len(w); A = sum(w); mod = 3 ** (d + t); out = [Fr(0)] * mod
    i2 = pow(2 ** A, -1, mod); om = Fr(3 ** d, 2 ** A); Bw = B(w)
    for z in range(3 ** t):
        out[(3 ** d * z + Bw) * i2 % mod] += om * h[z]
    return out

def add(x, y): return [a + b for a, b in zip(x, y)]
def lift(h, t, t2): return [h[r % 3 ** t] for r in range(3 ** t2)]

def window(b, lo, hi):
    return [w for w in itertools.product(range(1, hi), repeat=b) if lo <= sum(w) <= hi]

random.seed(7)
for (b0, b1, k0, k1) in [(2, 2, 1, 1), (2, 3, 1, 2), (3, 2, 2, 1)]:
    W0 = window(b0, 2 * b0 - 1, 2 * b0 + 1); W1 = window(b1, 2 * b1 - 1, 2 * b1 + 1)
    for trial in range(3):
        V = [Fr(random.randint(0, 9)) for _ in range(3 ** k0)]       # arbitrary functions
        V2 = [Fr(random.randint(0, 9)) for _ in range(3 ** k1)]
        # g_1 = sum_{w in W0} T_(w,k0) V              on Z/3^(b0+k0)
        g1 = [Fr(0)] * 3 ** (b0 + k0)
        for w in W0: g1 = add(g1, transport(w, k0, V))
        # g_2 = sum_{w in W0, u in W1} T_(wu,k1) V2   on Z/3^(b0+b1+k1)
        Q2 = b0 + b1 + k1
        g2 = [Fr(0)] * 3 ** Q2
        for w in W0:
            for u in W1: g2 = add(g2, transport(w + u, k1, V2))
        # right side: K_(1,q)( sum_u T_(u,k1) V2 - V o pi ),  q = b1 + k1 >= k0
        q = b1 + k1
        assert q >= k0
        h = [Fr(0)] * 3 ** q
        for u in W1: h = add(h, transport(u, k1, V2))
        h = [a - b for a, b in zip(h, lift(V, k0, q))]
        rhs = [Fr(0)] * 3 ** Q2
        for w in W0: rhs = add(rhs, transport(w, q, h))
        lhs = [a - b for a, b in zip(g2, lift(g1, b0 + k0, Q2))]
        assert lhs == rhs
        # (T2): mean of a transport
        for w in W0[:3]:
            tw = transport(w, k0, V)
            assert sum(tw) / len(tw) == Fr(1, 2 ** sum(w)) * sum(V) / len(V)
    print("blocks (%d, %d), tails (%d, %d): increment identity and (T2) exact, %d x %d words" % (b0, b1, k0, k1, len(W0), len(W1)))

# 35.3 (a): 3^-Q g(r) = P(sigma_w = r, first d letters in Gamma), letters truncated at AMAX on both sides
AMAX = 7; b0, k0 = 2, 2
W0 = window(b0, 3, 5)
mu = [Fr(0)] * 3 ** k0
for v in itertools.product(range(1, AMAX + 1), repeat=k0):
    mu[B(v) * pow(2 ** sum(v), -1, 3 ** k0) % 3 ** k0] += Fr(1, 2 ** sum(v))
V = [3 ** k0 * x for x in mu]
g = [Fr(0)] * 3 ** (b0 + k0)
for w in W0: g = add(g, transport(w, k0, V))
direct = [Fr(0)] * 3 ** (b0 + k0)
for w in W0:
    for v in itertools.product(range(1, AMAX + 1), repeat=k0):
        full = w + v
        direct[B(full) * pow(2 ** sum(full), -1, 3 ** (b0 + k0)) % 3 ** (b0 + k0)] += Fr(1, 2 ** sum(full))
assert [x / 3 ** (b0 + k0) for x in g] == direct
print("35.3 (a): 3^-Q g(r) equals the probability of (sigma = r, prefix selected), exact")
print("all assertions hold")
