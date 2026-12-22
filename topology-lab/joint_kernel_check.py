#!/usr/bin/env python3
"""Exact checks of the identities and counting bounds of ledger Section 36 (total valuation recorded).

Words w of positive integers, d = |w|, A(w) the sum, B(w) = sum_i 3^(i-1) 2^(A - A_i), sigma_w = B(w)/2^A,
omega(w) = 3^d / 2^A.  A joint function at depth t is a function H(z, a) of a residue z mod 3^t and an
integer a.  Joint transport:  (T_w H)(r, a) = omega(w) H(z, a - A(w))  if  omega(w) z + sigma_w = r mod 3^(d+t).
V_t(r, a) = 3^t P(sigma_v = r mod 3^t, A(v) = a) for |v| = t;  nu_s(a) = P(A(v) = a) for |v| = s.

Everything in (1)-(3) is exact rational arithmetic.  Letters are truncated at LM; the identities are
algebraic and hold for any letter weights, so the truncation costs nothing.

  (1) Joint transport identity:  V_(d+t) = sum over |w| = d of T_w V_t.
  (2) Joint increment identity, for a selected set Gamma of prefixes of length d, a selected set W of
      blocks of length b, old tail k, new tail k', q = b + k', s = q - k:
          G_new - (G_old * nu_s) o pi  =  sum_{w in Gamma} T_w ( sum_{u in W} T_u V_k'  -  (V_k * nu_s) o pi ),
      G_old = sum_Gamma T_w V_k,  G_new = sum_{Gamma x W} T_wu V_k'  (* = convolution in a, pi = lift).
      Also G_new <= V_(d+q) pointwise.
  (3) Joint counting bound, for arbitrary H at depth q (random integer values):
          sup_(r, a) | sum_Gamma T_w H |            <=      (smax + 3^q Omega) ||H||,
          sup_r sum_a | sum_Gamma T_w H |(r, a)     <=  L * (smax + 3^q Omega) ||H||,
      ||H|| = sum_a 3^-q sum_z |H(z, a)|, smax = max sigma_w, Omega = max omega(w), L = number of totals.
  (4) The negative binomial nu_s(a) = C(a-1, s-1) / 2^a:  max_a nu_s(a) <= 1/sqrt(s) for s <= 400, and
      sqrt(s) nu_s(2s + x) >= 0.09 for |x| <= 2 sqrt(s), 50 <= s <= 400.

Usage: python3 joint_kernel_check.py
"""
import itertools
import math
import random
from fractions import Fraction as Fr

LM = 4


def words(d):
    return itertools.product(range(1, LM + 1), repeat=d)


def B(w):
    A = sum(w); part = 0; s = 0
    for i, a in enumerate(w):
        part += a; s += 3 ** i * 2 ** (A - part)
    return s


def add(dst, key, val):
    if val: dst[key] = dst.get(key, 0) + val


def V(t):
    out = {}; m = 3 ** t
    for v in words(t):
        A = sum(v)
        add(out, (B(v) * pow(2, -A, m) % m if t else 0, A), Fr(m, 2 ** A))
    return out


def nu(s):
    out = {0: Fr(1)}
    for _ in range(s):
        new = {}
        for a, p in out.items():
            for x in range(1, LM + 1): add(new, a + x, p / 2 ** x)
        out = new
    return out


def transport(w, t, H):
    d = len(w); A = sum(w); m = 3 ** (d + t); om = Fr(3 ** d, 2 ** A)
    inv = pow(2, -A, m); b = B(w); out = {}
    for (z, a), val in H.items():
        add(out, ((3 ** d * z + b) * inv % m, a + A), om * val)
    return out


def lift(H, t, t2):
    out = {}
    for (z, a), val in H.items():
        for j in range(3 ** (t2 - t)): out[(z + j * 3 ** t, a)] = val
    return out


def conv(H, n):
    out = {}
    for (z, a), val in H.items():
        for x, p in n.items(): add(out, (z, a + x), val * p)
    return out


def plus(H1, H2, sign=1):
    out = dict(H1)
    for key, val in H2.items(): add(out, key, sign * val)
    return {k: v for k, v in out.items() if v}


# (1)
for d, t in ((2, 2), (1, 3), (3, 1), (2, 1)):
    acc = {}
    Vt = V(t)
    for w in words(d): acc = plus(acc, transport(w, t, Vt))
    assert acc == V(d + t), (d, t)
print("(1) joint transport identity: exact for (d, t) in (2,2), (1,3), (3,1), (2,1)")

# (2)
def window(d, lo, hi):
    return [w for w in words(d) if lo <= sum(w) <= hi]

for d, b, k, k2 in ((2, 2, 1, 1), (2, 2, 2, 1), (2, 3, 1, 1), (3, 2, 1, 2)):
    q = b + k2; s = q - k
    Gam = window(d, d + 1, 2 * d + 1); W = window(b, b, 2 * b)
    Vk, Vk2, nus = V(k), V(k2), nu(s)
    Gold = {}
    for w in Gam: Gold = plus(Gold, transport(w, k, Vk))
    Gnew = {}; inner = {}
    for u in W: inner = plus(inner, transport(u, k2, Vk2))
    for w in Gam:
        for u in W: Gnew = plus(Gnew, transport(w + u, k2, Vk2))
    h = plus(inner, lift(conv(Vk, nus), k, q), -1)
    rhs = {}
    for w in Gam: rhs = plus(rhs, transport(w, q, h))
    lhs = plus(Gnew, lift(conv(Gold, nus), d + k, d + q), -1)
    assert lhs == rhs, (d, b, k, k2)
    full = V(d + q)
    assert all(val <= full.get(key, 0) for key, val in Gnew.items())
    print("(2) increment identity exact: prefix %d, block %d, tails %d -> %d (%d x %d words)" % (d, b, k, k2, len(Gam), len(W)))

# (3)
random.seed(36)
worst1 = worst2 = Fr(0)
for d, q in ((3, 1), (3, 2), (4, 1), (2, 3)):
    Gam = window(d, d + 1, 2 * d + 2)
    smax = max(Fr(B(w), 2 ** sum(w)) for w in Gam)
    Om = max(Fr(3 ** d, 2 ** sum(w)) for w in Gam)
    L = len({sum(w) for w in Gam})
    K = smax + 3 ** q * Om
    for trial in range(6):
        H = {(z, a): random.randint(-3, 3) for z in range(3 ** q) for a in range(q, q + 4)}
        norm = Fr(sum(abs(v) for v in H.values()), 3 ** q)
        if norm == 0: continue
        tot = {}
        for w in Gam: tot = plus(tot, transport(w, q, H))
        sup = max(abs(v) for v in tot.values())
        rows = {}
        for (r, a), v in tot.items(): rows[r] = rows.get(r, 0) + abs(v)
        assert sup <= K * norm and max(rows.values()) <= L * K * norm, (d, q)
        worst1 = max(worst1, sup / (K * norm)); worst2 = max(worst2, max(rows.values()) / (L * K * norm))
print("(3) joint counting bounds hold; largest ratios %.3f (sup) and %.3f (summed over totals)" % (worst1, worst2))

# (4)
lo = 1.0
for s in range(1, 401):
    mode = max(math.comb(a - 1, s - 1) / 2.0 ** a for a in range(s, 2 * s + 3))
    assert mode <= 1 / math.sqrt(s), s
    if s >= 50:
        w = int(2 * math.sqrt(s))
        for x in range(-w, w + 1):
            a = 2 * s + x
            lo = min(lo, math.sqrt(s) * math.comb(a - 1, s - 1) / 2.0 ** a)
assert lo >= 0.09
print("(4) negative binomial: max <= 1/sqrt(s) for s <= 400; sqrt(s) nu_s(2s + x) >= %.4f for |x| <= 2 sqrt(s), 50 <= s <= 400" % lo)
print("all assertions hold")
