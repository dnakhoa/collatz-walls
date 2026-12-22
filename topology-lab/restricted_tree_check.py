#!/usr/bin/env python3
"""The tree sum restricted to paths of large cost (Hypothesis (U) of KL_ASYMPTOTICS.md, ledger Section 35).

For a residue a = 2 mod 3 modulo 3^(D+1), the chain roots at division depth D of the backward tree of a are
reached by paths made of the steps  v -> 4v (cost 2),  v -> (4v-2)/3 for v = 2 mod 9 (cost 2 - alpha),
v -> (2v-1)/3 for v = 8 mod 9 (cost 1 - alpha), alpha = log2(3).  Write jhat for the cost of a path plus
alpha*D: an integer, the sum over the D divisions of (2 * multiplications by 4 before it) + 1 or 2.

    P_D(a)[s] = sum over paths with jhat = s of 3^D 2^-s      (so Z_D(a; 2) = sum_s P_D(a)[s]),
    P_D(a)[s] = P_D(4a)[s-2]/4 + (3/4) P_(D-1)((4a-2)/3)[s-2] + (3/2) P_(D-1)((2a-1)/3)[s-1].

Asserted:
  (1) Path/word identity, exact rationals, D <= 4: for every a and every s <= SMAX,
          P_D(a)[s] = (3^(D+1)/2) * P( beta_w = a mod 3^(D+1)  and  w_1 + ... + w_D + [w_(D+1) even] = s ),
      beta_w = sum_i 3^(i-1) 2^-(w_1+...+w_i), independent letters with P(w_i = j) = 2^-j.  In particular
      cost(path) >= (w_1 + ... + w_D) - alpha*D, the inequality used in Theorem 35.6.
  (2) sum_s P_D(a)[s] reproduces Z_D(a; 2) from the implicit recursion (floating point, 1e-9).
  (3) Z_D^beta(a) = sum over s >= (alpha + beta) D of P_D(a)[s] is positive at every a, beta = 1/3.
Printed: min Z_D(a; 2), min Z_D^beta(a), and the smallest and largest share Z_D^beta / Z_D over a.
The printed minima say nothing about the limit; the lower bound for all D is the theorem, not this table.

Usage: python3 restricted_tree_check.py [Dmax=11]
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

import numpy as np

ALPHA = math.log2(3)
BETA = 1.0 / 3


def step_tables(D):
    """index j <-> residue 3j+2 modulo 3^(D+1); maps for the three steps"""
    n = 3 ** D                       # number of residues = 2 mod 3 modulo 3^(D+1)
    j = np.arange(n, dtype=np.int64)
    a = 3 * j + 2
    four = ((4 * a) % (3 * n) - 2) // 3
    cls = a % 9
    r_child = np.where(cls == 2, ((4 * a - 2) // 3) % max(n, 1), 0)     # residue modulo 3^D, = 2 mod 3
    a_child = np.where(cls == 8, ((2 * a - 1) // 3) % max(n, 1), 0)
    return four, cls, (r_child - 2) // 3, (a_child - 2) // 3


def graded(Dmax, smax):
    """P[D] as an array (3^D, smax+1) of floats"""
    P = [np.zeros((1, smax + 1))]
    P[0][0, 0] = 1.0
    for D in range(1, Dmax + 1):
        four, cls, rc, ac = step_tables(D)
        prev = P[-1]
        cur = np.zeros((3 ** D, smax + 1))
        for s in range(1, smax + 1):
            v = np.zeros(3 ** D)
            if s >= 2:
                v += cur[four, s - 2] / 4
                v += np.where(cls == 2, 0.75 * prev[rc, s - 2], 0.0)
            v += np.where(cls == 8, 1.5 * prev[ac, s - 1], 0.0)
            cur[:, s] = v
        P.append(cur)
    return P


def full(Dmax):
    """Z_D(a; 2) by the implicit recursion round the cycle of a -> 4a"""
    Z = [np.ones(1)]
    for D in range(1, Dmax + 1):
        four, cls, rc, ac = step_tables(D)
        prev = Z[-1]
        side = np.where(cls == 2, 0.75 * prev[rc], 0.0) + np.where(cls == 8, 1.5 * prev[ac], 0.0)
        z = side.copy()
        for _ in range(60):                      # z = side + z[four]/4, contraction 1/4
            z = side + z[four] / 4
        Z.append(z)
    return Z


def words_exact(D, smax):
    """(3^(D+1)/2) * P(beta_w = a, w_1+...+w_D + [last even] = s), exact, for s <= smax"""
    n = D + 1
    mod = 3 ** n
    out = {}
    def rec(prefix, budget):
        if len(prefix) == D:
            A = sum(prefix)
            part = 0; Bnum = 0
            for i, x in enumerate(prefix):
                part += x
                Bnum += 3 ** i * pow(2, -part, mod)
            for parity, mass in ((1, Fr(2, 3)), (0, Fr(1, 3))):     # last letter odd / even, summed
                last = pow(2, -(A + (1 if parity else 2)), mod)     # 3^(n-1) * 2^-(A+w_n) depends on parity only
                a = (Bnum + 3 ** (n - 1) * last) % mod
                s = A + (0 if parity else 1)
                if s <= smax:
                    key = (a, s)
                    out[key] = out.get(key, Fr(0)) + Fr(mod, 2) * mass * Fr(1, 2 ** A)
            return
        for x in range(1, budget - (D - len(prefix) - 1) + 1):
            rec(prefix + [x], budget - x)
    rec([], smax)
    return out


def graded_exact(Dmax, smax):
    P = [{(2, 0): Fr(1)}]
    for D in range(1, Dmax + 1):
        mod = 3 ** (D + 1); prev = P[-1]; cur = {}
        for s in range(1, smax + 1):
            for a in range(2, mod, 3):
                v = Fr(0)
                if s >= 2:
                    v += cur.get((4 * a % mod, s - 2), Fr(0)) / 4
                    if a % 9 == 2:
                        v += Fr(3, 4) * prev.get((((4 * a - 2) // 3) % (mod // 3), s - 2), Fr(0))
                if a % 9 == 8:
                    v += Fr(3, 2) * prev.get((((2 * a - 1) // 3) % (mod // 3), s - 1), Fr(0))
                if v:
                    cur[(a, s)] = v
        P.append(cur)
    return P


def main():
    Dmax = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    # (1) exact identity
    SMAX = 13
    Pe = graded_exact(4, SMAX)
    for D in range(1, 5):
        W = {k: v for k, v in words_exact(D, SMAX).items() if k[0] % 3 == 2}    # first letter odd
        keys = set(W) | set(Pe[D])
        assert all(W.get(k, 0) == Pe[D].get(k, 0) for k in keys), D
        assert len(W) > 0
    print("(1) path/word identity: exact for D <= 4, s <= %d" % SMAX)
    # (2), (3)
    smax = 2 * Dmax + 60
    P = graded(Dmax, smax)
    Z = full(Dmax)
    print("  D   min Z_D     min Z_D^beta  min share  max share   threshold s >= (alpha+beta) D")
    for D in range(1, Dmax + 1):
        tot = P[D].sum(axis=1)
        assert np.max(np.abs(tot - Z[D])) < 1e-9, (D, np.max(np.abs(tot - Z[D])))
        assert abs(Z[D].mean() - 1) < 1e-9
        thr = math.ceil((ALPHA + BETA) * D - 1e-12)
        zb = P[D][:, thr:].sum(axis=1)
        assert zb.min() > 0, D
        share = zb / Z[D]
        print("%3d  %.6f   %.6f     %.4f     %.4f      %d" % (D, Z[D].min(), zb.min(), share.min(), share.max(), thr))
    print("(2) graded sums reproduce Z_D to 1e-9; (3) Z_D^beta > 0 at every residue, D <= %d" % Dmax)
    print("all assertions hold")


if __name__ == "__main__":
    main()
