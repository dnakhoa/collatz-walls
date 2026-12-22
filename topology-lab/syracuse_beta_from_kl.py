#!/usr/bin/env python3
"""
A feasible Krasikov-Lagarias exponent bounds Tao's constant beta (ledger Section 32).

Notation.  For a 3-adic integer a = 2 (mod 3) and s > 0,
    Z_D(a; s) = sum over chain roots v at division depth D of 2^(-s cost(v))
(kl_asymptotics_lab.tree_next with lambda = 2^s).  Z_D(a; 1) = (3^(D+1)/2) P(Syrac(Z/3^(D+1)) = a).

Claim (Proposition 32.A).  If L_k^NT(2^gamma) is feasible for some k, with a vector c, then for every
D >= 0, every a = 2 (mod 3) and every 0 < s < gamma,
    Z_D(a; gamma) >= kappa := min c / max c                               (iterate the rows along the tree)
    Z_D(a; 1)     >= kappa^(1/t) * (sup_b Z_D(b; s))^(-(1-t)/t),  t = (gamma - s)/(1 - s)     (Hoelder)
and sup_b Z_D(b; s) <= (sup_b Z_M(b; s))^(D/M) up to a bounded factor.  Hence
    beta <= 1 + log_3(2) * (1 - gamma) * P_M(s) / (gamma - s),     P_M(s) = log2(sup_b Z_M(b; s)) / M.

Part 1 prints P_M(s) and the resulting bound on beta for three values of gamma.
Part 2 tests the two displayed inequalities on real feasible vectors of small levels.

Usage: python3 syracuse_beta_from_kl.py [Mmax]        (default 12; 14 takes about two minutes)
"""
import math
import sys

import numpy as np

from kl_asymptotics_lab import ALPHA, Level, tree_next

MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
LOG3_2 = math.log(2) / math.log(3)
GAMMAS = (("published, level 11 (Krasikov-Lagarias 2003)", 0.841756),
          ("this repository, level 20 certificate", 0.915100),
          ("unrefereed claim, level 23 (December 2026)", 0.9295))


def iters_for(s):
    return int(math.ceil(45.0 / (2.0 * s))) + 5        # 2^(-2 s iters) < 2^-45


def one_step(x):
    """max over the classes 2, 8, 5 (mod 9) of the one-step sum of x^j over the admissible halving counts j."""
    return max((x ** 2 + x ** 3) / (1.0 - x ** 6), x + (x ** 6 + x ** 7) / (1.0 - x ** 6), (x ** 4 + x ** 5) / (1.0 - x ** 6))


def sup_tables(svals, mmax):
    """sup[s][M] = max over a of Z_M(a; s), M = 0..mmax."""
    out = {}
    for s in svals:
        lam = 2.0 ** s
        Z = np.ones(1)
        row = [1.0]
        for M in range(1, mmax + 1):
            Z = tree_next(Z, lam, iters_for(s))
            row.append(float(Z.max()))
        out[s] = row
    return out


def part1():
    svals = [round(0.30 + 0.025 * i, 3) for i in range(25)]          # 0.30 .. 0.90
    sup = sup_tables(svals, MMAX)
    # the one-step supremum in closed form
    for s in svals:
        assert abs(sup[s][1] - 3.0 ** s * one_step(2.0 ** -s)) < 1e-9, s
    # submultiplicativity of the supremum
    for s in svals:
        for a in range(1, MMAX):
            for b in range(1, MMAX - a + 1):
                assert sup[s][a + b] <= sup[s][a] * sup[s][b] * (1 + 1e-12)
    print("Part 1.  P_M(s) = log2(sup_a Z_M(a; s)) / M   (one-step value in closed form; checked)")
    print("    s      " + "  ".join("M=%-5d" % M for M in (1, 2, 4, 8, MMAX)) + "   mean rate log2 M(s)")
    for s in svals[::2]:
        mean_rate = math.log2(3.0 ** (s - 1.0) / (2.0 ** s - 1.0))
        print("  %.3f   " % s + "  ".join("%.5f" % (math.log2(sup[s][M]) / M) for M in (1, 2, 4, 8, MMAX)) + "   %.5f" % mean_rate)
    print()
    print("Bound  beta <= 1 + log_3(2) (1 - gamma) min_s P_M(s)/(gamma - s):")
    for name, g in GAMMAS:
        cols = []
        for M in (1, 4, 8, MMAX):
            best = min((math.log2(sup[s][M]) / M / (g - s), s) for s in svals if s < g - 0.02)
            cols.append("M=%d: %.4f (s=%.3f)" % (M, 1.0 + LOG3_2 * (1.0 - g) * best[0], best[1]))
        ideal = min(math.log2(3.0 ** (s - 1.0) / (2.0 ** s - 1.0)) / (g - s) for s in svals if s < g - 0.02)
        print("  gamma = %.6f  [%s]" % (g, name))
        print("      " + "   ".join(cols) + "   (if sup behaved like the mean: %.4f)" % (1.0 + LOG3_2 * (1.0 - g) * ideal))
    print()


def feasible_vector(k, gamma):
    """A vector c with F(c) >= c at lambda = 2^gamma, by iterating G (Proposition T's construction)."""
    L = Level(k)
    lam = 2.0 ** gamma
    c = np.ones(L.N)
    for it in range(4000):
        h = L.G(c, lam, 120)
        r = float((h / c).min())
        if r >= 1.0 and it > 20:
            c2 = h
            assert float((L.F(c2, lam) / c2).min()) >= 1.0 - 1e-12
            return L, lam, c2
        c = h / h.max()
    return None


def part2():
    print("Part 2.  The two inequalities on feasible vectors (kappa = min c / max c).")
    for k, gamma in ((6, 0.74), (7, 0.76), (9, 0.80)):
        res = feasible_vector(k, gamma)
        if res is None:
            print("  level %d, gamma %.2f: no feasible vector found by the iteration" % (k, gamma))
            continue
        L, lam, c = res
        slack = float((L.F(c, lam) / c).min())
        kappa = float(c.min() / c.max())
        Zg = np.ones(1)
        Z1 = np.ones(1)
        svals = (0.4, 0.5, 0.6)
        Zs = {s: np.ones(1) for s in svals}
        worst_a, worst_b = 9e9, 9e9
        for D in range(1, MMAX + 1):
            Zg = tree_next(Zg, lam, iters_for(gamma))
            Z1 = tree_next(Z1, 2.0, 60)
            worst_a = min(worst_a, float(Zg.min()) / kappa)
            for s in svals:
                Zs[s] = tree_next(Zs[s], 2.0 ** s, iters_for(s))
                t = (gamma - s) / (1.0 - s)
                rhs = kappa ** (1.0 / t) * float(Zs[s].max()) ** (-(1.0 - t) / t)
                worst_b = min(worst_b, float(Z1.min()) / rhs)
                # pointwise Hoelder, which is what the proof uses
                lhs = Zg
                up = Z1 ** t * Zs[s] ** (1.0 - t)
                assert float((up / lhs).min()) >= 1.0 - 1e-9, (k, D, s)
        assert worst_a >= 1.0 - 1e-9 and worst_b >= 1.0 - 1e-9
        print("  level %d, gamma = %.2f: min F(c)/c = %.9f, kappa = %.4f;  D = 1..%d:" % (k, gamma, slack, kappa, MMAX))
        print("      min_a Z_D(a; gamma) / kappa >= %.3f        min_a Z_D(a; 1) / (Hoelder lower bound) >= %.3f   [both must be >= 1]" % (worst_a, worst_b))
    print()


if __name__ == "__main__":
    part1()
    part2()
