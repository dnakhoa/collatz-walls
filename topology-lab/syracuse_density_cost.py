#!/usr/bin/env python3
"""
Minimum of the Syracuse density restricted to paths of large cost (ledger Section 31, item 4;
Hypothesis (U) of KL_ASYMPTOTICS.md, whose evidence so far used the unrestricted minimum only).

G_n(k, a) = number of backward paths from a (mod 3^n) with n odd steps and k extra halvings:
    G_0(k, .) = [k = 0],   G_{n+1}(k, a) = sum_{j >= 0, 2^(j+1) a = 1 mod 3} G_n(k - j, (2^(j+1) a - 1)/3).
V_n(a) = sum_k (3/2)^n 2^(-k) G_n(k, a) is the Syracuse density.  A path has cost  k - (log2(3) - 1) n
(log2 of the size ratio between its two ends), so "cost >= beta n" means k >= (log2(3) - 1 + beta) n.

Printed for each n: the minimum over unit residues of the mass with cost >= beta n, beta = 0, 0.2, 0.3, 0.4, 0.5,
next to the unrestricted minimum, and the mean mass in each range.  k is cut at n + KEXTRA, so every
printed number is a lower bound (the neglected mean mass is printed).

Usage: python3 syracuse_density_cost.py [nmax]     (default 11; 13 needs about 3 GB)
"""
import math
import sys

import numpy as np

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 11
KEXTRA = 34
K = NMAX + KEXTRA
BETAS = (0.0, 0.2, 0.3, 0.4, 0.5)
A1 = math.log2(3) - 1


def main():
    G = np.zeros((K + 1, 1))
    G[0, 0] = 1.0
    print("  n   min V_n (k <= n+%d)   " % KEXTRA + "   ".join("min, cost >= %.1f n (mean)" % b for b in BETAS) + "   mean mass cut off")
    for n in range(1, NMAX + 1):
        mod = 3 ** n
        a = np.arange(mod, dtype=np.int64)
        new = np.zeros((K + 1, mod))
        p = 2 % mod
        for j in range(K + 1):
            t = (p * a - 1) % mod
            ok = t % 3 == 0
            b = (t // 3) % (mod // 3)
            src = G[:K + 1 - j, :][:, b]
            src[:, ~ok] = 0.0
            new[j:, :] += src
            p = (p * 2) % mod
        G = new
        units = a % 3 != 0
        w = 1.5 ** n * 2.0 ** (-np.arange(K + 1))
        mass = G * w[:, None]                       # mass[k, a]
        total = mass.sum(axis=0)
        cols = []
        for beta in BETAS:
            kmin = math.ceil((A1 + beta) * n - 1e-12)
            part = mass[kmin:, :].sum(axis=0)
            cols.append("%.5f (%.3f)" % (part[units].min(), part.mean()))
        print("%3d   %.6f           %s   %.1e" % (n, total[units].min(), "        ".join(cols), 1.0 - total.mean()), flush=True)


if __name__ == "__main__":
    main()
