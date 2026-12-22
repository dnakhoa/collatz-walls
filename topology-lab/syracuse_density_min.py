#!/usr/bin/env python3
"""
Minimum of the Syracuse density over 3-adic unit residues (ledger Section 31).

V_n(a) = 3^n * P(Syrac(Z/3^n) = a), the density of the n-step Syracuse offset law on Z/3^n, computed for
every residue a mod 3^n from

    V_0 = 1,    V_{n+1}(a) = sum over g >= 1 with 2^g a = 1 (mod 3) of  3 * 2^(-g) * V_n((2^g a - 1)/3 mod 3^n).

In the notation of Wirsching's generators, V_n(a) = sum_k (3/2)^n 2^(-k) G_n(k, a), where G_n(k, a) counts the
backward paths from a with n odd steps and k extra halvings (no cap on a single step).

Checked at every level (assertions):
  * mean over all residues is 1;
  * martingale: the mean of V_{n+1} over the three lifts of a equals V_n(a);
  * inclusion inequality: V_n(2a) <= 2 V_n(a);
  * pole: V_n(-1) >= (3/2)^n.
Printed: the minimum over unit residues, where it is attained, and the left tail of the law of V_n.

The sum over g is cut at g = 64; the neglected part is below 2^-60 of the mean, so the printed values are
lower bounds up to double rounding (about 1e-12 relative).

Usage: python3 syracuse_density_min.py [nmax]      (default 13; 15 needs about 2 GB and a few minutes)
"""
import sys

import numpy as np

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 13
GMAX = 64
THRESH = (0.3, 0.2, 0.15, 0.1, 0.08, 0.07, 0.06, 0.05, 0.04)


def step(V, n):
    """V on Z/3^(n-1)  ->  V on Z/3^n."""
    mod = 3 ** n
    a = np.arange(mod, dtype=np.int64)
    new = np.zeros(mod)
    p = 2 % mod
    for g in range(1, GMAX + 1):
        t = (p * a - 1) % mod
        ok = t % 3 == 0
        new += np.where(ok, V[(t // 3) % (mod // 3)], 0.0) * (3.0 * 2.0 ** (-g))
        p = (p * 2) % mod
    return new


def main():
    V = np.ones(1)
    print("  n   min over units   min*n^0.8   argmin (signed)        P(V_n < x) for x = " + ", ".join(str(x) for x in THRESH))
    for n in range(1, NMAX + 1):
        new = step(V, n)
        mod = 3 ** n
        a = np.arange(mod, dtype=np.int64)
        assert abs(new.mean() - 1.0) < 1e-12
        lifts = new.reshape(3, mod // 3).mean(axis=0)              # residues a, a + 3^(n-1), a + 2*3^(n-1)
        assert np.max(np.abs(lifts - V)) < 1e-9 * max(1.0, V.max()), "martingale property failed"
        assert np.all(new[(2 * a) % mod] <= 2.0 * new + 1e-9 * new.max()), "inclusion inequality failed"
        assert new[mod - 1] >= 1.5 ** n * (1 - 1e-12)
        V = new
        units = a % 3 != 0
        Vu = V[units]
        i = int(np.argmin(Vu))
        arg = int(a[units][i])
        arg = arg if arg <= mod // 2 else arg - mod
        tails = " ".join("%.2e" % float((Vu < x).mean()) for x in THRESH)
        print("%3d   %.6f        %.4f      %-22d %s" % (n, Vu[i], Vu[i] * n ** 0.8, arg, tails), flush=True)


if __name__ == "__main__":
    main()
