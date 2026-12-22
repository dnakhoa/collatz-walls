#!/usr/bin/env python3
"""
A direct bound for Tao's constant beta from the worst-digit operator at lambda = 2 (ledger Section 32).

G = Level(k).G(., 2): for c > 0 on the residues m = 2 (mod 3) modulo 3^k,
    G(c)_m = sum_{i >= 0} 4^(-i) s_{4^i m}(c),
    s_m(c) = (3/4) cbar_{(4m-2)/3} [m = 2 mod 9] + (3/2) cbar_{(2m-1)/3} [m = 8 mod 9],
with cbar_u the minimum of c over the three lifts of u.  (This is the Krasikov-Lagarias row operator at
lambda = 2 with the chain m -> 4m summed.)

Proposition 32.B.  If G(c) >= rho c for some c > 0 at some level k, then for every D and every 3-adic
a = 2 (mod 3):   Z_D(a; 1) >= (min c / max c) rho^D,   and hence   beta <= 1 + log_3(1 / rho).
(For every unit b mod 3^n:  P(Syrac(Z/3^n) = b) >= (min c / max c) 3^(-n) rho^(n-1).)
Also: sum_m G(c)_m <= sum_m c_m for every c >= 0, so no positive vector has G(c) >= c with a strict
inequality anywhere (and none at all, by the fixed point -1; see the ledger).

Any positive vector gives a bound: rho(c) = min_m G(c)_m / c_m.  The script improves c by a damped power
iteration (it converges to an eigenvector, so the value is the optimum rho_k of the level), prints rho_k,
the bound on beta, and a direct test of the inequality Z_D >= kappa rho^D.

Exact certificate (integer arithmetic only).  Integer vectors C > 0 and H >= 0 with
    4 H_m <= S4_m(C) + H_{4m}     for every m,   S4_m = 3 Cbar_{(4m-2)/3}, 6 Cbar_{(2m-1)/3} or 0,
    2^20 H_m >= p C_m             for every m
prove G(C) >= H >= (p / 2^20) C: iterate the first line along the chain m, 4m, 16m, ... (H is bounded).
The script builds C by rounding the eigenvector, H by a monotone integer iteration, checks both lines
in int64 (no overflow: all entries below 2^41), and prints p / 2^20.

Usage: python3 syracuse_beta_direct.py [kmax] [iterations]      (default 12, 300)
"""
import math
import sys

import numpy as np

from kl_asymptotics_lab import Level, tree_next

KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
ITERS = int(sys.argv[2]) if len(sys.argv) > 2 else 300


def best_vector(k, iters):
    L = Level(k)
    c = np.ones(L.N)
    best, best_c = 0.0, c
    for it in range(iters):
        h = L.G(c, 2.0, 40)
        r = float((h / c).min())
        if r > best:
            best, best_c = r, c.copy()
        c = np.sqrt(c * h)                # damped step; every iterate is a valid test vector
        c /= c.max()
    return L, best, best_c


def certify(L, c):
    """Exact integer certificate; returns p with rho_k >= p / 2^20, or raises."""
    C = np.floor(c / c.max() * float(2 ** 38)).astype(np.int64) + 1          # 1 <= C <= 2^38 + 1
    cb = C.reshape(3, L.M).min(axis=0)
    S4 = np.zeros(L.N, dtype=np.int64)
    S4[L.rows2] = 3 * cb[L.u2]
    S4[L.rows8] = 6 * cb[L.u8]
    H = np.zeros(L.N, dtype=np.int64)
    for _ in range(60):
        H = (S4 + H[L.i4]) // 4                                               # non-decreasing in the iteration
    assert int(H.max()) < 2 ** 41 and int(S4.max()) < 2 ** 41
    assert bool(np.all(4 * H <= S4 + H[L.i4]))                                # first line, exactly
    p = int(np.min((H << 20) // C))                                           # floor of 2^20 H_m / C_m
    assert bool(np.all((H << 20) >= p * C))                                   # second line, exactly
    return p


def check_mass(k):
    """sum_m G(c)_m <= sum_m c_m, with equality when c is constant on lifts: the total weight of the rows
    that use the residue u is 3, once for each lift (Proposition 32.B (d))."""
    L = Level(k)
    for u in range(L.M):
        c = np.zeros(L.N)
        c[[u, u + L.M, u + 2 * L.M]] = 1.0                 # indicator of the three lifts of u
        assert abs(float(L.G(c, 2.0, 60).sum()) - 3.0) < 1e-9, (k, u)
    rng = np.random.default_rng(k)
    for _ in range(20):
        c = rng.random(L.N) + 0.01
        assert float(L.G(c, 2.0, 60).sum()) < float(c.sum())


def main():
    for k in range(2, 8):
        check_mass(k)
    print("mass check passed for k = 2..7: every residue u is used with total weight 3, so sum G(c) <= sum c")
    print("  k   residues     rho_k (best found)   beta <= 1 + log_3(1/rho)   min c / max c   check: min_D min_a Z_D(a;1) / (kappa rho^D), D <= 13")
    prev = None
    for k in range(2, KMAX + 1):
        L, rho, c = best_vector(k, ITERS)
        # re-evaluate the certificate from the stored vector
        h = L.G(c, 2.0, 60)
        rho = float((h / c).min())
        kappa = float(c.min() / c.max())
        Z = np.ones(1)
        worst = 9e99
        for D in range(1, 14):
            Z = tree_next(Z, 2.0, 60)
            worst = min(worst, float(Z.min()) / (kappa * rho ** D))
        assert worst >= 1.0 - 1e-9, (k, worst)
        p = certify(L, c)
        assert p / 2.0 ** 20 <= rho + 1e-12
        print("%3d   %9d    %.8f           %.5f                    %.3e       %.3f        exact: rho_k >= %d/2^20, beta <= %.5f" % (
            k, L.N, rho, 1.0 + math.log(1.0 / rho) / math.log(3.0), kappa, worst, p,
            1.0 + math.log(2.0 ** 20 / p) / math.log(3.0)), flush=True)
        # lower bound from the unweighted start (Proposition T's construction): rho_k >= (min Z_{k-1})^(1/(k-1))
        Zk = np.ones(1)
        for D in range(1, k):
            Zk = tree_next(Zk, 2.0, 60)
        assert rho >= float(Zk.min()) ** (1.0 / (k - 1)) - 1e-9
        if prev is not None:
            assert rho >= prev - 1e-9                                         # rho_k is non-decreasing in k
        prev = rho


if __name__ == "__main__":
    main()
