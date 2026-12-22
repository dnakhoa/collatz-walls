#!/usr/bin/env python3
"""The sibling identity for the Syracuse transfer operator (ledger Section 34, Proposition 34.E).

Tao's coordinates: functions on Z/3^n, and
    (Gf)(z) = sum over a >= 1 with 2^a z = 1 (mod 3) of  3 * 2^-a * f((2^a z - 1)/3),
so that V_n = G V_{n-1} is 3^n times the law of the Syracuse variable modulo 3^n.  With S(x) = 4x + 1:

    <Gf, Gh> = sum over all integers k of 4^-|k| <f o S^k, h>          (means over the residues).

Asserted (absolute 1e-10 unless said otherwise):
  1. the identity for random f, h at level 4;
  2. for f = cos(theta t) along the cycle of S at level 4, |Gf|^2/|f|^2 = p(theta), p(t) = 15/(17 - 8 cos t);
     the extreme values over the 81 frequencies are 5/3 (theta = 0) and just above 3/5 (theta nearest pi);
  3. at every level n: S is a single cycle modulo 3^(n-1), and
        E V_n^2 - E V_(n-1)^2 = sum_b (p(2 pi b/N) - 1) |F_b|^2            (relative 1e-9),
     F the Fourier transform of V_(n-1) along the cycle of S, N = 3^(n-1);
  4. the increment at n = 2 is 10/21;
  5. |F_b|^2 at b = 3 b' for V_(n-1) equals |F_b'|^2 for V_(n-2)  (so each r_j below does not depend on n);
  6. increment = sum over j <= n-1 of r_j,  r_j = sum over the b of exact order 3^j of (p - 1)|F_b|^2,
     with r_0 = 2/3 and r_1 = -4/21.
  7. the two-term functional equation  V_n(x) = V_n(2x)/2 + (3/2) [x = 2 mod 3] V_(n-1)((2x - 1)/3)
     for every x modulo 3^n  (the operator form G = (2 U^-1 - 1)^-1 A^*, U f = f(2 .), A f = f(3 . + 1)).
Printed: E V_n^2, the increment, the newest r_j, and the partial sum of r_j for j >= 2.

Usage: python3 syracuse_sibling.py [NMAX]     (default 12)
"""
import sys
import numpy as np, math
rng = np.random.default_rng(1)

def G(f, n):                      # f on Z/3^n  ->  Gf on Z/3^(n+1)
    N1 = 3 ** (n + 1); N = 3 ** n
    out = np.zeros(N1)
    zz = np.arange(N1, dtype=np.int64)
    p2 = 1
    for a in range(1, 110):
        p2 = (p2 * 2) % (3 * N1)
        t = (p2 * zz) % (3 * N1)                 # 2^a z modulo 3^(n+2)
        ok = (t % 3) == 1
        out[ok] += 3.0 * 2.0 ** -a * f[((t[ok] - 1) // 3) % N]
    return out

def cycle(N):                     # the orbit of 0 under S modulo N; asserted to be everything
    orb = np.zeros(N, dtype=np.int64); xx = 0
    for t in range(N):
        orb[t] = xx; xx = (4 * xx + 1) % N
    assert xx == 0 and len(set(orb.tolist())) == N
    return orb

def p(theta):
    return 15.0 / (17.0 - 8.0 * np.cos(theta))

# 1. bilinear identity at level n = 4
n = 4; N = 3 ** n
f = rng.standard_normal(N); h = rng.standard_normal(N)
lhs = float((G(f, n) * G(h, n)).mean())
x = np.arange(N, dtype=np.int64)
inv4 = pow(4, -1, N)
rhs = float((f * h).mean()); xf = x.copy(); xb = x.copy()
for k in range(1, 60):
    xf = (4 * xf + 1) % N                        # S^k x
    xb = ((xb - 1) * inv4) % N                   # S^-k x
    rhs += 4.0 ** -k * (float((f[xf] * h).mean()) + float((f[xb] * h).mean()))
print("1. bilinear identity, level 4, random f, h:  <Gf,Gh> = %.12f   sum_k 4^-|k| <f o S^k, h> = %.12f" % (lhs, rhs))
assert abs(lhs - rhs) < 1e-10

# 2. the norm ratio on the eigenfunctions of S
orb = cycle(N); lo, hi = 9.0, 0.0
for b in range(N):
    g = np.zeros(N); g[orb] = np.cos(2 * math.pi * b * np.arange(N) / N)
    r = float((G(g, n) ** 2).mean() / (g ** 2).mean())
    assert abs(r - p(2 * math.pi * b / N)) < 1e-10, (b, r)
    lo, hi = min(lo, r), max(hi, r)
assert abs(hi - 5 / 3) < 1e-10 and 0.6 < lo < 0.6 + 1e-3
print("2. |Gf|^2/|f|^2 = p(theta) on all 81 eigenfunctions of S at level 4: min %.6f  max %.6f   (bounds 3/5, 5/3)" % (lo, hi))

# 3-6. spectral form of the second-moment increment
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
V = np.ones(1); e_prev = 1.0; F2_prev = None; rj = {}
print(" n   E V_n^2    increment   spectral sum   newest r_j (j = n-1)   sum of r_j, j >= 2")
for n in range(1, NMAX + 1):
    Vn = G(V, n - 1)                             # V_n on Z/3^n
    e = float((Vn ** 2).mean())
    xs = np.arange(3 ** n, dtype=np.int64)                                          # 7
    fe = Vn[(2 * xs) % 3 ** n] / 2
    two = xs % 3 == 2
    fe[two] += 1.5 * V[((2 * xs[two] - 1) // 3) % 3 ** (n - 1)]
    assert np.abs(fe - Vn).max() < 1e-9 * max(1.0, float(Vn.max())), n
    Nn = 3 ** (n - 1)                            # V_(n-1) lives on Z/3^(n-1)
    F2 = np.abs(np.fft.fft(V[cycle(Nn)]) / Nn) ** 2
    b = np.arange(Nn)
    pm1 = p(2 * math.pi * b / Nn) - 1
    spec = float((pm1 * F2).sum())
    assert abs(e - e_prev - spec) < 1e-9 * e, (e - e_prev, spec)                    # 3
    if n == 2:
        assert abs(e - e_prev - 10 / 21) < 1e-10                                    # 4
    if F2_prev is not None:
        assert np.abs(F2[::3] - F2_prev).max() < 1e-10                              # 5
    new = (b % 3 != 0) if Nn > 1 else (b == 0)   # frequencies of exact order 3^(n-1)
    rj[n - 1] = float((pm1[new] * F2[new]).sum())
    assert abs(sum(rj.values()) - (e - e_prev)) < 1e-9 * e                          # 6
    if n == 1: assert abs(rj[0] - 2 / 3) < 1e-10
    if n == 2: assert abs(rj[1] + 4 / 21) < 1e-10
    print("%2d %9.5f  %9.6f   %9.6f      r_%-2d = %+.6f         %+.6f" % (
        n, e, e - e_prev, spec, n - 1, rj[n - 1], sum(v for j, v in rj.items() if j >= 2)), flush=True)
    V = Vn; e_prev = e; F2_prev = F2
print("all assertions hold to n = %d" % NMAX)
