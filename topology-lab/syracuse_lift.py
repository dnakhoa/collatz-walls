#!/usr/bin/env python3
"""How the Syracuse density changes over one more 3-adic digit (ledger Section 34, item 9).

Coordinates of Section 32: residues m = 2 + 3i, Z_D = G^D 1 on the residues modulo 3^(D+1).
For a node x of class c (x = 2 + 3c mod 9) put b_0(x) = A w^c, A = (1 + 3 sqrt(3) i)/14, w = exp(2 pi i/3), so that
Z_1(x) - 1 = 2 Re b_0(x).  Let T be G with a complex conjugation on the class-8 children:
    (T b)(m) = sum_j 4^-j [ 3/4 b(ch M) if M = 4^j m is of class 2,   3/2 conj(b(ch M)) if M is of class 8 ],
and B_D = T^D b_0, a function on the residues modulo 3^(D+2).

Asserted at every level (absolute 1e-9):
  (1) Z_(D+1)(m) - Z_D(m) = 2 Re B_D(m)                  for every m modulo 3^(D+2);
  (2) B_D(m + t 3^(D+1)) = w^t B_D(m)                    (the class lock: one digit turns B by a cube root of 1);
  (3) E (Z_(D+1) - Z_D)^2 = 2 E |B_D|^2                  (so X_(D+1) = 2 E|B_D|^2);
  (4) the smallest lift is between Z_D - 2|B_D| and Z_D - |B_D|, and 2|B_D| <= (2/sqrt 7) Z_D.
  (5) E|Z_(D+1) - Z_D| falls strictly with D (the operator strictly contracts mean-zero functions in L1).
Printed: the mean of the relative spread f = sqrt(2)|B_D|/Z_D, and, for the residues with Z_D below 1.05, 1.2, 2 and
4 times the minimum, the largest relative drop 1 - (smallest lift)/Z_D.

Usage: python3 syracuse_lift.py [DMAX]     (default 12)
"""
import sys
import numpy as np

DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
W = np.exp(2j * np.pi / 3)
A = (1 + 3j * np.sqrt(3)) / 14

def step(f, n, conj8):                # f on indices modulo 3^(n-1)  ->  on indices modulo 3^n
    L = 3 ** n
    i = np.arange(L, dtype=np.int64)
    side = np.zeros(L, dtype=f.dtype)
    a = i[i % 3 == 0]
    side[a] = 0.75 * f[(4 * a // 3) % (L // 3)]
    b = i[i % 3 == 2]
    v = f[((2 * b - 1) // 3) % (L // 3)]
    side[b] = 1.5 * (np.conj(v) if conj8 else v)
    perm = (2 + 4 * i) % L
    out = side.copy()
    for _ in range(40):
        out = side + out[perm] / 4
    return out

Z = np.ones(1)                                        # Z_0 on indices modulo 1
B = A * W ** np.arange(3)                             # B_0 on indices modulo 3 (class c = index)
print(" D   min Z_D    m_(D+1)/m_D   mean f   E|Z_(D+1)-Z_D|   largest relative drop for Z_D/min < 1.05    1.2      2        4")
l1prev = None
for D in range(0, DMAX + 1):
    Zn = step(Z, D + 1, False)                        # Z_(D+1), indices modulo 3^(D+1)
    L = 3 ** D
    assert np.abs(Zn - np.tile(Z, 3) - 2 * B.real).max() < 1e-9                       # (1)
    lifts = B.reshape(3, L)
    assert np.abs(lifts[1] - W * lifts[0]).max() < 1e-9 and np.abs(lifts[2] - W * W * lifts[0]).max() < 1e-9   # (2)
    assert abs(((Zn - np.tile(Z, 3)) ** 2).mean() - 2 * (np.abs(B) ** 2).mean()) < 1e-9          # (3)
    absB = np.abs(lifts[0])
    low = Zn.reshape(3, L).min(axis=0)
    assert (low >= Z - 2 * absB - 1e-9).all() and (low <= Z - absB + 1e-9).all()      # (4)
    assert (2 * absB <= 2 / np.sqrt(7) * Z + 1e-9).all()
    l1 = float(np.abs(Zn - np.tile(Z, 3)).mean())                                     # (5) E|Z_(D+1) - Z_D| falls strictly
    assert l1prev is None or l1 < l1prev
    l1prev = l1
    if D >= 3:
        m = Z.min(); q = Z / m; drop = 1 - low / Z
        print("%2d  %9.6f   %8.4f     %7.4f   %8.5f   %s" % (D, m, Zn.min() / m, float((np.sqrt(2) * absB / Z).mean()), l1,
              "                         " + "  ".join("%7.4f" % drop[q < c].max() for c in (1.05, 1.2, 2.0, 4.0))), flush=True)
    Z, B = Zn, step(B, D + 2, True)
print("all assertions hold to D = %d" % DMAX)
