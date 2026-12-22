#!/usr/bin/env python3
"""Second and higher moments of the Syracuse density Z_D (ledger Section 34).

Z_D lives on the residues m = 2 + 3i modulo 3^(D+1) and satisfies
    Z_D(m) = side_D(m) + Z_D(4m)/4,     side_D(M) = s(M) * Z_{D-1}(child(M)),
    s = 3/4, child = (4M-2)/3  for M = 2 mod 9;   s = 3/2, child = (2M-1)/3  for M = 8 mod 9;   s = 0 for M = 5 mod 9.

Checked at every level (assertions, relative 1e-9):
  (1) the mean of Z_D is 1;
  (2) (16/15) E side_D^2 = E Z_{D-1}^2                (the diagonal term has coefficient exactly 1);
  (3) E Z_D^2 = E Z_{D-1}^2 + X_D,   X_D = (32/15) sum_{d>=1} 4^-d E[side_D(M) side_D(4^d M)];
  (4) X_D >= (2/7) min Z_{D-1};
  (5) E Z_D^q >= lambda(q) E Z_{D-1}^q,  lambda(q) = 3^(q-1)/(2^q - 1),  for q = 2.5, 3, 4;
  (6) the minimum of Z_D over every class modulo 27 is at most 4^8 times the minimum of Z_D at the same level
      (Z_D(m) >= 4^-j Z_D(4^j m), j < 9); the observed factor, printed, is below 10;
  (7) m_D >= 6 * 4^-27 * (largest class minimum modulo 27 at level D-1): the child form of the same inequality
      with k = 3.  The constant is tiny, so this assertion cannot fail in practice and is not evidence;
      the last printed column is the observed ratio (class minimum at level D-1) / m_D.
Printed: E Z^2, X_D, pair correlations E[side side_d]/E[s s_d], moment ratios, negative moments,
the largest class minimum relative to the minimum.

Usage: python3 syracuse_l2.py [DMAX]      (default 14; 16 needs about 4 GB and a few minutes)
"""
import sys
import numpy as np

DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 14
QS = (2.5, 3.0, 4.0)
Z = np.ones(1)
prev2 = 1.0
prevq = {q: 1.0 for q in QS}
prev_classmin = None
print(" D  min Z_D   E Z^2     X_D       (2/7)m_{D-1}  corr d=1   d=2    d=3    d=4    d=6  | ratio q=3   q=4  | E 1/Z   E 1/Z^2  E log Z | classmin/min  prev classmin/min")
for D in range(1, DMAX + 1):
    L = 3 ** D
    i = np.arange(L, dtype=np.int64)
    s = np.zeros(L)
    side = np.zeros(L)
    a = i[i % 3 == 0]
    s[a] = 0.75
    side[a] = 0.75 * Z[(4 * a // 3) % (L // 3)]
    b = i[i % 3 == 2]
    s[b] = 1.5
    side[b] = 1.5 * Z[((2 * b - 1) // 3) % (L // 3)]
    del a, b
    perm = (2 + 4 * i) % L                       # index of 4m
    m_prev = float(Z.min())
    Zn = side.copy()
    for _ in range(40):                          # Z = side + Z(4m)/4, contraction 1/4
        Zn = side + Zn[perm] / 4
    X = 0.0
    corr = {}
    sd, s0 = side, s
    for d in range(1, 26):
        sd = sd[perm]
        s0 = s0[perm]
        num = float((side * sd).mean())
        den = float((s * s0).mean())
        X += 4.0 ** -d * num
        if den > 0:
            corr[d] = num / den
    X *= 32.0 / 15.0
    X += (32.0 / 15.0) * 4.0 ** -25 * float((side ** 2).mean())        # crude cover of the tail d > 25 (below 1e-14)
    e2 = float((Zn ** 2).mean())
    assert abs(Zn.mean() - 1) < 1e-9
    assert abs((16.0 / 15.0) * float((side ** 2).mean()) - prev2) < 1e-9 * prev2
    assert abs(e2 - prev2 - X) < 1e-9 * e2, (e2, prev2, X)
    assert X >= (2.0 / 7.0) * m_prev - 1e-12
    ratios = {}
    for q in QS:
        eq = float((Zn ** q).mean())
        lam = 3 ** (q - 1) / (2 ** q - 1)
        assert eq >= lam * prevq[q] * (1 - 1e-12), (q, eq, lam * prevq[q])
        ratios[q] = eq / prevq[q]
        prevq[q] = eq
    mD = float(Zn.min())
    prev_ratio = float("nan")
    if prev_classmin is not None:                # (7): m_D >= 6 * 4^-27 * (class minimum at level D-1)
        assert mD >= 6.0 * 4.0 ** -27 * prev_classmin
        prev_ratio = prev_classmin / mD
    classmin = max(float(Zn[(i % 9) == r].min()) for r in range(9)) if D >= 3 else float("nan")
    if D >= 3:
        assert classmin <= 4.0 ** 8 * mD         # (6): same level, classes modulo 27
    prev_classmin = classmin if D >= 3 else None
    print("%2d %9.6f %8.5f %9.6f  %9.6f    %s | %7.4f %7.4f | %7.5f %8.4f %8.5f | %6.3f %6.3f" % (
        D, mD, e2, X, 2 / 7 * m_prev, " ".join("%6.4f" % corr.get(d, float("nan")) for d in (1, 2, 3, 4, 6)),
        ratios[3.0], ratios[4.0], float((1 / Zn).mean()), float((1 / Zn ** 2).mean()), float(np.log(Zn).mean()),
        classmin / mD, prev_ratio), flush=True)
    prev2 = e2
    Z = Zn
print("all identities and inequalities hold to level D = %d" % DMAX)
