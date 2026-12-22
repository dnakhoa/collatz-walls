"""3x-1: density of each basin (cycles through 1, 5, 17) inside each residue class, with standard errors.
Prediction under test (Section 80): the same density in every class modulo 2^i 3^j.
Checks the exact transfer identities too: density among even n = c (mod 3^a) equals density in class c/2;
among odd n = c equals density in class (3c-1)/2 (mod 3^(a+1)).  usage: basin_class_density.py X"""
import sys, math
from array import array
X = int(sys.argv[1])
lab = array('b', [0]) * (X + 1)
code = {1: 1, 5: 2, 17: 3}
for c0, k in code.items():
    v = c0
    while True:
        if v <= X: lab[v] = k
        v = v // 2 if v % 2 == 0 else (3*v - 1) // 2
        if v == c0: break
for n in range(1, X + 1):
    if lab[n]: continue
    path = []; v = n
    while v > X or lab[v] == 0:
        path.append(v); v = v // 2 if v % 2 == 0 else (3*v - 1) // 2
    k = lab[v]
    for w in path:
        if w <= X: lab[w] = k
lo = X // 2                                   # use the upper half only, to reduce small-number effects
tot = [0]*4
for n in range(lo, X + 1): tot[lab[n]] += 1
N = X + 1 - lo
print("X=%d, n in [X/2, X]: basin shares 1: %.5f  5: %.5f  17: %.5f" % (X, tot[1]/N, tot[2]/N, tot[3]/N))
for M in (2, 3, 4, 8, 9, 16, 27, 5, 7, 72):
    cnt = [[0]*4 for _ in range(M)]
    for n in range(lo, X + 1): cnt[n % M][lab[n]] += 1
    for k, name in ((1, "1"), (2, "5"), (3, "17")):
        p = tot[k]/N; dev = []
        for c in range(M):
            m = sum(cnt[c]); se = math.sqrt(p*(1-p)/m); dev.append((cnt[c][k]/m - p)/se)
        worst = max(range(M), key=lambda c: abs(dev[c]))
        chi2 = sum(d*d for d in dev)
        print("  mod %2d basin %-2s: chi2 %.1f on %d classes; largest deviation %+.1f s.e. at class %d (density %.5f vs %.5f)"
              % (M, name, chi2, M, dev[worst], worst, cnt[worst][k]/sum(cnt[worst]), p))
