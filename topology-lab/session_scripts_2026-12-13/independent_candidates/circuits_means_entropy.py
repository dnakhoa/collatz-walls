"""Tests for candidates C2', C3, C4. Parameters fixed before running.

C2' (circuit budget): cycles of x/2,(3x+d)/2 for |d|<=199, gcd(d,6)=1, starts 1..3000 coprime to d
    (same finder as cyclo_lift_test.py). m = number of circuits (maximal runs 1^a 0^b, cyclically).
    Report max m per |d|-bucket and max m/log2|d|. Hypothesis: m <= A log2|d| + B with B <= 91.
C3 (invariant means with nonnegative drift): segments x0 = 2^j - 1, j = 10..60, first j steps;
    report odd fraction on the segment (a fair-coin-or-less mean needs <= log_3 2 = 0.6309).
C4 (entropy threshold H(log_3 2) = 0.9499): 5x+1 orbits of 7, 9, 13 (escape) for 30000 steps,
    empirical 8-block entropy per symbol on steps 2000..30000.
"""
import math, sys
from math import gcd
from collections import Counter

def T(x, d):
    return x // 2 if x % 2 == 0 else (3 * x + d) // 2

def find_cycles(d, X=3000):
    cyc = {}
    for x0 in range(1, X + 1):
        if gcd(x0, d) != 1:
            continue
        seen = set(); x = x0; i = 0
        while x not in seen and i < 100000 and abs(x) < 10**40:
            seen.add(x); x = T(x, d); i += 1
        if x in seen:
            c = [x]; y = T(x, d)
            while y != x:
                c.append(y); y = T(y, d)
            m = min(c, key=abs)
            if gcd(m, d) == 1 and m != 0:
                cyc[m] = c
    return cyc

def circuits(c):
    w = [v & 1 for v in c]
    n = len(w)
    return sum(1 for i in range(n) if w[i] == 0 and w[(i + 1) % n] == 1) or (1 if any(w) else 0)

best = {}
allr = []
for D in range(1, 200, 2):
    if D % 3 == 0:
        continue
    for d in (D, -D):
        for m0, c in find_cycles(d).items():
            mc = circuits(c)
            allr.append((D, d, m0, len(c), mc))
            if mc > best.get(D, (0,))[0]:
                best[D] = (mc, d, m0, len(c))
print("C2': cycles", len(allr))
print("C2': max circuits by |d| bucket:")
for lo, hi in [(1, 1), (5, 25), (29, 61), (65, 125), (127, 199)]:
    sel = [r for r in allr if lo <= r[0] <= hi]
    if sel:
        r = max(sel, key=lambda r: r[4])
        print("   |d| in [%d,%d]: max m = %d (d=%d, xmin=%d, n=%d)" % (lo, hi, r[4], r[1], r[2], r[3]))
rat = max((r for r in allr if r[0] > 1), key=lambda r: r[4] / math.log2(r[0]))
print("C2': max m/log2|d| = %.2f at d=%d xmin=%d n=%d m=%d" % (rat[4] / math.log2(rat[0]), rat[1], rat[2], rat[3], rat[4]))

# C3
fr = []
for j in (10, 20, 40, 60):
    x = 2**j - 1; odd = 0
    for _ in range(j):
        odd += x & 1; x = T(x, 1)
    fr.append((j, odd / j))
print("C3: odd fraction on first j steps from 2^j-1:", fr)

# C4
def H(p):
    return 0 if p in (0, 1) else -p * math.log2(p) - (1 - p) * math.log2(1 - p)
print("C4: H(log_3 2) = %.4f" % H(math.log(2, 3)))
for x0 in (7, 9, 13):
    x = x0; w = []
    for i in range(30000):
        w.append(x & 1); x = T(x, 1) if False else (x // 2 if x % 2 == 0 else (5 * x + 1) // 2)
    w = w[2000:]
    L = 8
    cnt = Counter(tuple(w[i:i + L]) for i in range(len(w) - L))
    tot = sum(cnt.values())
    h = -sum(v / tot * math.log2(v / tot) for v in cnt.values()) / L
    print("C4: 5x+1 start %d: ones freq %.4f, 8-block entropy/symbol %.4f, log2 x_end %.0f" % (x0, sum(w) / len(w), h, math.log2(x)))
