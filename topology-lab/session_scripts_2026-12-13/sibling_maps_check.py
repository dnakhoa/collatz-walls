"""Sibling test for the automatic-word theorem: maps T(x) = x/2 or (q x + r)/2 with q odd, r = +1 or -1.
For an automatic 0/1 word w, the 2-adic point with parity word w satisfies
  -q*r^{-1} ... precisely: x = -r * sum over ones of 2^i / q^{h_i + 1}  (2-adically).
Rebuild a rational from N letters and compare with 2N letters. Also: the parity word of the
5x+1 orbit of 7 (believed divergent): subword complexity p(n) for small n, against the bound
p(n) = O(n) that every automatic word satisfies.
Usage: python3 sibling_maps_check.py N"""
import sys
from fractions import Fraction
N = int(sys.argv[1])
def tm(n):
    u = [0]
    while len(u) < n: u = [x for a in u for x in ((0, 1) if a == 0 else (1, 0))]
    return u[:n]
def pd(n):
    u = [0]
    while len(u) < n: u = [x for a in u for x in ((0, 1) if a == 0 else (0, 0))]
    return u[:n]
def test(name, w, q, r):
    M = 1 << N; invq = pow(q, -1, M); s = 0; mu = invq
    for b in w[:N]:
        if b: s = (s + mu) % M; mu = mu * 2 * invq % M
        else: mu = mu * 2 % M
    x = (-r * s) % M
    # self-check of the formula: iterate the map on the residue and compare parities
    y = x; ok = True
    for k in range(N // 2):
        b = y & 1
        if b != w[k]: ok = False; break
        y = ((q * y + r) // 2 if b else y // 2) % (1 << (N - k - 1))
    r0, r1, t0, t1 = M, x, 0, 1
    while r1.bit_length() > N // 2: qq = r0 // r1; r0, r1, t0, t1 = r1, r0 - qq * r1, t1, t0 - qq * t1
    if t1 % 2 == 0: print("%-28s q=%d r=%+d formula ok=%s: candidate has even denominator" % (name, q, r, ok)); return
    z = Fraction(r1, t1); bad = None
    for k in range(2 * N):
        b = z.numerator & 1
        if b != w[k]: bad = k; break
        z = (q * z + r) / 2 if b else z / 2
    print("%-28s q=%d r=%+d formula ok=%s: first mismatch at letter %s of %d" % (name, q, r, ok, bad, 2 * N))
u = tm(2 * N); words = {"Thue-Morse": u, "period-doubling": pd(2 * N),
    "TM through 110/011": [int(c) for a in tm(2 * N) for c in ("110", "011")[a]][:2 * N]}
for q, r in ((3, 1), (5, 1), (3, -1), (7, 1)):
    for name, w in words.items(): test(name, w, q, r)
# complexity of the 5x+1 orbit of 7 and, for comparison, of Thue-Morse
x = 7; w5 = []
for _ in range(4000): b = x & 1; w5.append(b); x = (5 * x + 1) // 2 if b else x // 2
def comp(w, n): return len({tuple(w[i:i + n]) for i in range(len(w) - n + 1)})
print("subword complexity n=4,8,12,16:  5x+1 from 7:", [comp(w5, n) for n in (4, 8, 12, 16)],
      " Thue-Morse:", [comp(u[:4000], n) for n in (4, 8, 12, 16)], " bits of x after 4000 steps:", x.bit_length())
