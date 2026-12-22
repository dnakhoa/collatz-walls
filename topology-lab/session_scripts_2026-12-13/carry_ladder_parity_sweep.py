"""Is "extra cycles only at even depth" a pattern or an accident of one map?  Sweep siblings.
Map (m, q), m = 3 or 5, q odd:  n -> n/2 (even);  (n [+]_d (s n + q))/2 (odd), s = m - 1, limited-carry addition of depth d.
For each (m, q, d): the cycles met by all starts n < N (minimum and length), with 0 and the cycles of the true map marked.
usage: carry_ladder_parity_sweep.py N dmax"""
import sys
def addd(a, b, d):
    g, p = a & b, a ^ b
    c = 0; wave = g
    for _ in range(d):
        wave <<= 1; c |= wave; wave &= p
    return p ^ c
N, dmax = int(sys.argv[1]), int(sys.argv[2])
def cycles(m, q, d):
    s = m - 1
    def T(n): return n >> 1 if n & 1 == 0 else addd(n, s * n + q, d) >> 1
    found = {}; unresolved = 0
    for n in range(1, N):
        x = n; path = []; seen = set()
        while x >= n and x not in seen and len(path) < 3000 and x.bit_length() < 200:
            seen.add(x); path.append(x); x = T(x)
        if x in seen:
            i = path.index(x); cyc = path[i:]; found[min(cyc)] = len(cyc)
        elif x >= n: unresolved += 1
    return found, unresolved
for m, q in ((3, 1), (3, 3), (3, 5), (3, 7), (3, 11), (5, 1), (5, 3)):
    true, _ = cycles(m, q, 80)
    print("map %dx+%d: cycles of the true map below %d: %s" % (m, q, N, sorted(true)), flush=True)
    for d in range(1, dmax + 1):
        f, u = cycles(m, q, d)
        extra = sorted(k for k in f if k not in true and k != 0)
        print("   d=%2d (%s): extra cycles %2d %s%s" % (d, "even" if d % 2 == 0 else "odd ", len(extra), extra[:8], ("  unresolved %d" % u) if u else ""), flush=True)
