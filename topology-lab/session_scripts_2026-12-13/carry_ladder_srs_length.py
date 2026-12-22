"""Longest derivation of the depth-d rewriting system from <w>, w of L bits, and how often each rule fires on it.
Uses T_d directly: an odd step on a string of length L costs L+1 rule uses (start, L-1 sweeps, end), plus strips.
usage: carry_ladder_srs_length.py d Lmax"""
import sys, math
from carry_ladder import T
d, Lmax = int(sys.argv[1]), int(sys.argv[2])
prev = None
for L in range(4, Lmax + 1):
    best = (0, 0, 0, 0)
    for n in range(1 << (L - 1), 1 << L):
        x = n; cost = 0; ev = 0; od = 0
        while x > 1:
            if x & 1: cost += x.bit_length() + 1; od += 1; x = T(x, d)
            else: cost += 1; ev += 1; x >>= 1
            if od + ev > 100000: cost = -1; break
        if cost > best[0]: best = (cost, n, ev, od)
    slope = "" if not prev else " local exponent %.2f" % (math.log(best[0] / prev) / math.log(L / (L - 1)))
    print("L=%2d longest derivation about %6d steps (n=%d: %d even, %d odd steps)%s" % (L, best[0], best[1], best[2], best[3], slope), flush=True)
    prev = best[0]
