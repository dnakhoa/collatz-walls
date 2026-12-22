"""Rigorous upper bound on the growth of T_3 over any run of odd steps, from the leading bits alone.
Odd step of T_3 on odd n:  2 T_3(n) = 3n + 1 - sum of 2^(g+4) over positions g where a carry is generated
(bits g and g-1 of n both 1, or g = 0) and bits g+1, g+2, g+3 of n are 0, 1, 0 (loss formula, Section 77).
Take n with leading K+4 bits w' and s' >= 1 unknown lower bits.  In units of 2^s':
   losses of patterns lying wholly in the known bits (with leading zeros above) = lk, exact;
   all other losses have g <= s' and total < 2^(s'+5) = 32 units;
   so 2 T_3(n) lies in [3w' - lk - 32, 3w' + 3 - lk] units.
Graph: nodes = K-bit prefixes; from node v, for each 4-bit extension w', an edge to every K-bit prefix the interval
can have, with weight log2(upper / (2 w')) >= psi.  If the interval reaches 0 or below, an edge to every node.
h_t(v) = largest total weight of a path of t edges from v.  max_v h_t bounds, in bits, the growth of ANY orbit of
T_3 over ANY stretch containing t odd steps (even steps only lower it), for numbers of more than K+5 bits.
usage: top_bit_graph_bound.py K TMAX"""
import sys, math
import numpy as np
K, TMAX = int(sys.argv[1]), int(sys.argv[2])
D = 3
def known_loss(wp, nb):
    """wp has nb bits (bit index 0 = lowest known bit).  Sum of 2^(g+D+1) over g >= 1 (so that g-1 is known)
    with bits g, g-1 = 1, 1 and bits g+1..g+D alternating 0,1,0 (bits above the top are 0)."""
    tot = 0
    for g in range(1, nb):
        if (wp >> g) & 1 and (wp >> (g - 1)) & 1:
            ok = True
            for j in range(1, D + 1):
                bit = (wp >> (g + j)) & 1
                if bit != (0 if j % 2 == 1 else 1): ok = False; break
            if ok: tot += 1 << (g + D + 1)
    return tot
def prefixes(lo, hi):
    """K-bit prefixes of the integers in [lo, hi] (lo >= 1), as a set; scaling by a power of two is irrelevant."""
    out = set()
    lo <<= K + 2; hi <<= K + 2
    x = lo
    while x <= hi:
        e = x.bit_length() - K
        p = x >> e; out.add(p)
        x = (p + 1) << e
    return out
N0 = 1 << (K - 1); NN = 1 << (K - 1)                  # nodes: prefixes in [2^(K-1), 2^K)
src = []; dst = []; wt = []; wild = np.full(NN, -np.inf)
for v in range(N0, 2 * N0):
    for ext in range(16):
        wp = (v << 4) | ext
        lk = known_loss(wp, K + 4)
        hi = 3 * wp + 3 - lk; lo = 3 * wp - lk - 32
        if hi <= 0: continue                           # the step sends n to (nearly) 0: no continuation needed
        w = math.log2(hi / (2 * wp)) + 1e-9
        if lo < 1:
            wild[v - N0] = max(wild[v - N0], w); continue
        for p in prefixes(lo, hi):
            src.append(v - N0); dst.append(p - N0); wt.append(w)
src = np.array(src); dst = np.array(dst); wt = np.array(wt)
o = np.lexsort((dst, src)); src, dst, wt = src[o], dst[o], wt[o]
starts = np.flatnonzero(np.r_[True, src[1:] != src[:-1]]); has = src[starts]
print("K=%d: %d nodes, %d edges, %d nodes with an edge to everything, largest edge weight %.4f, nodes with no edge %d"
      % (K, NN, len(src), int(np.sum(wild > -np.inf)), wt.max(), NN - len(has)), flush=True)
h = np.zeros(NN); best_rise = 0.0; first_neg = None
for t in range(1, TMAX + 1):
    cand = wt + h[dst]
    nh = np.full(NN, -np.inf); nh[has] = np.maximum.reduceat(cand, starts)
    nh = np.maximum(nh, wild + h.max())
    h = nh; m = h.max(); best_rise = max(best_rise, m)
    if first_neg is None and m < 0: first_neg = t
    if t in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 4000) or t == TMAX:
        print("  t=%5d: max_v h_t = %+9.3f bits   (per odd step %+.4f)" % (t, m, m / t), flush=True)
print("largest max_v h_t over all t: %.3f bits; first t with max_v h_t < 0: %s" % (best_rise, first_neg))
