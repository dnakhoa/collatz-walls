"""Same bound as top_bit_graph_bound.py (see its header for the derivation), vectorised, for depth D, with E
extension bits instead of 4: a node is a K-bit prefix, each of its 2^E extensions w' gives the interval
   2 T_D(n) in [3w' - lk - 2^(D+2), 3w' + 3 - lk]   in units of 2^s'  (unknown losses have g <= s', total < 2^(s'+D+2)),
and edges go to every K-bit prefix that interval can have, with weight log2(upper / (2 w')) >= psi.
h_t(v) = largest weight of a path of t edges from v; max_v h_t bounds the growth, in bits, over any t odd steps.
usage: top_bit_graph_bound2.py D K E TMAX"""
import sys, math
import numpy as np
D, K, E, TMAX = [int(x) for x in sys.argv[1:5]]
NB = K + E; NN = 1 << (K - 1); N0 = NN
best = {}                                              # chunk over nodes to bound memory
S_list = []; T_list = []; W_list = []
CH = max(1, (1 << 22) >> E)
def bitlen(x):                                         # exact for x < 2^52
    return np.floor(np.log2(x.astype(np.float64))).astype(np.int64) + 1
for c0 in range(N0, 2 * N0, CH):
    v = np.arange(c0, min(c0 + CH, 2 * N0), dtype=np.int64)
    wp = (v[:, None] << E | np.arange(1 << E, dtype=np.int64)[None, :]).ravel()
    lk = np.zeros_like(wp)
    for g in range(1, NB):
        cond = ((wp >> g) & 1 == 1) & ((wp >> (g - 1)) & 1 == 1)
        for j in range(1, D + 1):
            cond &= ((wp >> (g + j)) & 1) == (0 if j % 2 == 1 else 1)
        lk += cond.astype(np.int64) << (g + D + 1)
    hi = 3 * wp + 3 - lk; lo = 3 * wp - lk - (1 << (D + 2))
    keep = hi > 0
    if np.any(keep & (lo < 1)): sys.exit("an interval reaches 0: raise K or E")
    wp, hi, lo = wp[keep], hi[keep], lo[keep]
    w = np.log2(hi.astype(np.float64) / (2.0 * wp.astype(np.float64))) + 1e-9
    s = (wp >> E) - N0
    lo2 = lo << (K + 2); hi2 = hi << (K + 2)           # scale so every number has more than K bits
    bl, bh = bitlen(lo2), bitlen(hi2)
    pl = lo2 >> (bl - K); ph = hi2 >> (bh - K)
    for same in (True, False):
        m = (bl == bh) if same else (bl != bh)
        if not np.any(m): continue
        if same:
            span = int((ph[m] - pl[m]).max())
            for off in range(span + 1):
                mm = m & (pl + off <= ph)
                S_list.append(s[mm]); T_list.append(pl[mm] + off - N0); W_list.append(w[mm])
        else:                                          # the interval crosses a power of two
            span1 = int((2 * N0 - 1 - pl[m]).max()); span2 = int((ph[m] - N0).max())
            for off in range(span1 + 1):
                mm = m & (pl + off <= 2 * N0 - 1)
                S_list.append(s[mm]); T_list.append(pl[mm] + off - N0); W_list.append(w[mm])
            for off in range(span2 + 1):
                mm = m & (N0 + off <= ph)
                S_list.append(s[mm]); T_list.append(np.full(int(mm.sum()), off, dtype=np.int64)); W_list.append(w[mm])
src = np.concatenate(S_list); dst = np.concatenate(T_list); wt = np.concatenate(W_list)
key = src * NN + dst
o = np.lexsort((-wt, key)); key, wt = key[o], wt[o]
first = np.r_[True, key[1:] != key[:-1]]
key, wt = key[first], wt[first]; src, dst = key // NN, key % NN
starts = np.flatnonzero(np.r_[True, src[1:] != src[:-1]]); has = src[starts]
print("D=%d K=%d E=%d: %d nodes (%d with no edge: the step sends them to about 0), %d edges, largest weight %.4f"
      % (D, K, E, NN, NN - len(has), len(src), wt.max()), flush=True)
h = np.zeros(NN); best_rise = 0.0; first_neg = None
for t in range(1, TMAX + 1):
    nh = np.full(NN, -np.inf); nh[has] = np.maximum.reduceat(wt + h[dst], starts)
    h = nh; m = h.max(); best_rise = max(best_rise, m)
    if first_neg is None and m < 0: first_neg = t
    if t in (10, 100, 300, 1000, 3000) or t == TMAX:
        print("  t=%5d: max_v h_t = %+9.3f bits   (per odd step %+.4f)" % (t, m, m / t), flush=True)
print("largest max_v h_t over all t: %.3f bits; first t with max_v h_t < 0: %s" % (best_rise, first_neg))
if "--path" in sys.argv:                              # follow the best choices from the best node (h is h_TMAX)
    v = int(h.argmax()); out = []
    for _ in range(24):
        i0 = int(np.searchsorted(src, v)); i1 = int(np.searchsorted(src, v, side="right"))
        j = i0 + int(np.argmax(wt[i0:i1] + h[dst[i0:i1]]))
        out.append("%s(%+.3f)" % (bin(v + N0)[2:], wt[j])); v = int(dst[j])
    print("best path, prefix(weight of the step taken):"); print(" ".join(out))
