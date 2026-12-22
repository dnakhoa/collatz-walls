"""Independent re-check of Section 186 (referee).  Method: no nearest-point search, no sigma,
no delta.  For each level k and each i < q_{k+1}, the short arc from P_i to P_{i+q_k} is swept
and every deep gap inside it is marked; a gap's mismatch set M_g(k) is the set of i marking it.
For an arc with endpoints in gaps g1, g2 the mismatches of w against its shift are exactly
M_g1 (sym. diff.) M_g2 (w_i != w_{i+q} iff an odd number of endpoints lie between P_i, P_{i+q}).
Exact integers: alpha = p/qq, a convergent of [0; d, 1 x 60], points i*p mod qq.
For each pair: required c = max over levels of the chain ratios; S = c / log2 3.
Prints per string the minimal S over pairs (S*), for windows KMIN..KMAX.
usage: indep.py N KMIN KMAX [mode] [procs] [sample_mod] [sample_res]"""
import sys, math, itertools
from multiprocessing import Pool
L3 = math.log2(3)
SMAX = 1.25
N = int(sys.argv[1]); KMIN = int(sys.argv[2]); KMAX = int(sys.argv[3])
MODE = sys.argv[4] if len(sys.argv) > 4 else 'all'
PROCS = int(sys.argv[5]) if len(sys.argv) > 5 else 4
SMOD = int(sys.argv[6]) if len(sys.argv) > 6 else 1
SRES = int(sys.argv[7]) if len(sys.argv) > 7 else 0
assert KMAX <= N - 2

def conv(a):
    p = [1, 0]; q = [0, 1]
    for x in a: p.append(x * p[-1] + p[-2]); q.append(x * q[-1] + q[-2])
    return p[1:], q[1:]          # p[k], q[k] with q[0] = 1

def req_c(B, q, Q):
    """least c for which the sorted mismatch list B in [0,Q) meets the chain (u-units)."""
    if not B: return (Q + q) / q
    r = (B[0] + q) / q
    for x, y in zip(B, B[1:]): r = max(r, (y + q) / (x + q))
    return max(r, (Q + q) / (B[-1] + q))

def run(digs):
    a = list(digs) + [1] * 60
    p, q = conv(a)
    P, QQ = p[-1], q[-1]
    n = q[N]
    pts = [(i * P) % QQ for i in range(n)]
    order = sorted(range(n), key=lambda i: pts[i])
    pos = [0] * n
    for r_, i in enumerate(order): pos[i] = r_
    # gap g = (order[g], order[g+1]) cyclically; endpoint test point inside it
    lev = []
    maxm = 0
    for k in range(KMIN, KMAX + 1):
        qk, Q = q[k], q[k + 1]
        Mg = [[] for _ in range(n)]
        for i in range(Q):
            j = i + qk
            a1, a2 = pos[i], pos[j]
            # short arc between pts[i], pts[j]
            dfw = (pts[j] - pts[i]) % QQ
            if dfw < QQ - dfw:        # forward from i to j
                lo, hi = a1, a2
            else:
                lo, hi = a2, a1
            g = lo
            while g != hi:            # gaps lo, lo+1, ..., hi-1 (cyclic)
                Mg[g].append(i)
                g = (g + 1) % n
        for g in range(n): maxm = max(maxm, len(Mg[g]))
        lev.append((qk, Q, Mg))
    # single-endpoint filter at SMAX (necessary, see report)
    c2 = (SMAX * L3) ** 2
    tup = {}
    for g in range(n):
        t = []
        okg = True
        for qk, Q, Mg in lev:
            m = Mg[g]
            if m:
                if (m[0] + qk) / qk > c2: okg = False; break
            else:
                if (Q + qk) / qk > c2: okg = False; break
            t.append(tuple(m))
        if okg: tup.setdefault(tuple(t), g)
    T = list(tup)
    best = 9.9; bestpair = None
    for x_i, x in enumerate(T):
        for y in T[x_i:]:
            s = 0.0
            for (qk, Q, _), mx, my in zip(lev, x, y):
                B = sorted(set(mx) ^ set(my))
                s = max(s, req_c(B, qk, Q) / L3)
                if s >= best: break
            if s < best: best = s; bestpair = (x, y)
    return digs, best, maxm, len(T), bestpair

if __name__ == '__main__':
    allstr = [d + (1,) for d in itertools.product((1, 2), repeat=N - 1)]   # last digit idle
    strs = [d for t, d in enumerate(allstr) if t % SMOD == SRES]
    with Pool(PROCS) as pool: res = pool.map(run, strs, chunksize=4)
    S = sorted(r[1] for r in res)
    print('N=%d levels %d..%d strings=%d maxM=%d' % (N, KMIN, KMAX, len(res), max(r[2] for r in res)))
    for thr in (1.0, 1.005, 1.01, 1.02, 1.03, 1.05, 1.07, 1.10, 1.15, 1.2):
        print('  S*<=%.3f: %d' % (thr, sum(1 for s in S if s <= thr)))
    print('  min S* = %.5f' % S[0])
    worst = sorted(res, key=lambda r: r[1])[:5]
    for r in worst: print('   ', ''.join(map(str, r[0])), '%.5f' % r[1], 'tuples', r[3])
    if MODE == 'dump':
        for r in sorted(res, key=lambda r: r[1])[:3]:
            print('    pair', r[4])
