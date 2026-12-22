"""Referee check of Section 184. Exact fixed-point arithmetic mod 2^M (alpha from a deep convergent).
usage: python3 -I check184.py"""
import bisect, sys
from math import log2
M = 256; MOD = 1 << M; HALF = MOD >> 1
G = log2(3) - 1  # worst gamma

def angle(prefix, tail_len=400):
    a = list(prefix) + [2] * tail_len
    # alpha = [0; a1, a2, ...]
    p0, q0, p1, q1 = 0, 1, 1, 0  # p_{-1}... use standard: h_{-1}=1,h_{-2}=0
    hm2, hm1, km2, km1 = 0, 1, 1, 0
    for x in a:
        h = x * hm1 + hm2; kk = x * km1 + km2
        hm2, hm1, km2, km1 = hm1, h, km1, kk
    A = (hm1 << M) // km1  # alpha*2^M, alpha = h/k (here h/k = [0;a..] since we started with a0=0 implicitly?)
    return a, A

def convergents(a, n):
    q = [1]; qm1 = 0
    for x in a[:n]:
        q.append(x * q[-1] + qm1); qm1 = q[-2]
    return q  # q[0]=1, q[j]=q_j

def build(prefix, nlev=40):
    a, _ = angle(prefix)
    # alpha = 1/(a1 + 1/(a2 + ...)): compute via backward recursion as fraction
    num, den = 1, 0  # value = inf
    for x in reversed(a):
        num, den = x * num + den, num  # value = x + 1/value
    # now num/den = [a1; a2, ...], alpha = den/num
    A = (den << M) // num
    q = convergents(a, 40)
    return a, A, q

def sd(qj, A):
    d = (qj * A) % MOD
    return (1, d) if d < HALF else (-1, MOD - d)

def mismatch_indices(A, q, j, mids, cache):
    """index of P_i (i<q_{j+1}) in the arc of length delta_j on side -sigma of e, or None."""
    Q = q[j + 1]; sig, dl = sd(q[j], A)
    if Q not in cache:
        srt = sorted(((i * A) % MOD, i) for i in range(Q)); cache[Q] = ([x for x, _ in srt], [i for _, i in srt])
    xs, ids = cache[Q]; out = []
    for e in mids:
        if sig == 1:
            t = bisect.bisect_left(xs, e) - 1; x = xs[t]; dist = (e - x) % MOD
        else:
            t = bisect.bisect_right(xs, e) % Q; x = xs[t]; dist = (x - e) % MOD
        out.append(ids[t] if dist < dl else None)
    return out

def check_structure(A, q, a, j):
    """Item 3: gap structure at level j (N=q_{j+1} points) and the cut by points q_{j+1}..q_{j+2}-1."""
    qq, Q, Q2 = q[j], q[j + 1], q[j + 2]
    sig, dk = sd(qq, A); sig1, dk1 = sd(Q, A)
    errs = []
    if sig1 != -sig: errs.append('sigma not alternating')
    pos = {i: (i * A) % MOD for i in range(Q2)}
    srt = sorted((pos[i], i) for i in range(Q))
    srt2 = sorted((pos[i], i) for i in range(Q2)); xs2 = [x for x, _ in srt2]
    nshort = nlong = 0
    for t in range(Q):
        (x1, i1), (x2, i2) = srt[t], srt[(t + 1) % Q]
        L = (x2 - x1) % MOD
        # ends: '-sigma end' and '+sigma end'
        lo, hi = (i1, i2) if sig == 1 else (i2, i1)  # lo = -sigma end, hi = +sigma end
        # new points strictly inside
        s = bisect.bisect_right(xs2, x1); inside = []
        u = s
        while True:
            xx, ii = srt2[u % Q2]
            if (xx - x1) % MOD >= L or (xx - x1) % MOD == 0: break
            inside.append(ii); u += 1
        def dist_from_hi(ii):
            return (pos[hi] - pos[ii]) % MOD if sig == 1 else (pos[ii] - pos[hi]) % MOD
        if L == dk:
            nshort += 1
            if not (hi == lo + qq and lo < Q - qq): errs.append(('short idx', lo, hi))
            if inside != [lo + qq + Q] or dist_from_hi(lo + qq + Q) != dk1: errs.append(('short cut', lo, inside))
        elif L == dk + dk1:
            nlong += 1; y = hi
            if not (y < qq and lo == y + Q - qq): errs.append(('long idx', lo, hi))
            if sorted(inside) != sorted([y + Q, y + 2 * Q]) or dist_from_hi(y + Q) != dk1 or dist_from_hi(y + 2 * Q) != 2 * dk1:
                errs.append(('long cut', y, inside))
        else:
            errs.append(('length', L))
    return nshort, nlong, errs

def run_angle(name, prefix, ks, structure_levels, window_ks):
    a, A, q = build(prefix)
    print('== %s  a=%s...  q=%s' % (name, a[:8], q[:12]))
    for j in structure_levels:
        ns, nl, errs = check_structure(A, q, a, j)
        print('  structure level %d (a_{j+1}=%d,a_{j+2}=%d): short %d (expect %d), long %d (expect %d), errors %d %s' % (
            j, a[j], a[j + 1], ns, q[j + 1] - q[j], nl, q[j], len(errs), errs[:2]))
    for k in ks:
        N = q[k + 4]
        deep = sorted((i * A) % MOD for i in range(N))
        mids = [(deep[t] + deep[t + 1]) // 2 for t in range(N - 1)] + [((deep[-1] + MOD + deep[0]) // 2) % MOD]
        cache = {}
        m = [mismatch_indices(A, q, k + d, mids, cache) for d in range(3)]
        # transitions check (item 3 formulas) for points present at k and k+1
        bad = 0
        two = [n for n in range(N) if m[0][n] is not None and m[1][n] is not None]
        three = [n for n in two if m[2][n] is not None]
        three_nl = [n for n in three if all(m[d][n] <= 1.56 * q[k + d] for d in range(3))]
        two_nl = [n for n in two if all(m[d][n] <= 1.56 * q[k + d] for d in range(2))]
        mn1 = min(m[1][n] for n in two); mn2 = min(m[2][n] for n in three)
        mn1nl = min(m[1][n] for n in two_nl); mn2nl = min(m[2][n] for n in three_nl)
        print('  k=%d gaps=%d | 2-level: min idx_{k+1}=%d (q_k=%d) [non-late %d] | 3-level: min idx_{k+2}=%d (q_k+q_{k+1}=%d) [non-late %d] u=%.6f gamma=%.6f margin*q_{k+2}=%.1f' % (
            k, N, mn1, q[k], mn1nl, mn2, q[k] + q[k + 1], mn2nl, mn2 / q[k + 2], G, mn2 - G * q[k + 2]))
    # adversarial pair search on windows
    for (k0, W) in window_ks:
        N = q[k0 + W + 1]
        deep = sorted((i * A) % MOD for i in range(N))
        mids = [(deep[t] + deep[t + 1]) // 2 for t in range(N - 1)] + [((deep[-1] + MOD + deep[0]) // 2) % MOD]
        cache = {}
        m = [mismatch_indices(A, q, k0 + d, mids, cache) for d in range(W)]
        for slack in (0.0, 0.001, 0.01):
            masks = {}
            for n in range(N):
                ok = True; mask = 0
                for d in range(W):
                    v = m[d][n]; qq = q[k0 + d]
                    if v is None or v > ((1 + G) ** 2 - 1) * qq * (1 + slack) + 1: ok = False; break
                    if v <= G * qq * (1 + slack) + 1: mask |= 1 << d
                if ok: masks[mask] = masks.get(mask, 0) + 1
            full = (1 << W) - 1
            ks_ = list(masks)
            pairs = [(x, y) for x in ks_ for y in ks_ if x <= y and (x | y) == full]
            print('  window k=%d..%d (q up to %d, gaps %d) slack %.3f: admissible endpoint masks %s -> covering pairs %d' % (
                k0, k0 + W - 1, q[k0 + W - 1], N, slack, {bin(x)[2:].zfill(W)[::-1]: c for x, c in sorted(masks.items())}, len(pairs)))

if __name__ == '__main__':
    which = sys.argv[1]
    if which == 'silver':
        run_angle('sqrt2-1', [], ks=range(3, 11), structure_levels=[3, 5, 8, 10], window_ks=[(8, 3), (9, 3), (10, 3), (7, 4), (8, 4), (9, 4), (6, 5), (7, 5), (8, 5)])
    elif which == 'p1':
        run_angle('[0;3,1,2,2,...]', [3, 1], ks=range(3, 11), structure_levels=[1, 2, 5, 9], window_ks=[(8, 3), (9, 3), (7, 4), (8, 4), (6, 5), (7, 5)])
    elif which == 'p2':
        run_angle('[0;1,1,5,2,2,...]', [1, 1, 5], ks=range(4, 12), structure_levels=[1, 2, 3, 6, 10], window_ks=[(9, 3), (10, 3), (8, 4), (9, 4), (7, 5), (8, 5)])
