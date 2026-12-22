import math
L3 = math.log2(3)
SMAX = 1.25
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

def run(digs, N, KMIN, KMAX):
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
    return best, maxm, len(T)

