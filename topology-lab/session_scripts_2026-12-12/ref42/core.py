import numpy as np
LMAX = 1200
# amin[t] = least a with 3^a > 2^t (exact integers)
amin = []
a = 0
for t in range(LMAX + 2):
    while 3 ** a <= 2 ** t:
        a += 1
    amin.append(a)
amin = np.array(amin, dtype=np.int64)

def ballot_counts(Lmax=LMAX):
    """Sfull[L] = number of 0/1 words of length L with 3^{a_s} > 2^s for all s<=L (exact)."""
    S = [1]
    cur = {0: 1}
    for t in range(1, Lmax + 1):
        nxt = {}
        for a, c in cur.items():
            for a2 in (a, a + 1):
                if 3 ** a2 > 2 ** t:
                    nxt[a2] = nxt.get(a2, 0) + c
        cur = nxt
        S.append(sum(cur.values()))
    return S

def gen_SK(K):
    """Brute force: all n < 2^K alive at step K. Returns (n, y=T^K(n), a)."""
    out = []
    CH = 1 << 22
    for lo in range(1, 1 << K, CH):
        n = np.arange(lo, min(lo + CH, 1 << K), dtype=np.int64)
        y = n.copy(); a = np.zeros_like(n)
        keep = np.ones(n.size, bool)
        for s in range(1, K + 1):
            o = (y & 1) == 1
            y = np.where(o, (3 * y + 1) >> 1, y >> 1)
            a = a + o
            keep &= a >= amin[s]
        out.append((n[keep], y[keep], a[keep]))
    return (np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out]),
            np.concatenate([o[2] for o in out]))

def lift_SK(K):
    """Same set as gen_SK via residue lifting: (r, y=T^k(r), a) at level k."""
    r = np.array([0], np.int64); y = np.array([0], np.int64); a = np.array([0], np.int64)
    for k in range(0, K):
        p3 = 3 ** a
        rr = np.concatenate([r, r + (1 << k)]); yy = np.concatenate([y, y + p3]); aa = np.concatenate([a, a])
        o = (yy & 1) == 1
        yy = np.where(o, (3 * yy + 1) >> 1, yy >> 1); aa = aa + o
        keep = aa >= amin[k + 1]
        r, y, a = rr[keep], yy[keep], aa[keep]
    idx = np.argsort(r)
    return r[idx], y[idx], a[idx]
