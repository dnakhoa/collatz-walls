"""Reproducible checks for Section 39 of OPEN_BARRIER.md (Axiom X and its relatives).

Nothing here proves anything about the conjecture. Each check recomputes a number
quoted in the ledger, exhaustively, and asserts it. Run:

    python3 capped_run.py 5 600 python3 axiom_x_checks.py

A few seconds; well under 1 GB.
"""
import math
from itertools import combinations

import numpy as np

L3 = math.log2(3)
TH = math.log(2) / math.log(3)
FAILS = []
COUNT = [0]


def check(name, cond, detail=""):
    COUNT[0] += 1
    print(("PASS " if cond else "FAIL ") + name + (" : " + str(detail) if detail != "" else ""))
    if not cond:
        FAILS.append(name)


def lift(c, kmax):
    """Survivor sets S_K (coefficient stopping time > K) by lifting, K = 1..kmax.

    Yields (K, r, y, a): least residues mod 2^K, y = T^K(r), a = odd steps."""
    r = np.array([1], dtype=np.int64)
    y = np.array([(3 + c) // 2], dtype=np.int64)
    a = np.array([1], dtype=np.int64)
    for K in range(1, kmax + 1):
        yield K, r, y, a
        p3 = 3 ** a
        out = []
        for yy, rr in ((y, r), (y + p3, r + (1 << K))):
            o = (yy & 1) == 1
            y1 = np.where(o, (3 * yy + c) >> 1, yy >> 1)
            a1 = a + o
            keep = (a1 * L3) > K + 1
            out.append((rr[keep], y1[keep], a1[keep]))
        r = np.concatenate([out[0][0], out[1][0]])
        y = np.concatenate([out[0][1], out[1][1]])
        a = np.concatenate([out[0][2], out[1][2]])


# ---- items 13, 14: survivor counts, one-step identities, next-parity balance, mirror
KMAX = 28
size, low, lowodd, w1 = {}, {}, {}, {}
store = {}
for K, r, y, a in lift(1, KMAX):
    tight = ~((a * L3) > K + 1)
    size[K] = r.size
    low[K] = int(tight.sum())
    lowodd[K] = int((tight & ((y & 1) == 1)).sum())
    if K in (24, 26):
        store[K] = np.sort(r)
lowodd_m = {}
for K, r, y, a in lift(-1, KMAX):
    tight = ~((a * L3) > K + 1)
    lowodd_m[K] = int((tight & ((y & 1) == 1)).sum())
    check_size = r.size == size[K]
    if not check_size:
        FAILS.append("sibling size %d" % K)

check("sizes |S_K| at K=14,17,20,23,24,26", [size[k] for k in (14, 17, 20, 23, 24, 26)] == [734, 4228, 27328, 168807, 286581, 1037374])
check("|S_{K+1}| = 2|S_K| - |Low_K| for K<28", all(size[K + 1] == 2 * size[K] - low[K] for K in range(1, KMAX)))
zs = {K: (lowodd[K] - low[K] / 2) / math.sqrt(low[K] / 4) for K in range(17, KMAX + 1) if low[K] > 0}
check("next-parity imbalance over tight survivors within 1.5 sd, K=17..28", max(abs(v) for v in zs.values()) < 1.5, {k: round(v, 2) for k, v in zs.items()})
check("3x-1 is the exact mirror: LowOdd_- = Low - LowOdd_+", all(lowodd_m[K] == low[K] - lowodd[K] for K in range(2, KMAX + 1)))

# ---- items 8, 13: W(K,j) against the model and the trivial ceiling, K+j = 26
S26 = store[26]
rows = []
for j in (1, 2, 4, 6, 8, 10, 12, 13):
    w = int(np.searchsorted(S26, 1 << (26 - j)))
    rows.append((j, round(w / (S26.size / 2 ** j), 3), round(size[26 - j] / (S26.size / 2 ** j), 3)))
check("W(26-j,j)/model within 4% of 1 up to j=13", all(abs(x[1] - 1) < 0.04 for x in rows), rows)
check("trivial ceiling at j=13 is below 3", rows[-1][2] < 3)
check("W(K,1) = |S_K| - |Low_K| + |LowOdd_K| at K=25", int(np.searchsorted(S26, 1 << 25)) == size[25] - low[25] + lowodd[25])

# ---- item 8: Fourier side at K'=24
S24 = store[24]
ind = np.zeros(1 << 24)
ind[S24] = 1.0
F = np.abs(np.fft.rfft(ind))
mx = F[1:(1 << 12) + 1].max()
check("K'=24: max |M(l)|, 0<l<=2^12, is 13.0 sqrt|S| (exponent about 0.70)", abs(mx / math.sqrt(S24.size) - 13.03) < 0.05, round(float(mx / math.sqrt(S24.size)), 2))
check("K'=24: |M(l)| < sqrt|S| for l<=8", F[1:9].max() < math.sqrt(S24.size), round(float(F[1:9].max() / math.sqrt(S24.size)), 3))
del ind, F

# ---- item 4: Axiom X counts for 3x+1 and its failure for 3x-1, J = 20
J = 20
for c in (1, -1):
    n = np.arange(1, 1 << J, dtype=np.int64)
    y = n.copy()
    k = np.zeros(n.size, dtype=np.int64)
    res = []
    for g in range(1, 9):
        for _ in range(J):
            o = (y & 1) == 1
            y = np.where(o, (3 * y + c) >> 1, y >> 1)
            k += o
        m = math.ceil(TH * g * J)
        model = 2 ** J * sum(math.comb(g * J, i) for i in range(m, g * J + 1)) / 2 ** (g * J)
        res.append(int((k >= m).sum()) / model)
    if c == 1:
        check("3x+1, J=20: count/model <= 1.2 for g=1..8", max(res) <= 1.2, [round(x, 2) for x in res])
    else:
        check("3x-1, J=20: count/model exceeds 100 by g=8 (X false)", res[-1] > 100, [round(x, 1) for x in res])

# ---- item 12: carries modulo the cycle denominator
def carries(t, a):
    idx = np.array(list(combinations(range(t), a)), dtype=np.int64)
    return ((1 << idx) * (3 ** np.arange(a - 1, -1, -1, dtype=np.int64))).sum(axis=1)


zero = {}
for sign, t, a in ((1, 6, 3), (1, 16, 10), (1, 20, 12), (-1, 9, 6), (-1, 11, 7), (-1, 17, 11)):
    D = sign * (2 ** t - 3 ** a)
    cnt = np.bincount(carries(t, a) % D, minlength=D)
    zero[(sign, t, a)] = int(cnt[0])
check("zero residue holds exactly the known cycles", zero == {(1, 6, 3): 2, (1, 16, 10): 0, (1, 20, 12): 0, (-1, 9, 6): 3, (-1, 11, 7): 11, (-1, 17, 11): 0}, zero)

# ---- item 17: low odd Fourier coefficients of a full type class
m, b = 20, 13
M = 1 << (m + 1)
n = np.arange(M, dtype=np.int64)
y = n.copy()
pc = np.zeros(M, dtype=np.int64)
for i in range(m + 1):
    o = y & 1
    if i < m:
        pc += o
    else:
        last = o.copy()
    y = np.where(o == 1, (3 * y + 1) >> 1, y >> 1)
A = ((pc == b) & (last == 1)).astype(np.float64)
FA = np.abs(np.fft.rfft(A))
ratio = max(FA[l] for l in range(1, 64, 2)) / math.sqrt(A.sum())
check("type class m=20, b=13: |A^(l)| <= 3 sqrt|A| for odd l<=63", A.sum() == 77520 and ratio < 3, round(float(ratio), 2))

# ---- item 11: 2^b + 1 makes exactly b/2 odd steps in b steps
ok = True
for bb in (10, 20, 40, 80, 160):
    v, kk = (1 << bb) + 1, 0
    for _ in range(bb):
        if v & 1:
            v, kk = (3 * v + 1) >> 1, kk + 1
        else:
            v >>= 1
    ok &= kk == bb // 2 and v in (3 ** (bb // 2) + 1, 3 ** (bb // 2) + 2)
check("2^b+1 makes b/2 odd steps and lands on 3^(b/2)+1 or +2", ok)

# ---- item 22: effective X with no cap on the number of steps
LMAX = 400
SB = [1]
cur = {0: 1}
for t in range(1, LMAX + 1):
    nxt = {}
    for a_, c_ in cur.items():
        for a2 in (a_, a_ + 1):
            if 3 ** a2 > 2 ** t:
                nxt[a2] = nxt.get(a2, 0) + c_
    cur = nxt
    SB.append(sum(cur.values()))
check("ballot DP reproduces |S_24| and |S_26|", SB[24] == 286581 and SB[26] == 1037374)
KM = 20
sig = [0] * (1 << KM)
for i in range(1, 1 << KM):
    v, aa, tt = i, 0, 0
    while True:
        tt += 1
        if v & 1:
            v, aa = (3 * v + 1) >> 1, aa + 1
        else:
            v >>= 1
        if 3 ** aa < 2 ** tt:
            break
    sig[i] = tt
sig = np.array(sig)
sup = {}
for K in range(4, KM + 1):
    sk = np.sort(sig[1:1 << K])
    uniq, first = np.unique(sk, return_index=True)
    sup[K] = max([(sk.size - f) * 2.0 ** (int(u) - 1 - K) / SB[int(u) - 1] for u, f in zip(uniq, first) if u - 1 >= K] + [0.0])
check("sup over all j of W(K,j) 2^j/|S_{K+j}|: 25.57 at K=5 (n=27), below 1.2 for K=13..20",
      abs(sup[5] - 25.57) < 0.01 and max(sup[K] for K in range(13, KM + 1)) < 1.2, {k: round(v, 2) for k, v in sup.items()})
check("largest coefficient stopping time below 2^20 is 183 at n=1027431", int(sig.max()) == 183 and int(sig.argmax()) == 1027431)

# ---- item 23: 26 bits, following only the survivors; the glide record 63728127 outlives the model
r26 = y26 = a26 = None
for K, r, y, a in lift(1, 26):
    if K == 26:
        r26, y26, a26 = r.copy(), y.copy(), a.copy()
t, best, last = 26, 1.0, None
while r26.size:
    t += 1
    assert int(y26.max()) < (1 << 60)
    o = (y26 & 1) == 1
    y26 = np.where(o, (3 * y26 + 1) >> 1, y26 >> 1)
    a26 = a26 + o
    keep = (a26 * L3) > t
    if not keep.any():
        last = (t, int(r26[0]))
    r26, y26, a26 = r26[keep], y26[keep], a26[keep]
    if r26.size:
        best = max(best, r26.size * 2.0 ** (t - 26) / SB[t])
check("K=26: sup_j R = 4.80; last survivor 63728127 drops at step 376 (model threshold 333)",
      abs(best - 4.798) < 0.01 and last == (376, 63728127), (round(best, 3), last))

# ---- item 26: the telescoping identity, in exact arithmetic
from fractions import Fraction


def telescoping(K, j):
    Lp = K + j
    N = {Lp: {a_: 1 for a_ in range(Lp + 1) if 3 ** a_ > 2 ** Lp}}
    for L in range(Lp - 1, K - 1, -1):
        N[L] = {a_: N[L + 1].get(a_, 0) + N[L + 1].get(a_ + 1, 0) for a_ in range(L + 1) if 3 ** a_ > 2 ** L}
    for KK, r, y, a in lift(1, K):
        if KK == K:
            r, y, a = r.copy(), y.copy(), a.copy()
    model = Fraction(sum(N[K].get(int(x), 0) for x in a), 2 ** j)
    total, t = Fraction(0), K
    for _ in range(j):
        o = (y & 1) == 1
        for av in np.unique(a):
            m = a == av
            D = Fraction(int(o[m].sum()) - int((~o[m]).sum()), 2)
            total += D * Fraction(N[t + 1].get(int(av) + 1, 0) - N[t + 1].get(int(av), 0), 2 ** (Lp - t - 1))
        t += 1
        y = np.where(o, (3 * y + 1) >> 1, y >> 1)
        a = a + o
        keep = (a * L3) > t
        r, y, a = r[keep], y[keep], a[keep]
    return Fraction(r.size) - model == total and model == Fraction(SB[Lp], 2 ** j)


check("W(K,j) - 2^-j|S_{K+j}| = sum of weighted parity imbalances, exactly, at (K,j) = (16,20), (20,40), (22,90)",
      telescoping(16, 20) and telescoping(20, 40) and telescoping(22, 90))

# ---- item 10(a): type-chain ratios over two and three blocks, J = 16, upper types
def blocks(Jb, c, g):
    n = np.arange(1, 1 << Jb, dtype=np.int64)
    y = n.copy()
    out = []
    for _ in range(g):
        k = np.zeros(n.size, dtype=np.int64)
        for _ in range(Jb):
            o = (y & 1) == 1
            y = np.where(o, (3 * y + c) >> 1, y >> 1)
            k += o
        out.append(k)
    return out


Jb = 16
ks = blocks(Jb, 1, 3)
pm = [math.comb(Jb, i) / 2 ** Jb for i in range(Jb + 1)]
c2 = np.bincount(ks[0] * (Jb + 1) + ks[1], minlength=(Jb + 1) ** 2)
r2 = max(c2[i * (Jb + 1) + j] / (2 ** Jb * pm[i] * pm[j]) for i in range(8, 17) for j in range(8, 17) if 2 ** Jb * pm[i] * pm[j] >= 20)
mth = math.ceil(TH * Jb)
corner = int(((ks[0] >= mth) & (ks[1] >= mth) & (ks[2] >= mth)).sum())
check("type chain, J=16: two-block ratio 1.61 on upper types; three blocks all above theta J: 52 (model 76)",
      abs(r2 - 1.61) < 0.01 and corner == 52, (round(float(r2), 2), corner))

# ---- item 20: 5x+1, J = 12, the lower-tail count meets a floor of basin members
TH5 = math.log(2) / math.log(5)
N5 = 1 << 12
vs, kk5, res5 = list(range(N5)), [0] * N5, []
for g in range(1, 11):
    for i in range(1, N5):
        v, k = vs[i], kk5[i]
        for _ in range(12):
            if v & 1:
                v, k = (5 * v + 1) >> 1, k + 1
            else:
                v >>= 1
        vs[i], kk5[i] = v, k
    res5.append(sum(1 for i in range(1, N5) if kk5[i] <= math.floor(TH5 * g * 12)))
cyc5 = set()
for s0 in (1, 13, 17):
    v = s0
    for _ in range(40):
        cyc5.add(v)
        v = (5 * v + 1) >> 1 if v & 1 else v >> 1
on5 = sum(1 for i in range(1, N5) if vs[i] in cyc5)
check("5x+1, J=12: counts 1585, ..., 420 at g=1..10 and 407 starts on a known cycle",
      res5[0] == 1585 and res5[-1] == 420 and on5 == 407, (res5, on5))

# ---- item 27: standardised imbalances over all (step, odd count) classes, K = 24
for KK, r, y, a in lift(1, 24):
    if KK == 24:
        r, y, a = r.copy(), y.copy(), a.copy()
t, zz = 24, []
for _ in range(100):
    o = (y & 1) == 1
    for av in np.unique(a):
        m_ = a == av
        cz = int(m_.sum())
        if cz >= 30:
            zz.append((2 * int(o[m_].sum()) - cz) / math.sqrt(cz))
    t += 1
    y = np.where(o, (3 * y + 1) >> 1, y >> 1)
    a = a + o
    keep = (a * L3) > t
    r, y, a = r[keep], y[keep], a[keep]
zz = np.array(zz)
check("K=24, 100 steps: class imbalances have mean z^2 in [0.7, 1.3] and max |z| < 4.5",
      0.7 < float((zz ** 2).mean()) < 1.3 and float(np.abs(zz).max()) < 4.5, (zz.size, round(float((zz ** 2).mean()), 3), round(float(np.abs(zz).max()), 2)))

# ---- item 29: the next-parity sign as a 3-adic character expansion (exact identity on residues)
q = 3 ** 5
xs = np.arange(q)
xi = np.arange(q)
coef = 2 / (q * (1 + np.exp(-2j * np.pi * xi / q)))
recon = (coef[None, :] * np.exp(2j * np.pi * np.outer(xs, xi) / q)).sum(axis=1)
check("(-1)^x = sum_xi c_xi e(xi x/q) on 0..q-1 for q = 3^5", float(np.abs(recon - (1 - 2 * (xs & 1))).max()) < 1e-9)

# ---- item 35: long-lived starts up to 62 bits against the X' limit
SL = [1]
cur = {0: 1}
for t in range(1, 1300):
    nxt = {}
    for a_, c_ in cur.items():
        for a2 in (a_, a_ + 1):
            if 3 ** a2 > 2 ** t:
                nxt[a2] = nxt.get(a2, 0) + c_
    cur = nxt
    SL.append(sum(cur.values()))


def tau(v):
    aa = tt = 0
    while True:
        tt += 1
        if v & 1:
            v, aa = (3 * v + 1) >> 1, aa + 1
        else:
            v >>= 1
        if 3 ** aa < 2 ** tt:
            return tt


big = {63728127: 376, 12235060455: 547, 2081751768559: 606, 1008932249296231: 886,
       180352746940718527: 966, 1236472189813512351: 990, 2602714556700227743: 1005}
ok35, margins = True, {}
for n0, want in big.items():
    Kb, tt = n0.bit_length(), tau(n0)
    lx = next(L for L in range(Kb, 1300) if SL[L] * Kb * Kb < 2 ** (L - Kb))
    margins[n0] = SL[tt - 1] * Kb * Kb / 2 ** (tt - 1 - Kb)
    ok35 &= tt == want and tt < lx
check("seven long-lived starts up to 62 bits drop before the X' limit; smallest margin about 51 (50 bits)",
      ok35 and abs(min(margins.values()) - 51.5) < 0.5, round(min(margins.values()), 1))

# ---- item 42: S_K is closed under n -> (2n-1)/3, and survivors' orbits overlap with a time shift
def alive_to(n0, K_):
    aa, v = 0, n0
    for tt in range(1, K_ + 1):
        if v & 1:
            v, aa = (3 * v + 1) >> 1, aa + 1
        else:
            v >>= 1
        if 3 ** aa <= 2 ** tt:
            return None
    return v


K42 = 16
vals = {n0: alive_to(n0, K42) for n0 in range(1, 2 ** K42)}
S42 = {n0: v for n0, v in vals.items() if v is not None}
cl = [n0 for n0 in S42 if n0 % 3 == 2]
ok42 = all((2 * n0 - 1) // 3 in S42 for n0 in cl)
nowv = set(S42.values())
nxt = {(3 * v + 1) >> 1 if v & 1 else v >> 1 for n0, v in S42.items()
       if alive_to(n0, K42 + 1) is not None}
share = len(nxt & nowv) / len(nxt)
check("S_16 closed under n -> (2n-1)/3 (n = 2 mod 3); over 40% of values at step 17 already present at step 16",
      ok42 and len(cl) > 0 and share > 0.4, (len(cl), round(share, 3)))

# ---- items 49 to 53: return count (Axiom A) and not-yet-at-1 count (Axiom P) at K = 14
from math import comb as _comb
K49 = 14
N49 = 1 << K49
orb = list(range(N49))
lastA = 0
firstM = None
tP = {}
allone = None
for tt in range(1, 260):
    orb = [(3 * v + 1) >> 1 if v & 1 else v >> 1 for v in orb]
    A49 = sum(1 for n0 in range(3, N49) if orb[n0] > n0)
    if A49:
        lastA = tt
    Pt = sum(_comb(tt, a_) for a_ in range(tt + 1) if 3 ** a_ > 2 ** tt)
    if firstM is None and tt > K49 and (N49 - 3) * Pt < 2 ** tt:
        firstM = tt
    seen = [False] * N49 if tt == 1 else seen
    for n0 in range(2, N49):
        if orb[n0] == 1:
            seen[n0] = True
    R49 = sum(1 for n0 in range(2, N49) if not seen[n0])
    for g in (0.915, 0.84):
        if g not in tP and R49 < N49 ** g:
            tP[g] = tt
    if allone is None and R49 == 0:
        allone = tt
check("K=14: last time a start is above itself is 125, before the fair-coin count first drops below 1 (211)",
      lastA == 125 and firstM == 211, (lastA, firstM))
check("K=14: starts not yet at 1 fall below 2^(0.915K) at t=61, below 2^(0.84K) at t=87, none left at t=174",
      tP.get(0.915) == 61 and tP.get(0.84) == 87 and allone == 174, (tP, allone))

print("\n%d checks, %s" % (COUNT[0], "ALL PASS" if not FAILS else "FAILED: " + ", ".join(FAILS)))
raise SystemExit(1 if FAILS else 0)
