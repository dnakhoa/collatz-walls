#!/usr/bin/env python3
"""
global_carry_attempt_lab.py -- Stage 23: a direct proof attempt on the Global Carry.

The Global Carry (GC):  S_inf ∩ N+ = ∅, i.e. every positive integer n has a finite
coefficient stopping time  sigma_c(n) = min{ t >= 1 : 2^t > 3^{a_t(n)} }.

This lab does NOT prove GC.  It checks the exact statements the attempt rests on and
measures whether the Hamming-weight route has any structure a proof could use.

  Exp 1  Core = Ballot.  The firewall-free Core of Stages 15-18 is exactly
         { 2^K + r : r in S_K }, so  #{R in Core : bits(R) = K+1} = |S_K|.
  Exp 2  Stratified cross-check: the weight-by-weight DFS of the Core against an
         independent length-by-length enumeration of S_K.
  Exp 3  First moment.  Compare the exact |Core(w)| (C certificates, w <= 10) with
         the fair-coin prediction  MF(w) = sum_K C(K-1, w-2) |S_K| / 2^(K-1).
  Exp 4  Local reproduction law.  Residual life of a freshly created Core node
         against the first-passage time of a fair walk from the same birth margin.
  Exp 5  Checksum of core10_dfs_cert.c: its (weight, top bit) histogram against the
         enumeration of Exp 2.
  Exp 6  Method 2: the periodic-shadowing lemma, exhaustively on small integers.
  Exp 7  Method 3: integers surviving past their bit-length against the Haar measure
         of S_T (reads survival_hist_36.txt, written by survival_hist.c).
  Exp 8  Method 4: the output of the first B steps is a 3-adic residue.

Run:  python3 topology-lab/global_carry_attempt_lab.py     (about 20 seconds)
"""
import os
import random
import sys
import time
from fractions import Fraction
from math import comb, log2

L3 = log2(3)
T0 = time.time()


def ballot_counts(kmax):
    """S[K] = |S_K| = number of parity words of length K with 3^{a_t} > 2^t for 1 <= t <= K."""
    amin = [0] * (kmax + 2)  # amin[t] = least a with 3^a > 2^t
    a, p3 = 0, 1
    for t in range(kmax + 2):
        while p3 <= (1 << t):
            p3 *= 3
            a += 1
        amin[t] = a
    cur, out = {0: 1}, [1]
    for t in range(kmax):
        nxt = {}
        for a, c in cur.items():
            nxt[a + 1] = nxt.get(a + 1, 0) + c  # odd step: always keeps the ballot
            if a >= amin[t + 1]:  # even step: needs 3^a > 2^(t+1)
                nxt[a] = nxt.get(a, 0) + c
        cur = nxt
        out.append(sum(cur.values()))
    return out


def trace(x0):
    """(sigma_c(x0), [a_0, ..., a_sigma]) for the map T(x) = x/2 or (3x+1)/2."""
    x, a, t, p3, al = x0, 0, 0, 1, [0]
    while True:
        if x & 1:
            x = (3 * x + 1) >> 1
            a += 1
            p3 *= 3
        else:
            x >>= 1
        t += 1
        al.append(a)
        if (1 << t) > p3:
            return t, al


def sigma_c(x0):
    return trace(x0)[0]


def firewall_free(x):
    """Stage 15 definition: every proper low prefix R outlives the gap above it."""
    bits = [i for i in range(x.bit_length()) if x >> i & 1]
    r = 0
    for i, e in enumerate(bits[:-1]):
        r |= 1 << e
        if sigma_c(r) <= bits[i + 1]:
            return False
    return True


S = ballot_counts(4000)

# --------------------------------------------------------------------------------------
print("=" * 88)
print("Exp 1  Core = Ballot:  R firewall-free with top bit K  <=>  R - 2^K in S_K")
print("=" * 88)
B = 16
free_by_top = [0] * B
mismatch = 0
for x in range(3, 1 << B, 2):
    k = x.bit_length() - 1
    r = x - (1 << k)
    in_ballot = (r > 0) and sigma_c(r) > k
    ff = firewall_free(x)
    mismatch += ff != in_ballot
    free_by_top[k] += ff
print(f"odd integers in [3, 2^{B}): {(1 << (B - 1)) - 1},  definition mismatches: {mismatch}")
assert mismatch == 0
for k in range(1, B):
    assert free_by_top[k] == S[k], (k, free_by_top[k], S[k])
print("free count by top bit K equals |S_K| for K = 1..%d:" % (B - 1), S[1:B])
published = {8: 32, 10: 89, 12: 281, 14: 874, 16: 2903, 18: 9245, 20: 31730}
print("Stage 15/16 FreeCnt(< 2^B) reproduced as sum_{K < B} |S_K|:")
for b, want in published.items():
    got = sum(S[1:b])
    print(f"   B = {b:2d}: {got:6d}  (published {want})")
    assert got == want
eta = 1 - (-(log2(3) ** -1) * log2(log2(3) ** -1) - (1 - log2(3) ** -1) * log2(1 - log2(3) ** -1))
print(f"decay exponent eta = 1 - H_2(log_3 2) = {eta:.8f};  -log2(|S_K|/2^K)/K at K = 500, 2000, 4000:",
      ", ".join("%.5f" % (-(log2(S[k]) - k) / k) for k in (500, 2000, 4000)))
print("   (so FreeRate is c * B^(-3/2) * 2^(-eta B), not a pure power law)")

# --------------------------------------------------------------------------------------
print()
print("=" * 88)
print("Exp 2  Stratified cross-check:  #{R in Core(w), top bit K}  vs  #{r in S_K : W(r) = w-1}")
print("=" * 88)
WMAX = 7
sys.setrecursionlimit(10000)
rows = []  # (w, K, birth margin, residual life, first step parity)
hist = {}


def dfs(w, r, k, m_birth):
    s, al = trace(r)
    hist[(w, k)] = hist.get((w, k), 0) + 1
    if w >= 2:
        rows.append((w, k, m_birth, s - k, al[k + 1] - al[k]))
    if w == WMAX:
        return
    for a_pos in range(k + 1, s):
        dfs(w + 1, r | (1 << a_pos), a_pos, al[a_pos] * L3 - a_pos)


dfs(1, 1, 0, 0.0)
core_py = {w: sum(c for (ww, _), c in hist.items() if ww == w) for w in range(1, WMAX + 1)}
print("DFS by weight      |Core(w)|, w = 1..7:", [core_py[w] for w in range(1, WMAX + 1)])
assert [core_py[w] for w in range(1, WMAX + 1)] == [1, 1, 2, 5, 103, 1786, 31207]

# independent enumeration: grow S_K one bit at a time, tracking (r, T^K(r), a_K)
KE = 22
level = [(1, 2, 1)]  # K = 1: r = 1, T(1) = 2, a = 1
strat_bad = 0
ballot_by_weight = []
pow2 = 2
for k in range(1, KE + 1):
    wh = {}
    for r, _, _ in level:
        j = bin(r).count("1")
        wh[j] = wh.get(j, 0) + 1
    assert len(level) == S[k]
    ballot_by_weight.append(wh)
    for j, c in wh.items():
        if j + 1 <= WMAX:
            strat_bad += hist.get((j + 1, k), 0) != c
    for w in range(2, WMAX + 1):  # DFS entries with no ballot counterpart
        if hist.get((w, k), 0) and (w - 1) not in wh:
            strat_bad += 1
    nxt = []
    pow2 *= 2  # 2^(k+1)
    for r, y, a in level:
        for u in (0, 1):
            yy = y + u * 3 ** a  # T^k(r + u 2^k) = T^k(r) + u 3^a
            if yy & 1:
                y2, a2 = (3 * yy + 1) >> 1, a + 1
            else:
                y2, a2 = yy >> 1, a
            if 3 ** a2 > pow2:
                nxt.append((r + (u << k), y2, a2))
    level = nxt
print(f"length-by-length enumeration of S_K for K = 1..{KE} (|S_{KE}| = {S[KE]}):")
print(f"   weight-stratified disagreements with the DFS for w <= {WMAX}: {strat_bad}")
assert strat_bad == 0

# --------------------------------------------------------------------------------------
print()
print("=" * 88)
print("Exp 3  First moment:  exact |Core(w)|  vs  MF(w) = sum_K C(K-1, w-2) |S_K| / 2^(K-1)")
print("=" * 88)
# w <= 7 from Exp 2; w = 8, 9 from core9_dfs_cert.c; w = 10, 11 and Sigma(10) from core10_dfs_cert.c.
EXACT = {1: 1, 2: 1, 3: 2, 4: 5, 5: 103, 6: 1786, 7: 31207, 8: 585311, 9: 11713071, 10: 246588062,
         11: 5416545520}
SIGMA = {1: 2, 2: 4, 3: 7, 4: 59, 5: 137, 6: 214, 7: 365, 8: 552, 9: 634, 10: 818}
lam = 2 ** (-eta)
print(f"lambda = 2^(-eta) = {lam:.8f};  lambda / (1 - lambda) = {lam / (1 - lam):.4f}  (limit of MF(w+1)/MF(w))")
print(" w        |Core(w)|              MF(w)   exact/MF   growth exact   growth MF   1st-moment ceiling   Sigma(w)")
prev_e = prev_m = None
for w in range(2, 13):
    mf = float(sum(Fraction(comb(k - 1, w - 2) * S[k], 2 ** (k - 1)) for k in range(1, 4000)))
    ceil_k = max(k for k in range(1, 4000) if comb(k - 1, w - 1) * S[k] >= 2 ** (k - 1))
    e = EXACT.get(w)
    print("%2d %16s %18.1f %10s %14s %11s %20d %10s" % (
        w, e if e else "-", mf, ("%.5f" % (e / mf)) if e else "-",
        ("%.3f" % (e / prev_e)) if e and prev_e else "-",
        ("%.3f" % (mf / prev_m)) if prev_m else "-", ceil_k, SIGMA.get(w, "-")))
    if w in SIGMA:
        assert SIGMA[w] <= ceil_k
    prev_e, prev_m = e, mf

# --------------------------------------------------------------------------------------
print()
print("=" * 88)
print("Exp 4  Local reproduction law: residual life of a new Core node vs a fair walk")
print("=" * 88)
random.seed(1)


def walk_life(m):
    t = 0
    while True:
        m += (L3 - 1) if random.random() < 0.5 else -1.0
        t += 1
        if m < 0:
            return t


for w in range(5, WMAX + 1):
    sel = [x for x in rows if x[0] == w]
    print(f"   w = {w}: nodes {len(sel):6d}, fraction whose first own step is odd = "
          f"{sum(x[4] for x in sel) / len(sel):.4f}  (fair coin: 0.5)")
pool = [x for x in rows if x[0] >= 6]
print(f"pooled w = 6, 7 ({len(pool)} nodes), binned by birth margin m = a log2(3) - K:")
print("   margin bin      n     mean life exact / walk     P(L>20) exact / walk     P(L>50) exact / walk")
edges = [0, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 20]
worst = 0.0
for lo, hi in zip(edges, edges[1:]):
    b = [x for x in pool if lo <= x[2] < hi]
    if len(b) < 100:
        continue
    n = len(b)
    ex = (sum(x[3] for x in b) / n, sum(x[3] > 20 for x in b) / n, sum(x[3] > 50 for x in b) / n)
    samp = random.sample(b, min(n, 300))
    lives = [walk_life(x[2]) for x in samp for _ in range(200)]
    rf = (sum(lives) / len(lives), sum(v > 20 for v in lives) / len(lives), sum(v > 50 for v in lives) / len(lives))
    worst = max(worst, abs(ex[0] / rf[0] - 1))
    print("   [%5.2f,%5.2f) %6d     %7.2f / %7.2f          %.4f / %.4f          %.4f / %.4f" % (
        lo, hi, n, ex[0], rf[0], ex[1], rf[1], ex[2], rf[2]))
mean_ex = sum(x[3] for x in pool) / len(pool)
samp = random.sample(pool, 4000)
mean_rw = sum(walk_life(x[2]) for x in samp for _ in range(25)) / (25 * len(samp))
print(f"all pooled nodes: mean residual life exact {mean_ex:.3f}, fair walk {mean_rw:.3f};"
      f" worst per-bin relative gap in the mean {100 * worst:.1f}%")
assert abs(mean_ex / mean_rw - 1) < 0.05

# --------------------------------------------------------------------------------------
print()
print("=" * 88)
print("Exp 5  Checksum of the C certificate: core10_hist.txt vs the ballot enumeration")
print("=" * 88)
hist_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "core10_hist.txt")
if not os.path.exists(hist_path):
    print("   core10_hist.txt not found (run core10_dfs_cert.c to create it); skipped")
else:
    ch = {}
    for line in open(hist_path):
        w, k, c = map(int, line.split())
        ch[(w, k)] = c
    wm = max(w for w, _ in ch)
    totals = {w: sum(c for (ww, _), c in ch.items() if ww == w) for w in range(1, wm + 1)}
    for w in range(1, wm + 1):
        assert totals[w] == EXACT[w], (w, totals[w])
    cells = bad = 0
    for k, wh in enumerate(ballot_by_weight, start=1):
        for j, c in wh.items():
            if j + 1 <= wm:
                cells += 1
                bad += ch.get((j + 1, k), 0) != c
        for w in range(2, wm + 1):
            if ch.get((w, k), 0) and (w - 1) not in wh:
                bad += 1
    print(f"   per-weight totals equal |Core(w)| for w = 1..{wm}")
    print(f"   cells (w, K) with K <= {KE} checked: {cells}, disagreements: {bad}")
    assert bad == 0
    for w in (9, 10):
        tot = totals[w]
        mean_k = sum(k * c for (ww, k), c in ch.items() if ww == w) / tot
        mf_t = sum(comb(k - 1, w - 2) * S[k] / 2 ** (k - 1) for k in range(1, 3000))
        mf_k = sum(k * comb(k - 1, w - 2) * S[k] / 2 ** (k - 1) for k in range(1, 3000)) / mf_t
        print(f"   w = {w}: mean top bit exact {mean_k:.1f}, fair-coin model {mf_k:.1f},"
              f" largest top bit {max(k for (ww, k) in ch if ww == w)}")

# --------------------------------------------------------------------------------------
print()
print("=" * 88)
print("Exp 6  Method 2, shadowing lemma:  L < b + (log2 3 - 1) a + log2(x + 1)")
print("=" * 88)
# x in N+, u = first b parities of x (a ones).  If x is not the periodic point q_u and its
# parity sequence agrees with u^inf on the first L terms, the bound above must hold.
CSH = L3 - 1
checks = viol = 0
worst = -1e9
HORIZON = 300
for n in range(1, 1 << 11):
    x = n
    for _ in range(40):
        if x in (1, 2):
            break
        par, y = [], x
        for _ in range(HORIZON):
            par.append(y & 1)
            y = (3 * y + 1) >> 1 if y & 1 else y >> 1
        for b in range(1, 21):
            ell = b
            while ell < HORIZON and par[ell] == par[ell - b]:
                ell += 1
            assert ell < HORIZON  # x not in {1, 2} is never purely periodic here
            checks += 1
            slack = ell - (b + CSH * sum(par[:b]) + log2(x + 1))
            viol += slack >= 0
            worst = max(worst, slack)
        x = (3 * x + 1) >> 1 if x & 1 else x >> 1
print(f"   (x, period) pairs checked: {checks}, violations: {viol}, largest L - bound: {worst:.4f}")
assert viol == 0

# --------------------------------------------------------------------------------------
print()
print("=" * 88)
print("Exp 7  Method 3: integers surviving past their bit-length vs the Haar measure of S_T")
print("=" * 88)
# N(B, T) = #{odd n < 2^B : sigma_c(n) > T};  Haar prediction 2^B mu(S_T) = |S_T| / 2^(T-B).
surv_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "survival_hist_36.txt")
sh = {}
if os.path.exists(surv_path):
    for line in open(surv_path):
        b, sg, c = map(int, line.split())
        sh.setdefault(b, {})[sg] = c
    src_note = "survival_hist_36.txt (C, all odd n < 2^36)"
else:
    for n in range(1, 1 << 18, 2):
        d = sh.setdefault(n.bit_length(), {})
        sg = sigma_c(n)
        d[sg] = d.get(sg, 0) + 1
    src_note = "Python fallback (all odd n < 2^18)"
bmax = max(sh)
print(f"   source: {src_note}")


def n_surv(bb, tt):
    return sum(c for b in range(1, bb + 1) for sg, c in sh.get(b, {}).items() if sg > tt)


for bb in sorted({16, 20, bmax}):
    for tt in range(1, bb + 1):  # exact regime: parities are free coordinates
        assert n_surv(bb, tt) == S[tt] << (bb - tt)
print("   exact for T <= B:  N(B, T) = 2^(B-T) |S_T|   (checked for B = 16, 20, %d)" % bmax)
print("      B     T    T/B        N(B,T)     Haar prediction     ratio")
for bb in sorted({20, 28, bmax}):
    for mult in (1.5, 2, 3, 4, 5, 6, 8, 10):
        tt = int(bb * mult)
        got, exp = n_surv(bb, tt), S[tt] / 2 ** (tt - bb)
        print("     %2d  %4d  %5.2f  %12d  %18.2f  %8.4f" % (bb, tt, mult, got, exp, got / exp))
        if exp > 1e5:
            assert abs(got / exp - 1) < 0.01

# --------------------------------------------------------------------------------------
print()
print("=" * 88)
print("Exp 8  Method 4: T^B(n) for n < 2^B is the least residue of 2^(-B) N(v) mod 3^a")
print("=" * 88)
tot = fail = 0
for bb in range(1, 14):
    for n in range(1 << bb):
        x, p3, nn = n, 1, 0
        for k in range(bb):
            if x & 1:
                x, p3, nn = (3 * x + 1) >> 1, 3 * p3, 3 * nn + (1 << k)
            else:
                x >>= 1
        assert p3 * n + nn == x << bb
        tot += 1
        want = (nn * pow(pow(2, bb, p3), -1, p3)) % p3 if p3 > 1 else 0
        fail += x != want
print(f"   n < 2^B for B = 1..13: {tot} cases, failures: {fail}")
assert fail == 0

print()
print(f"All assertions passed in {time.time() - T0:.1f}s.")
