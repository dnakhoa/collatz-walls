"""Section 182: rotations whose partial quotients are 1 or 2, one arc.
For every digit string d in {1,2}^L placed after a fixed prefix (and followed by 1s),
take alpha = [0; prefix, d, 1, 1, ...] and test a window of W consecutive levels:
is there a pair of endpoint positions meeting the necessary conditions of
Section 176 (worst constant c = log2 3, slack S) at every level of the window?
Endpoint positions are enumerated exhaustively: one test point per gap of the
partition by the first q_{KMAX+2} orbit points; each gap is reduced to its class
per level: N (no mismatch), E (u+1 <= S c), M (u+1 <= S c^2), or late (discarded).
Fixed first: prefix (1,2,1,2), L = 9, window = levels 5..9 (W = 5), S = 1.03.
usage: python3 mixed_digits_exhaustive.py [L] [KMIN] [KMAX]"""
import sys, math, bisect, itertools
from fractions import Fraction
B = 160; M = 1 << B
PRE = (1, 2, 1, 2)
L = int(sys.argv[1]) if len(sys.argv) > 1 else 9
KMIN = int(sys.argv[2]) if len(sys.argv) > 2 else 5
KMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 9
C = math.log2(3); S = float(sys.argv[4]); PART=int(sys.argv[5]); NPART=int(sys.argv[6])
def run(digs):
    a = list(PRE) + list(digs) + [1] * 60
    p = [0, 1]; q = [1, 0]          # p_{-1},p_0 style: convergents of [0; a1, a2, ...]
    for x in a: p.append(x * p[-1] + p[-2]); q.append(x * q[-1] + q[-2])
    q = q[2:]; p = p[2:]            # q[0] = a1's denominator ... q[k] = q_{k+1} in 1-based
    A = (p[-1] << B) // q[-1]       # alpha to far more than 2^-B relative to scales used
    qq_ = [1] + q                   # qq_[k] = q_k with q_0 = 1
    pts = [(i * A) % M for i in range(qq_[KMAX + 2])]
    deep = sorted(pts)
    mids = [(deep[j] + deep[j + 1]) // 2 for j in range(len(deep) - 1)] + [((deep[-1] + M + deep[0]) // 2) % M]
    cls = [[None] * (KMAX - KMIN + 1) for _ in mids]; dead = [False] * len(mids)
    ratios = []
    for k in range(KMIN, KMAX + 1):
        Q, qk = qq_[k + 1], qq_[k]; ratios.append(Q / qk)
        d = (qk * A) % M; sig = 1 if d < M // 2 else -1; delta = d if sig == 1 else M - d
        srt = sorted((pts[i], i) for i in range(Q)); xs = [x for x, _ in srt]
        for n, e in enumerate(mids):
            if dead[n]: continue
            if sig == 1: j = bisect.bisect_left(xs, e) - 1; x, i = srt[j]; dist = (e - x) % M
            else: j = bisect.bisect_right(xs, e) % Q; x, i = srt[j]; dist = (x - e) % M
            if dist < delta:
                u = i / qk
                if u + 1 <= S * C: cls[n][k - KMIN] = 'E'
                elif u + 1 <= S * C * C: cls[n][k - KMIN] = 'M'
                else: dead[n] = True
            else: cls[n][k - KMIN] = 'N'
    classes = sorted({tuple(c) for c, dd in zip(cls, dead) if not dd})
    def level_ok(x, y, r):
        pres = [t for t in (x, y) if t != 'N']
        if len(pres) == 0: return False
        if len(pres) == 1: return pres[0] == 'E' and r + 1 <= S * C * C
        return 'E' in pres and r + 1 <= S * C ** 3
    surv = [(x, y) for x in classes for y in classes if all(level_ok(a_, b_, r) for a_, b_, r in zip(x, y, ratios))]
    return len(mids), len(classes), len(surv), surv[:1]
tot = 0; hits = []
for t_, digs in enumerate(itertools.product((1, 2), repeat=L)):
    if t_ % NPART != PART: continue
    g, c, s, ex = run(digs); tot += 1
    if s: hits.append((digs, s, ex))
print('digit strings tested:', tot, '| with a surviving pair of endpoint classes:', len(hits))
for h in hits[:12]: print('  digits', ''.join(map(str, h[0])), 'pairs', h[1], 'example', [''.join(t) for t in h[2][0]])
