"""Section 181: rotation by sqrt(2)-1, one arc.  Exhaustive over the positions of
an endpoint: for every gap of the partition by the first q_{KMAX+2} orbit points
(start beta = 0), take its midpoint e and compute, for each level k in [KMIN,KMAX],
the position u_k = (mismatch index of e)/q_k for the shift by q_k in [0,q_{k+1}),
or None.  The mismatch index at levels <= KMAX is the same for every e in the gap.
Necessary for a survivor (Section 176, worst constants, with slack): at every level
both endpoints have a mismatch, the earlier at u <= U1, the later at u <= U2.
Fixed first: KMIN=4 (q=29), KMAX=10 (q=5741), U1=0.60, U2=1.56.
usage: python3 silver_rotation_exhaustive.py [KMIN KMAX]"""
from math import isqrt
import bisect
B = 128; M = 1 << B; A = isqrt(2 << (2 * B)) - M
q = [1, 2]
while len(q) < 16: q.append(2 * q[-1] + q[-2])
import sys
KMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 4; KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 10; U1, U2 = 0.60, 1.56
pts = [(i * A) % M for i in range(q[KMAX + 2])]
deep = sorted(pts); mids = [(deep[j] + deep[j + 1]) // 2 for j in range(len(deep) - 1)] + [(deep[-1] + M + deep[0]) // 2 % M]
rows = [[None] * (KMAX - KMIN + 1) for _ in mids]
for k in range(KMIN, KMAX + 1):
    Q, qq = q[k + 1], q[k]
    d = (qq * A) % M; sig = 1 if d < M // 2 else -1; delta = d if sig == 1 else M - d
    srt = sorted((pts[i], i) for i in range(Q)); xs = [x for x, _ in srt]
    for n, e in enumerate(mids):
        # w_i != w_{i+q} for endpoint e  <=>  e lies strictly between P_i and P_i + sig*delta
        if sig == 1:   # P_i in (e - delta, e)
            j = bisect.bisect_left(xs, e) - 1; x, i = srt[j]; dist = (e - x) % M
        else:          # P_i in (e, e + delta)
            j = bisect.bisect_right(xs, e) % Q; x, i = srt[j]; dist = (x - e) % M
        if dist < delta: rows[n][k - KMIN] = i / qq
allp = [r for r in rows if all(u is not None for u in r)]
s2 = [r for r in allp if all(u <= U2 for u in r)]
print('gaps tested', len(mids), '| mismatch present at all %d levels: %d | and all at u <= %.2f: %d' % (KMAX - KMIN + 1, len(allp), U2, len(s2)))
# pairs: at every level the smaller u must be <= U1
masks = sorted({tuple(u <= U1 for u in r) for r in s2})
print('distinct early-patterns among those:', len(masks))
ok = [(a, b) for a in masks for b in masks if all(x or y for x, y in zip(a, b))]
print('pairs of patterns covering every level:', len(ok))
for r in s2[:6]: print('  example path u_k:', ' '.join('%.2f' % u for u in r))
