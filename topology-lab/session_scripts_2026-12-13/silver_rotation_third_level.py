"""Section 184: rotation by sqrt(2)-1.  Derived by hand: if an endpoint has a
mismatch at levels k, k+1, k+2, none later than 1.56 q, then at level k+2 its
position is at least (q_{k+1}+q_k)/q_{k+2} -> 0.585786, above log2(3)-1 = 0.584963.
This script computes the minimum of u_{k+2} over all such endpoint positions, and
the minimum of u_{k+1} (predicted q_k/q_{k+1} -> 0.414214), for k = 4..9.
Fixed first: late threshold 1.56, levels k = 4..9.
usage: python3 silver_rotation_third_level.py"""
from math import isqrt, log2
import bisect
B = 128; Mod = 1 << B; A = isqrt(2 << (2 * B)) - Mod
q = [1, 2]
while len(q) < 18: q.append(2 * q[-1] + q[-2])
def us(k, pts, mids):
    Q, qq = q[k + 1], q[k]
    d = (qq * A) % Mod; sig = 1 if d < Mod // 2 else -1; delta = d if sig == 1 else Mod - d
    srt = sorted((pts[i], i) for i in range(Q)); xs = [x for x, _ in srt]; out = []
    for e in mids:
        if sig == 1: j = bisect.bisect_left(xs, e) - 1; x, i = srt[j]; dist = (e - x) % Mod
        else: j = bisect.bisect_right(xs, e) % Q; x, i = srt[j]; dist = (x - e) % Mod
        out.append(i / qq if dist < delta else None)
    return out
print('threshold of the chain: log2(3) - 1 = %.6f' % (log2(3) - 1))
for k in range(4, 10):
    pts = [(i * A) % Mod for i in range(q[k + 4])]
    deep = sorted(pts); mids = [(deep[j] + deep[j + 1]) // 2 for j in range(len(deep) - 1)] + [((deep[-1] + Mod + deep[0]) // 2) % Mod]
    u0, u1, u2 = us(k, pts, mids), us(k + 1, pts, mids), us(k + 2, pts, mids)
    ok = [n for n in range(len(mids)) if all(u[n] is not None and u[n] <= 1.56 for u in (u0, u1, u2))]
    ok2 = [n for n in range(len(mids)) if all(u[n] is not None and u[n] <= 1.56 for u in (u0, u1))]
    print('k=%d positions kept at 3 levels: %d | min u_{k+2} = %.6f (predicted %.6f) | min u_{k+1} over 2 levels = %.6f (predicted %.6f)' % (
        k, len(ok), min(u2[n] for n in ok), (q[k + 1] + q[k]) / q[k + 2], min(u1[n] for n in ok2), q[k] / q[k + 1]))
