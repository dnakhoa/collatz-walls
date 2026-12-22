"""Section 183: rotation by sqrt(2)-1.  For each window of 5 consecutive levels
K..K+4 (K = 4..9) list the set of endpoint classes (per level: N no mismatch,
E early u<=0.60, M u<=1.56, L late) over all gaps, and the range of u inside each
class letter.  If the sets agree for all K the structure is scale-invariant in the
sense needed by Section 181 item 4.  Parameters fixed first.
usage: python3 silver_rotation_classes.py [U1 U2 KTOP]"""
from math import isqrt
import bisect
B = 128; Mod = 1 << B; A = isqrt(2 << (2 * B)) - Mod
q = [1, 2]
while len(q) < 18: q.append(2 * q[-1] + q[-2])
import sys
U1 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.60; U2 = float(sys.argv[2]) if len(sys.argv) > 2 else 1.56
KTOP = int(sys.argv[3]) if len(sys.argv) > 3 else 10
ref = None
for K in range(4, KTOP):
    KM = K + 4
    pts = [(i * A) % Mod for i in range(q[KM + 2])]
    deep = sorted(pts); mids = [(deep[j] + deep[j + 1]) // 2 for j in range(len(deep) - 1)] + [((deep[-1] + Mod + deep[0]) // 2) % Mod]
    cls = [[] for _ in mids]; lo = {'E': 9, 'M': 9, 'L': 9}; hi = {'E': -1, 'M': -1, 'L': -1}
    for k in range(K, KM + 1):
        Q, qq = q[k + 1], q[k]
        d = (qq * A) % Mod; sig = 1 if d < Mod // 2 else -1; delta = d if sig == 1 else Mod - d
        srt = sorted((pts[i], i) for i in range(Q)); xs = [x for x, _ in srt]
        for n, e in enumerate(mids):
            if sig == 1: j = bisect.bisect_left(xs, e) - 1; x, i = srt[j]; dist = (e - x) % Mod
            else: j = bisect.bisect_right(xs, e) % Q; x, i = srt[j]; dist = (x - e) % Mod
            if dist < delta:
                u = i / qq; c = 'E' if u <= U1 else ('M' if u <= U2 else 'L')
                lo[c] = min(lo[c], u); hi[c] = max(hi[c], u)
            else: c = 'N'
            cls[n].append(c)
    S = {''.join(c) for c in cls}
    good = sorted(t for t in S if 'N' not in t and 'L' not in t)
    pairs = [(a, b) for a in good for b in good if all(x == 'E' or y == 'E' for x, y in zip(a, b))]
    if ref is None: ref = S
    print('K=%d gaps=%d classes=%d same-as-first=%s no-N-no-L=%s pairs=%d | E in [%.3f,%.3f] M in [%.3f,%.3f] L from %.3f' % (K, len(mids), len(S), S == ref, good, len(pairs), lo['E'], hi['E'], lo['M'], hi['M'], lo['L']))
