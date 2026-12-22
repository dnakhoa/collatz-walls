"""Section 178 item 7 check: golden rotation, beta and theta built from Ostrowski
digit patterns (1s at positions = r1 mod 4 for one endpoint, r2 mod 4 for the other).
For each level k prints b1/q_k, b2/q_k (mismatch positions of the shift by q_k in
[0, q_{k+1})) and whether the three inequalities of Section 177 item 2 hold.
Patterns fixed first: (r1, r2) in ((0,2), (1,3), (2,0), (3,1)); levels 8..22.
usage: python3 rotation_survivor_sketch.py"""
from decimal import Decimal, getcontext
import math
getcontext().prec = 120
A = (Decimal(5).sqrt() - 1) / 2
q = [1, 1]; p = [0, 1]   # q_0=1,q_1=1 ; alpha=[0;1,1,1,...]
while len(q) < 40: q.append(q[-1] + q[-2]); p.append(p[-1] + p[-2])
def tsum(r):
    return sum(q[j] * A - p[j] for j in range(4 + r, 38, 4))
L3 = Decimal(3).ln() / Decimal(2).ln()
for r1, r2 in ((0, 2), (1, 3), (2, 0), (3, 1)):
    t1, t2 = tsum(r1), tsum(r2)
    fr = lambda x: x - x.to_integral_value(rounding='ROUND_FLOOR')
    beta = fr(-t1); cut = fr(t2 - t1)
    # the two endpoints are 0 and cut; take the longer arc as the set of ones
    theta = max(cut, 1 - cut)
    g = float(theta * L3 - 1)
    w = lambda i: 1 if (fr(A * i + beta) < cut) == (cut > Decimal('0.5')) else 0
    out = []
    for k in range(8, 23):
        Q, qq = q[k + 1], q[k]
        bad = [i for i in range(Q) if w(i) != w(i + qq)]
        ok = len(bad) == 2 and bad[0] <= g * qq and bad[1] <= ((1 + g) ** 2 - 1) * qq and Q <= (1 + g) * (bad[1] + qq)
        out.append('%s%s' % (','.join('%.2f' % (b / qq) for b in bad), '' if ok else '*'))
    print('r=(%d,%d) theta=%.4f gamma=%.3f | %s' % (r1, r2, theta, g, ' '.join(out)))
print('* = the level violates the necessary conditions (so the word is excluded if this persists)')
