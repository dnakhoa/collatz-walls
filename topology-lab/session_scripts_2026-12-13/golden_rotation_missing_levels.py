"""Section 179: golden rotation, one interval [0,theta) (as an arc), start beta.
Claim under test: at infinitely many levels k the shift by q_k has at most ONE
mismatch in [0, q_{k+1}).  Also tests the predicted rule: endpoint e has no
mismatch at level k exactly when e lies in a SHORT gap of the level-(k+1) partition
(the q_{k+2} points {i alpha + beta}).
Window fixed first: seed 20261213, 300 random (beta, theta) with theta in (0.05,0.95)
(the complement arc gives the same mismatches), levels k = 6..19, double precision.
usage: python3 golden_rotation_missing_levels.py"""
import random, math, bisect
rnd = random.Random(20261213)
A = (math.sqrt(5) - 1) / 2
q = [1, 1]
while len(q) < 24: q.append(q[-1] + q[-2])
LEV = range(6, 20)
worst = 99; rule_fail = 0; rule_tests = 0; hist = {}
for case in range(300):
    beta = rnd.random(); theta = rnd.uniform(0.05, 0.95)
    N = q[21] + 5
    pts = [(A * i + beta) % 1.0 for i in range(N)]
    w = [1 if x < theta else 0 for x in pts]
    low = 0
    for k in LEV:
        Q, qq = q[k + 1], q[k]
        bad = [i for i in range(Q) if w[i] != w[i + qq]]
        hist[len(bad)] = hist.get(len(bad), 0) + 1
        if len(bad) <= 1: low += 1
        # rule: number of endpoints (0 and theta) lying in a short gap at level k+1
        P = sorted(pts[:q[k + 2]])
        short = 0
        for e in (0.0, theta):
            j = bisect.bisect_right(P, e)
            a = P[j - 1] if j > 0 else P[-1] - 1.0
            b = P[j] if j < len(P) else P[0] + 1.0
            gaps = sorted({round(P[i + 1] - P[i], 9) for i in range(len(P) - 1)})
            if abs((b - a) - gaps[0]) < 1e-9: short += 1
        rule_tests += 1
        if len(bad) != 2 - short: rule_fail += 1
    worst = min(worst, low)
print('mismatch-count histogram over all (case, level):', dict(sorted(hist.items())))
print('least number of levels (of %d) with at most one mismatch, over 300 cases: %d' % (len(LEV), worst))
print('rule "mismatches = 2 - #endpoints in a short gap at level k+1": %d failures in %d tests' % (rule_fail, rule_tests))

# Case B of Section 179: an endpoint on the two-sided orbit of the start, e = beta + j*alpha.
# Fixed first: beta = 0.3, j in (-5, -3, 3, 5), other endpoint e - 0.9 (arc of length 0.9), levels 8..17, exact decimals.
from decimal import Decimal, getcontext
getcontext().prec = 60
AD = (Decimal(5).sqrt() - 1) / 2; fr = lambda x: x - x.to_integral_value(rounding='ROUND_FLOOR')
for j in (-5, -3, 3, 5):
    beta = Decimal('0.3'); e1 = fr(beta + j * AD); e0 = fr(e1 - Decimal('0.9'))
    inA = lambda x: fr(x - e0) < Decimal('0.9')
    N = q[19] + 5; w = [1 if inA(fr(AD * i + beta)) else 0 for i in range(N)]
    rows = []
    for k in range(8, 18):
        Q, qq = q[k + 1], q[k]
        bad = [i for i in range(Q) if w[i] != w[i + qq]]
        rows.append('/'.join('%.2f' % (b / qq) for b in bad) or '-')
    print('j=%+d mismatch positions / q_k by level:' % j, ' '.join(rows))
