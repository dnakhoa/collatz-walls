import sys, random, math
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stress
from fractions import Fraction
# alpha = [0; a1, ..., an, 1, 1, 1, ...]: exact via Q(sqrt5) evaluated at high precision with integers
M = stress.M
pref = [int(x) for x in sys.argv[1].split(',')]
phi_M = (stress.s5 + M) // 2          # (1+sqrt5)/2 * M
# value of continued fraction tail as a fixed-point number: x = a + 1/x_next
x = phi_M
for a in reversed(pref[1:]):
    x = a * M + (M * M) // x
A = (M * M) // x if len(pref) > 1 else None
A = (M * M) // (pref[0] * M + (M * M) // x) if False else A
# alpha = 1/(a1 + 1/(a2 + ... + 1/(an + 1/phi)))  -> x above already = a2+... ; recompute cleanly
x = phi_M
for a in reversed(pref):
    x = a * M + (M * M) // x
A = (M * M) // x
stress.A = A
q = [1, pref[0]]
pas = pref[1:] + [1] * 60
for a in pas:
    q.append(a * q[-1] + q[-2])
    if q[-1] > 200000: break
stress.F = q
rnd = random.Random(3)
kmin = next(i for i, v in enumerate(q) if v >= 34); kmax = next(i for i, v in enumerate(q) if v >= 15000)
print('alpha', A / M, 'q', q[kmin:kmax + 2])
mn = 99; r3 = 0; mechmin = 99
for case in range(int(sys.argv[2])):
    U = rnd.randrange(M); TH = int(rnd.uniform(0.62, 0.9999) * M); cl, cr = rnd.random() < .5, rnd.random() < .5
    viol, vs, rr, rows = stress.run_case(U, TH, cl, cr, kmin, kmax)
    r3 += rr; mn = min(mn, viol)
    nm = sum(1 for k, qq, b, v in rows if len(b) <= 1 or max(b) > 1.52 * qq)
    mechmin = min(mechmin, nm)
print('cases', sys.argv[2], 'levels', kmax - kmin + 1, 'min violating levels', mn, 'min levels with <=1 mismatch or one > 1.52q', mechmin, 'r>=3', r3)
