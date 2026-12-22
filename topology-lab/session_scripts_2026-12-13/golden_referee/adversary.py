import sys, random, math
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stress import *
# Adversarial search: endpoints given by Ostrowski-type digits, e = -(sum c_n F[n]) alpha (+ tiny offset), to
# minimise the number of levels k in [kmin,kmax] where Section 176's worst-case chain is violated.
kmin, kmax = 7, 20
ND = kmax + 4
rnd = random.Random(int(sys.argv[1]))
budget = int(sys.argv[2])

def endpoint(d, sgn, off):
    N = sum(F[n] for n in range(ND) if d[n])
    return (sgn * N * A + off) % M

def legal(d):
    return all(not (d[n] and d[n + 1]) for n in range(ND - 1))

def randd():
    while True:
        d = [int(rnd.random() < 0.3) for _ in range(ND)]
        if legal(d): return d

def score(st):
    d1, s1, d2, s2, o1, o2, cl, cr = st
    e = endpoint(d1, s1, o1); f = endpoint(d2, s2, o2)
    U = e; TH = (f - e) % M
    if TH / M < 0.55: return 99, None   # only long arcs matter (theta > ln2/ln3)
    W = word(U, TH, cl, cr, F[kmax + 1] + F[kmax] + 2)
    nv = 0; rows = []
    for k in range(kmin, kmax + 1):
        b = mism(W, F[k], F[k + 1])
        v = violates(b, F[k], F[k + 1], C_WORST * min(1, TH / M) if False else C_WORST)
        nv += bool(v); rows.append((k, [round(x / F[k], 2) for x in b], v))
    return nv, rows

def rstate():
    return [randd(), rnd.choice((1, -1)), randd(), rnd.choice((1, -1)), rnd.randrange(M >> 70), rnd.randrange(M >> 70), rnd.random() < .5, rnd.random() < .5]

best = (99, None, None)
evals = 0
while evals < budget:
    st = rstate(); sc, rows = score(st); evals += 1
    for it in range(60):
        if evals >= budget: break
        new = [list(st[0]), st[1], list(st[2]), st[3], st[4], st[5], st[6], st[7]]
        which = rnd.choice((0, 2)); n = rnd.randrange(ND)
        new[which][n] ^= 1
        if rnd.random() < 0.1: new[1 if which == 0 else 3] *= -1
        if not legal(new[which]): continue
        s2, r2 = score(new); evals += 1
        if s2 <= sc: st, sc, rows = new, s2, r2
    if sc < best[0]: best = (sc, st, rows)
print('evaluations', evals, 'levels', kmax - kmin + 1, 'least number of violating levels found:', best[0])
if best[1]:
    d1, s1, d2, s2 = best[1][:4]
    print('digits e', s1, ''.join(map(str, d1)), ' f', s2, ''.join(map(str, d2)), 'theta', round(((endpoint(d2, s2, best[1][5]) - endpoint(d1, s1, best[1][4])) % M) / M, 4))
    for r in best[2]: print(r)
