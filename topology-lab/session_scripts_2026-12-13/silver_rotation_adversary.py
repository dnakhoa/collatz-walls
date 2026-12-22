"""Section 181: adversarial search for a survivor in the rotation by sqrt(2)-1
(partial quotients all 2) coded by one arc.  Endpoints are built from Ostrowski
digits (0,1,2; a 2 must be followed below by a 0), both signs, tiny offsets, both
boundary conventions.  Score = number of levels k in [KMIN,KMAX] at which the
worst-case necessary conditions of Section 176 fail (1+gamma = log2 3, with SLACK).
Fixed first: seeds 1..4, 1500 evaluations each, levels q_k = 29 .. 5741, slack 3%.
usage: python3 silver_rotation_adversary.py SEED BUDGET"""
import sys, random, math
from math import isqrt
B = 128; M = 1 << B
A = isqrt(2 << (2 * B)) - M            # floor((sqrt2 - 1) * 2^B)
q = [1, 2]
while len(q) < 16: q.append(2 * q[-1] + q[-2])
KMIN, KMAX = 4, 10; ND = KMAX + 4
C = math.log2(3); SLACK = 1.03
rnd = random.Random(int(sys.argv[1])); budget = int(sys.argv[2])
def legal(d): return all(not (d[n] == 2 and d[n - 1] != 0) for n in range(1, ND))
def randd():
    while True:
        d = [rnd.choice((0, 0, 1, 2)) for _ in range(ND)]
        if legal(d): return d
def endpoint(d, sgn, off): return (sgn * sum(c * q[n] for n, c in enumerate(d)) * A + off) % M
def score(st):
    d1, s1, d2, s2, o1, o2, cl = st
    e = endpoint(d1, s1, o1); f = endpoint(d2, s2, o2); TH = (f - e) % M
    if TH < 0.64 * M: return 99, None
    n = q[KMAX + 1] + q[KMAX] + 2
    if cl: w = [1 if ((i * A - e) % M) <= TH else 0 for i in range(n)]
    else:  w = [1 if 0 < ((i * A - e) % M) < TH else 0 for i in range(n)]
    nv = 0; rows = []
    for k in range(KMIN, KMAX + 1):
        qq, Q = q[k], q[k + 1]
        b = [i for i in range(Q) if w[i] != w[i + qq]]
        v = (Q + qq > SLACK * C ** (len(b) + 1) * qq) or any(b[j] + qq > SLACK * C ** (j + 1) * qq for j in range(len(b)))
        nv += v; rows.append((qq, [round(x / qq, 2) for x in b], bool(v)))
    return nv, rows
def rstate(): return [randd(), rnd.choice((1, -1)), randd(), rnd.choice((1, -1)), rnd.randrange(M >> 70), rnd.randrange(M >> 70), rnd.random() < .5]
best = (99, None, None); evals = 0
while evals < budget:
    st = rstate(); sc, rows = score(st); evals += 1
    for it in range(50):
        if evals >= budget or sc == 99: break
        new = [list(st[0]), st[1], list(st[2]), st[3], st[4], st[5], st[6]]
        which = rnd.choice((0, 2)); new[which][rnd.randrange(ND)] = rnd.choice((0, 1, 2))
        if not legal(new[which]): continue
        s2, r2 = score(new); evals += 1
        if s2 <= sc: st, sc, rows = new, s2, r2
    if sc < best[0]: best = (sc, st, rows)
print('seed', sys.argv[1], 'evaluations', evals, 'levels', KMAX - KMIN + 1, 'least violating levels:', best[0])
if best[2]:
    e = endpoint(best[1][0], best[1][1], best[1][4]); f = endpoint(best[1][2], best[1][3], best[1][5])
    print('  theta %.4f digits %s %s' % (((f - e) % M) / M, ''.join(map(str, best[1][0])), ''.join(map(str, best[1][2]))))
    for r in best[2]: print('  ', r)
