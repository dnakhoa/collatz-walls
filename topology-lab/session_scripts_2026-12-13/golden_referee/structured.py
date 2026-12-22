import sys, random, math
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stress import *

def mech(b, U, TH, q, Q, which):
    """proof's mechanism for endpoint 'which' ('e' at t=0, 'f' at t=TH): its mismatch absent or > 1.52 q"""
    at = attribute(b, U, TH, q)
    mine = [i for i, a in zip(b, at) if a == which]
    return (len(mine) == 0 or max(mine) > 1.52 * q), mine

mode = sys.argv[1]
kmin, kmax = 7, 21
if mode == 'orbit':
    # endpoint e = beta + j alpha. In t-coordinates P_i - beta = i alpha; arc left end U, length TH.
    rnd = random.Random(5)
    ths = [0.001, 0.3, 0.6, 0.95, 0.999]
    bad_pos = 0; minviol = 99; minmech = 99; tot = 0; r3 = 0
    for j in range(int(sys.argv[2]), int(sys.argv[3])):
        for side in ('L', 'R'):
            for th in ths + ['orb']:
                if th == 'orb':
                    jj = rnd.choice([x for x in range(-60, 61) if x not in (0,)])
                    TH = (jj * A) % M; thv = TH / M
                else:
                    TH = int(th * M); thv = th
                eT = (j * A) % M
                U = eT if side == 'L' else (eT - TH) % M
                which = 'e' if side == 'L' else 'f'
                for cl in (0, 1):
                    for cr in (0, 1):
                        N = F[kmax + 1] + F[kmax] + 2
                        W = word(U, TH, cl, cr, N)
                        nv = 0; nm = 0
                        pat = []; ks = []
                        mn = min(thv, 1 - thv)
                        for k in range(kmin, kmax + 1):
                            q, Q = F[k], F[k + 1]
                            b = mism(W, q, Q)
                            v = violates(b, q, Q, C_WORST)
                            if v == 'r>=3': r3 += 1
                            nv += bool(v)
                            m, mine = mech(b, U, TH, q, Q, which)
                            nm += m
                            if 1 / (2.2 * F[k]) < mn / 3 and F[k] > 3 * abs(j):
                                pat.append(tuple(mine)); ks.append(k)
                        tot += 1
                        minviol = min(minviol, nv); minmech = min(minmech, nm)
                        # item 4 claims on the positions of e's own mismatch
                        if j >= 0:
                            ok = all(p in ((), (j,)) for p in pat) and all((pat[x] == ()) != (pat[x + 1] == ()) for x in range(len(pat) - 1))
                        else:
                            ok = all(p == (F[k + 1] - abs(j),) for k, p in zip(ks, pat))
                        ok = ok and len(pat) >= 5
                        if not ok:
                            bad_pos += 1
                            if bad_pos <= 5: print('POSITION CLAIM FAILS', j, side, thv, cl, cr, pat)
    print('orbit cases', tot, 'position-claim failures', bad_pos, 'r>=3 levels', r3)
    print('min #levels violating worst-case chain', minviol, ' min #levels where the proof mechanism fires', minmech, 'of', kmax - kmin + 1)

if mode == 'rule':
    # item 3 rule for endpoints off the orbit: no mismatch of e at level k iff e lies in a short gap at level k+1
    rnd = random.Random(11)
    fails = 0; tests = 0
    for case in range(150):
        U = rnd.randrange(M); TH = int(rnd.uniform(0.02, 0.98) * M)
        cl, cr = rnd.random() < .5, rnd.random() < .5
        N = F[18] + 5
        W = word(U, TH, cl, cr, N)
        for k in range(6, 16):
            q, Q = F[k], F[k + 1]
            b = mism(W, q, Q); at = attribute(b, U, TH, q)
            for which, Ue in (('e', U), ('f', (U + TH) % M)):
                mine = [i for i, a in zip(b, at) if a == which]
                # gap containing endpoint among points i < F[k+2]
                right = min((i * A - Ue) % M for i in range(F[k + 2]))
                left = min((Ue - i * A) % M for i in range(F[k + 2]))
                gap = right + left
                dk = abs(F[k] * A - round(F[k] * A / M) * M)
                dk1 = abs(F[k + 1] * A - round(F[k + 1] * A / M) * M)
                short = abs(gap - dk1) < abs(gap - dk)
                tests += 1
                if (len(mine) == 0) != short: fails += 1
                if len(mine) > 1: print('two mismatches from one endpoint!')
    print('rule tests', tests, 'failures', fails)
