import sys, math, random
from fractions import Fraction
import search as s
import sympy as sp

P1, P2 = (1 << 61) - 1, 1000000007

def detA_poly(sig):
    d = len(sig); l = len(sig[0])
    z = sp.symbols('z0:%d' % d)
    A = sp.zeros(d, d)
    for b in range(d):
        pre = sp.Integer(1)
        for j in range(l):
            a = sig[b][j]
            A[a, b] += pre
            pre *= z[sig[b][j]]
    return sp.Poly(sp.expand(A.det()), *z), z

def h3_status(sig, pi, kmax=30):
    d = len(sig); l = len(sig[0])
    P, z = detA_poly(sig)
    if P.is_zero:
        return 'det==0', []
    M = sp.Matrix([[sig[a].count(b) for b in range(d)] for a in range(d)])
    terms = P.terms()
    zeros = []
    v = sp.Matrix(pi)
    for k in range(kmax + 1):
        if k > 0:
            v = M * v
        nz = False
        for p in (P1, P2):
            e2 = pow(l, k, p - 1)
            tot = 0
            for mon, c in terms:
                deg = sum(mon)
                e3 = sum(mon[i] * int(v[i]) for i in range(d))
                tot += int(c) * pow(2, deg * e2, p) * pow(pow(3, e3, p), p - 2, p)
            if tot % p:
                nz = True
        if not nz:
            zeros.append(k)
    return 'ok', zeros

def periodic(seq, start, maxp=400):
    return s.ev_periodic(seq, start, maxp)

if __name__ == '__main__':
    seed = int(sys.argv[1])
    rows = s.main(seed)
    stats = {}
    lines = []
    for r in rows:
        kind, d, l, sig, pi, per, cand, ok, bits = r
        u = s.fixed_word(sig, s.V)
        uper = s.ev_periodic(u, s.N // 2)
        st, zeros = h3_status(sig, pi, 20)
        M = [[sig[a].count(b) for b in range(d)] for a in range(d)]
        # density
        w = [pi[a] for a in u]
        rho = sum(w) / len(w)
        key = ('evper' if per else 'aper', 'u_per' if uper else 'u_aper', st if st != 'ok' else ('h3zeros' if zeros else 'h3ok'),
               'rational' if (cand is not None and ok) else ('cand_fail' if cand is not None else 'none'))
        stats[key] = stats.get(key, 0) + 1
        if per and not uper:
            lines.append(('evper_with_aper_u', sig, pi, per, str(cand), ok))
        if st == 'ok' and zeros and max(zeros) >= 5:
            lines.append(('late_det_zero', sig, pi, zeros))
    for k in sorted(stats):
        print(k, stats[k])
    for L in lines[:30]:
        print(L)
