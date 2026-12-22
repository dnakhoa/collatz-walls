"""Rank of (1, G) restricted to the orbit-closure component S over its function field, by generic
specialisation: restrict to the curve {t*w : t} for a random point w of S (mod P); count the
polynomial relations of t-degree <= e (truncated at t^T, T >> (d+1)(e+1)); the increments
N(e+1)-N(e) stabilise at (d+1) - rank.  Also the rank of chosen subfamilies.
"""
import sys, random
from common import *

EX = {
    'i_r0 (01,20,20) pi=001': ([[0, 1], [2, 0], [2, 0]], [0, 0, 1]),
    'i_r2 (01,03,03,21) pi=1110': ([[0, 1], [0, 3], [0, 3], [2, 1]], [1, 1, 1, 0]),
    'ii (02,31,30,12) pi=0001': ([[0, 2], [3, 1], [3, 0], [1, 2]], [0, 0, 0, 1]),
    'iii (011,013,031,032) pi=0001': ([[0, 1, 1], [0, 1, 3], [0, 3, 1], [0, 3, 2]], [0, 0, 0, 1]),
    'nondeg sigma2 (0112,2010,0021) pi=100': ([[0, 1, 1, 2], [2, 0, 1, 0], [0, 0, 2, 1]], [1, 0, 0]),
}


def series_on_curve(sig, w, T):
    d = len(sig)
    u = fixed_point(sig, T)
    g = [[0] * T for _ in range(d + 1)]
    g[0][0] = 1
    mono = 1
    for i in range(T):
        a = u[i]
        g[1 + a][i] = mono
        mono = mono * w[a] % P
    return g


def relations_dim(g, cols, e, T):
    """dim of {p in F_P[t]^{cols}, deg <= e : sum p_c g_c = 0 mod t^T}."""
    ncol = len(cols) * (e + 1)
    rows = []
    for n in range(T):
        row = []
        for c in cols:
            for j in range(e + 1):
                row.append(g[c][n - j] if n - j >= 0 else 0)
        rows.append(row)
    return ncol - rank_mod(rows, P)


def random_point_on_S(M, pi, q, cls, l, rng):
    d = len(M)
    basis, perp, base = lattice(M, pi, q, cls, d)
    zk = point_mod(M, pi, base, l, P)
    s = [rng.randrange(2, P - 1) for _ in perp]
    w = []
    for b in range(d):
        x = zk[b]
        for i, pv in enumerate(perp):
            x = x * pow(s[i], int(pv[b]) % (P - 1), P) % P
        w.append(x)
    # check w lies on S
    for nu in basis:
        c = int(sum(nu[i] * vk(M, pi, base)[i] for i in range(d)))
        lhs = 1
        for i in range(d):
            lhs = lhs * pow(w[i], int(nu[i]) % (P - 1), P) % P
        assert lhs == pow(pow(3, c % (P - 1), P), -1, P)
    return w, d - len(basis) - 1


def analyse(name, subfams, T=260, es=(4, 5, 6, 7)):
    sig, pi = EX[name]
    d = len(sig); l = len(sig[0]); M = incidence(sig); q = torsion_q(M)
    rng = random.Random(5)
    print('==', name, 'q', q)
    for cls in range(q):
        w, r = random_point_on_S(M, pi, q, cls, l, rng)
        g = series_on_curve(sig, w, T)
        allc = list(range(d + 1))
        N = [relations_dim(g, allc, e, T) for e in es]
        inc = [N[i + 1] - N[i] for i in range(len(N) - 1)]
        print(f'  class {cls}: r={r}; N(e) for e={es}: {N}; increments {inc} => rank {d + 1 - inc[-1]}')
        for sf in subfams:
            Ns = [relations_dim(g, sf, e, T) for e in es]
            print(f'     subfamily {sf} (0 = the constant 1, a+1 = G_a): N(e) = {Ns}')


if __name__ == '__main__':
    SUB = {
        'i_r0 (01,20,20) pi=001': [[0, 1], [0, 2], [0, 3], [0, 1, 2]],
        'i_r2 (01,03,03,21) pi=1110': [[0, 1, 2], [0, 1, 3], [0, 1, 2, 4], [0, 1, 2, 3]],
        'ii (02,31,30,12) pi=0001': [[0, 1, 2], [0, 1, 3], [0, 1, 4], [0, 1, 2, 3], [0, 1, 2, 4]],
        'iii (011,013,031,032) pi=0001': [[0, 1, 2], [0, 1, 4], [0, 1, 2, 3], [0, 1, 2, 4]],
        'nondeg sigma2 (0112,2010,0021) pi=100': [[0, 1, 2]],
    }
    for name in (sys.argv[1:] or list(EX)):
        analyse(name, SUB[name])


def bases(name, rank_by_class, T=300, e=8):
    """All subfamilies containing the constant (index 0) of size = rank that have no relation of
    t-degree <= e on the specialised curve."""
    import itertools
    sig, pi = EX[name]
    d = len(sig); l = len(sig[0]); M = incidence(sig); q = torsion_q(M)
    rng = random.Random(9)
    for cls in range(q):
        w, r = random_point_on_S(M, pi, q, cls, l, rng)
        g = series_on_curve(sig, w, T)
        s = rank_by_class[cls]
        good = [list(c) for c in itertools.combinations(range(d + 1), s) if 0 in c
                and relations_dim(g, list(c), e, T) == 0]
        print(f'  {name} class {cls}: independent subfamilies of size {s} containing 1: {good}')
