"""Explicit reduction for the four examples: relations on S, basis h, C with (1,G) = C h on S,
D = Pi_S A^+(z) C(Mz) (for sigma^q: A_q, M^q) with h = D h(Mz) on S; factor det D and the
denominators; restrict to S via a parametrisation psi(t, y); and scan the orbit (mod P) for zeros
of the numerator/denominator of det D and of the denominator of C, levels k <= 24 in the class.
"""
from sympy import (symbols, Matrix, eye, zeros, factor, together, fraction, simplify, Integer,
                   cancel, Poly)
from common import *

t, y, y1, y2 = symbols('t y y1 y2')


def Mz_of(z, M):
    d = len(M)
    out = []
    for a in range(d):
        e = Integer(1)
        for b in range(d):
            e *= z[b] ** M[a][b]
        out.append(e)
    return out


def reduce_example(name, sig, pi, q, cls, rels, hidx, param, ks):
    d = len(sig); l = len(sig[0]); M = incidence(sig)
    A, z = A_sym(sig)
    # system of sigma^q
    Aq = eye(d); zz = list(z); Mq = (Matrix(M) ** q).tolist()
    for j in range(q):
        Aq = Aq * A.subs(dict(zip(z, zz)), simultaneous=True)
        zz = Mz_of(zz, M)
    Aplus = Matrix.diag(Integer(1), Aq)
    R = Matrix(rels(z))                       # rows: relations r with r.(1,G) = 0 on S
    T = [i for i in range(d + 1) if i not in hidx]
    RT = R[:, T]; RS = R[:, hidx]
    CT = -RT.inv() * RS                       # f_T = CT h
    C = zeros(d + 1, len(hidx))
    for j, i in enumerate(hidx): C[i, j] = 1
    for j, i in enumerate(T): C[i, :] = CT[j, :]
    MqZ = Mz_of(list(z), Mq)
    CM = C.subs(dict(zip(z, MqZ)), simultaneous=True)
    D = (Aplus * CM)[hidx, :]
    sub = dict(zip(z, param))
    DS = D.subs(sub).applyfunc(cancel)
    CS = C.subs(sub).applyfunc(cancel)
    detD = factor(cancel(DS.det()))
    denC = factor(cancel(fraction(together(RT.det().subs(sub)))[0]))
    dens = set()
    for e in DS:
        dens.add(factor(fraction(cancel(e))[1]))
    print(f'== {name}, class {cls} mod {q}; basis h = {["1" if i == 0 else "G%d" % (i - 1) for i in hidx]}')
    print('   S parametrised by z =', param)
    print('   C restricted to S (rows 1, G0, ...):', CS.tolist())
    print('   minor det R_T on S (denominator of C):', denC)
    print('   D on S:', DS.tolist())
    print('   denominators of entries of D on S:', dens)
    print('   det D on S:', detD)
    # orbit scan mod P
    detnum, detden = fraction(cancel(D.det()))
    cden = fraction(together(RT.det()))[0]
    bad = []
    for k in ks:
        zk = point_mod(M, pi, k, l, P)
        sv = dict(zip(z, zk))
        vals = [int(Poly(e, *z).eval(tuple(zk)) % P) if e.free_symbols else int(e) % P
                for e in (detnum, detden, cden)]
        if 0 in vals: bad.append((k, vals))
    print('   levels k in', ks, 'with det D numerator / denominator / C-denominator = 0 mod P:', bad or 'none')


def main():
    z0, z1, z2, z3 = symbols('z0:4')
    # i_r0: (01,20,20), pi=001; S = diagonal from k=2 on; relations U and W=(-z0,1,z0 z2) global
    reduce_example('i_r0 (01,20,20) pi=001', [[0, 1], [2, 0], [2, 0]], [0, 0, 1], 1, 0,
                   lambda z: [[-1, 1 - z[0], 1 - z[1], 1 - z[2]], [0, -z[0], 1, z[0] * z[2]]],
                   [0, 1], [t, t, t], list(range(2, 25)))
    # i_r2: (01,03,03,21), pi=1110; W = (-z0, 1, -z2, 1) global
    sig = [[0, 1], [0, 3], [0, 3], [2, 1]]; M = incidence(sig)
    basis, perp, base = lattice(M, [1, 1, 1, 0], 1, 0, 4)
    print('i_r2 Lambda', basis, 'consts', [sum(b[i] * vk(M, [1, 1, 1, 0], base)[i] for i in range(4)) for b in basis])
    reduce_example('i_r2 (01,03,03,21) pi=1110', sig, [1, 1, 1, 0], 1, 0,
                   lambda z: [[-1, 1 - z[0], 1 - z[1], 1 - z[2], 1 - z[3]], [0, -z[0], 1, -z[2], 1]],
                   [0, 1, 2], PARAM_I_R2(basis), list(range(1, 25)))
    # ii: (02,31,30,12), pi=0001, q=2
    sig = [[0, 2], [3, 1], [3, 0], [1, 2]]; M = incidence(sig)
    U = lambda z: [-1] + [1 - zb for zb in z]
    reduce_example('ii (02,31,30,12) pi=0001', sig, [0, 0, 0, 1], 2, 0,
                   lambda z: [U(z), [0, -z[0], -z[0], 1, z[0] * z[3]]],
                   [0, 1, 2], [t * y, t * y, t * y ** 2, t], list(range(4, 25, 2)))
    A, zs = A_sym(sig)

    def rel_odd(z):
        Mz = Mz_of(list(z), M)
        w = Matrix([[-Mz[0], -Mz[0], 1, Mz[0] * Mz[3]]])
        Az = A.subs(dict(zip(zs, z)), simultaneous=True)
        return [U(z), [0] + list(w * Az.adjugate())]
    reduce_example('ii (02,31,30,12) pi=0001', sig, [0, 0, 0, 1], 2, 1, rel_odd,
                   [0, 1, 2], [t, t * y, t * y, t], list(range(5, 25, 2)))
    # iii: (011,013,031,032), pi=0001; S = diagonal from k=2; W = (-z0(1+z1), 1, 1, 1) on z1 = z3
    reduce_example('iii (011,013,031,032) pi=0001', [[0, 1, 1], [0, 1, 3], [0, 3, 1], [0, 3, 2]], [0, 0, 0, 1], 1, 0,
                   lambda z: [[-1, 1 - z[0], 1 - z[1], 1 - z[2], 1 - z[3]], [0, -z[0] * (1 + z[1]), 1, 1, 1]],
                   [0, 2, 3], [t, t, t, t], list(range(2, 25)))


def PARAM_I_R2(basis):
    # Lambda has rank 1 here; solve z^nu = 1 by z3 = t and the free coordinates
    # Lambda = Z(0,-1,1,0) with constant 0: S = {z1 = z2}; t = z3, y1 = z0/z3, y2 = z1/z3
    return [t * y1, t * y2, t * y2, t]


if __name__ == '__main__':
    import sys
    main()
