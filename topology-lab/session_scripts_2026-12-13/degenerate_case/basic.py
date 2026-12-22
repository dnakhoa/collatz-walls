"""Basic data: M, eigenvalues, q, Lambda per class, r, det A symbolic and along the orbit."""
import sys
from sympy import Matrix, factor
from common import *

EX = {
    'i_a (01,20,20) pi=001': ([[0, 1], [2, 0], [2, 0]], [0, 0, 1]),
    'i_b (01,20,20) pi=010': ([[0, 1], [2, 0], [2, 0]], [0, 1, 0]),
    'i_c (01,20,20) pi=100': ([[0, 1], [2, 0], [2, 0]], [1, 0, 0]),
    'ii (02,31,30,12) pi=0001': ([[0, 2], [3, 1], [3, 0], [1, 2]], [0, 0, 0, 1]),
    'iii (011,013,031,032) pi=0001': ([[0, 1, 1], [0, 1, 3], [0, 3, 1], [0, 3, 2]], [0, 0, 0, 1]),
}


def primitive(M):
    d = len(M); X = Matrix(M) ** (d * d)
    return all(x > 0 for x in X)


def main(names):
    for name in names:
        sig, pi = EX[name]
        d = len(sig); l = len(sig[0]); M = incidence(sig)
        q = torsion_q(M)
        A, z = A_sym(sig)
        dA = factor(A.det())
        u = fixed_point(sig, 4000); w = [pi[a] for a in u]
        print('==', name, 'l', l, 'M', M, 'primitive', primitive(M))
        print('   eigenvalues', Matrix(M).eigenvals(), 'q', q)
        print('   det A =', dA)
        zs = []
        for k in range(0, 17):
            zk = point_mod(M, pi, k, l, P)
            if det_mod(A_num(sig, zk, P), P) == 0: zs.append(k)
        print('   det A(z^(k)) = 0 mod P for k in', zs, '(k<=16)')
        for cls in range(q):
            basis, perp, base = lattice(M, pi, q, cls, d)
            consts = [sum(b[i] * vk(M, pi, base)[i] for i in range(d)) for b in basis]
            print(f'   class {cls} mod {q}: Lambda {basis} consts nu.v_k {consts}; r = {d - len(basis) - 1}')
        print('   v_0..v_5', [vk(M, pi, k) for k in range(6)])
        print('   coded word prefix', ''.join(map(str, w[:60])))


if __name__ == '__main__':
    main(sys.argv[1:] or list(EX))
