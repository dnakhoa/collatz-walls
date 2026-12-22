"""2-adic check of the reduction at orbit points z^(K).

For each example and level K (on the right component S): compute x = (1, G_0, ..., G_{d-1})(z^(K))
modulo 2^N exactly (integers), and
  (a) LLL-reduce the relation lattice {c in Z^{d+1} : c.x = 0 mod 2^N}; count short vectors
      (log2 norm < N/(d+1) - 40; the generic size is about N/(d+1));
  (b) check that the short vectors span the same Q-space as the values at z^(K) of the explicit
      formal relations on S (the universal one U and the left-kernel relation W);
  (c) LLL the lattice of relations among the values of a basis subfamily h: predicted none short.
Exact integer arithmetic; sympy DomainMatrix.lll.
"""
import sys, math
from fractions import Fraction
from sympy import Matrix, ZZ, QQ, symbols, Rational
from sympy.polys.matrices import DomainMatrix
from common import *
from lll import lll


def values_mod(sig, M, pi, K, N):
    d = len(sig); l = len(sig[0]); mod = 1 << N
    zK = [pow(2, l ** K, mod) * pow(3 ** int(x), -1, mod) % mod for x in vk(M, pi, K)]
    nterms = N // (l ** K) + 2
    u = fixed_point(sig, nterms)
    G = [0] * d; mono = 1
    for i in range(nterms):
        G[u[i]] = (G[u[i]] + mono) % mod
        mono = mono * zK[u[i]] % mod
    return [1] + G


def lll_short(x, N, margin=40):
    m = len(x); mod = 1 << N
    rows = [[mod] + [0] * (m - 1)]
    for i in range(1, m):
        r = [(-x[i]) % mod] + [0] * (m - 1); r[i] = 1
        rows.append(r)
    vecs = [list(v) for v in lll(rows)]
    norms = [0.5 * math.log2(max(1, sum(int(v) ** 2 for v in vec))) for vec in vecs]
    thr = N / m - margin
    short = [vec for vec, nb in zip(vecs, norms) if nb < thr]
    return short, sorted(round(nb, 1) for nb in norms)


def predicted(name, sig, M, pi, K):
    """Values at z^(K) of a basis of the formal relations on S (vectors over Q of length d+1)."""
    d = len(sig); l = len(sig[0])
    z = point(M, pi, K, l)
    U = [Fraction(-1)] + [1 - zb for zb in z]
    if name.startswith('i_r0'):           # rule 01,20,20: W = (-z0, 1, z0 z2)
        W = [0, -z[0], Fraction(1), z[0] * z[2]]
    elif name.startswith('i_r2'):         # rule 01,03,03,21: W = (-z0, 1, -z2, 1)
        W = [0, -z[0], Fraction(1), -z[2], Fraction(1)]
    elif name.startswith('iii'):          # rule 011,013,031,032 on z1 = z3: W = (-z0(1+z1), 1, 1, 1)
        W = [0, -z[0] * (1 + z[1]), Fraction(1), Fraction(1), Fraction(1)]
    elif name.startswith('ii'):           # rule 02,31,30,12; on S_even W = (-z0, -z0, 1, z0 z3)
        if K % 2 == 0:
            W = [0, -z[0], -z[0], Fraction(1), z[0] * z[3]]
        else:                              # on S_odd: W(Mz) adj A(z)
            Mz = point(M, pi, K + 1, l)
            w = Matrix([[-Mz[0], -Mz[0], 1, Mz[0] * Mz[3]]])
            A = Matrix(A_num(sig, z))
            row = w * A.adjugate()
            W = [0] + [Fraction(int(v.p), int(v.q)) for v in row]
    return [U, W]


def rank_Q(vecs):
    return Matrix([[Rational(v.numerator, v.denominator) if isinstance(v, Fraction) else v for v in r] for r in vecs]).rank()


EX = {
    'i_r0 (01,20,20) pi=001': ([[0, 1], [2, 0], [2, 0]], [0, 0, 1], [0, 1], [2, 3, 4]),
    'i_r2 (01,03,03,21) pi=1110': ([[0, 1], [0, 3], [0, 3], [2, 1]], [1, 1, 1, 0], [0, 1, 2], [2, 3, 4]),
    'ii (02,31,30,12) pi=0001': ([[0, 2], [3, 1], [3, 0], [1, 2]], [0, 0, 0, 1], [0, 1, 2], [3, 4, 5, 6]),
    'iii (011,013,031,032) pi=0001': ([[0, 1, 1], [0, 1, 3], [0, 3, 1], [0, 3, 2]], [0, 0, 0, 1], [0, 2, 3], [2, 3]),
}


def persistent(vecs, x_big, Nbig):
    mod = 1 << Nbig
    return [v for v in vecs if sum(int(c) * xi for c, xi in zip(v, x_big)) % mod == 0]


def main(N=1200):
    for name, (sig, pi, hidx, Ks) in EX.items():
        d = len(sig); M = incidence(sig)
        print('==', name, 'basis h =', ['1' if i == 0 else f'G{i-1}' for i in hidx])
        for K in Ks:
            x = values_mod(sig, M, pi, K, N)
            xb = values_mod(sig, M, pi, K, 3 * N)
            m = len(x); mod = 1 << N
            rows = [[mod] + [0] * (m - 1)] + [[(-x[i]) % mod] + [1 if j == i else 0 for j in range(1, m)] for i in range(1, m)]
            red = [list(v) for v in lll(rows)]
            norms = sorted(round(0.5 * math.log2(sum(int(c) ** 2 for c in v)), 1) for v in red)
            rel = persistent(red, xb, 3 * N)
            pred = predicted(name, sig, M, pi, K)
            pred_hold = all(sum(int(c * 1) if False else 0 for c in p) == 0 for p in pred)
            # predicted relations hold mod 2^(3N)?
            ph = []
            for p in pred:
                den = 1
                for c in p: den = den * Fraction(c).denominator // math.gcd(den, Fraction(c).denominator)
                ci = [int(Fraction(c) * den) for c in p]
                ph.append(sum(a * b for a, b in zip(ci, xb)) % (1 << (3 * N)) == 0)
            rp = rank_Q(pred)
            rboth = rank_Q(pred + [[Fraction(int(v)) for v in r] for r in rel])
            xh = [x[i] for i in hidx]; xhb = [xb[i] for i in hidx]; mh = len(xh)
            rows = [[mod] + [0] * (mh - 1)] + [[(-xh[i]) % mod] + [1 if j == i else 0 for j in range(1, mh)] for i in range(1, mh)]
            redh = [list(v) for v in lll(rows)]
            normsh = sorted(round(0.5 * math.log2(sum(int(c) ** 2 for c in v)), 1) for v in redh)
            relh = persistent(redh, xhb, 3 * N)
            print(f'  K={K}: (1,G): reduced-basis log2 norms {norms}; {len(rel)} of them vanish mod 2^{3*N}; '
                  f'predicted relations hold mod 2^{3*N}: {ph}; rank pred {rp}; rank(pred + found) {rboth}')
            print(f'        h: log2 norms {normsh}; {len(relh)} vanish mod 2^{3*N}')


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1200)
