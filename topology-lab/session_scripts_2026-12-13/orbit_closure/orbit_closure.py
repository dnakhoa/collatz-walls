"""Orbit closure data for l-uniform substitutions with a 0/1 coding.

For each example: incidence matrix M (M[a][b] = number of b in sigma(a)), eigenvalues,
v_k = M^k pi, the non-degeneracy modulus q (ratios of eigenvalues, 1 included, that are
roots of unity), and for each residue r mod q the lattice
  Lambda_r = { nu in Z^d : |nu| = 0, nu . v_k constant for all large k = r mod q }
with its constants chi (exponent c with nu . v_k = c), and rank(Z^d / Lambda_r) = r_S + 1.
Exact integer arithmetic (sympy) except the eigenvalue root-of-unity test (numerical).
"""
import itertools, cmath, math
from sympy import Matrix, ilcm, eye

def incidence(sig, d):
    return [[sig[a].count(b) for b in range(d)] for a in range(d)]

def fixed_point(sig, n):
    u = [0]
    while len(u) < n:
        u = [x for a in u for x in sig[a]]
    return u[:n]

def nondeg_modulus(M):
    ev = [complex(e) for e in Matrix(M).eigenvals(multiple=True)]
    ev = [e for e in ev if abs(e) > 1e-9] + [1.0 + 0j]
    q = 1
    for a in ev:
        for b in ev:
            z = a / b
            if abs(abs(z) - 1) < 1e-9:
                for o in range(1, 61):
                    if abs(z**o - 1) < 1e-7:
                        q = ilcm(q, o); break
    return int(q), Matrix(M).eigenvals()

def lattice_data(M, pi, q, r, k0):
    d = len(M)
    Mm = Matrix(M); P = Matrix(pi)
    v = lambda k: (Mm**k) * P
    ks = [k0 + r + q*j for j in range(d + 3)]
    # nu with |nu| = 0 and nu.(v_{k+q} - v_k) = 0 for the window
    rows = [[1]*d] + [list((v(k+q) - v(k)).T) for k in ks]
    A = Matrix(rows)
    ns = A.nullspace()
    # integer, saturated basis: clear denominators then take the lattice Z^d cap span
    basis = []
    for b in ns:
        den = ilcm(*[x.q for x in b]) if len(b) else 1
        basis.append([int(x*den) for x in b])
    # saturate: Z^d cap Q-span via Smith-like reduction (small d: use hermite of kernel of complement)
    if basis:
        B = Matrix(basis)
        # rows spanning the Q-span; saturation = integer kernel of the integer kernel
        K1 = B.nullspace()  # vectors orthogonal to span
        if K1:
            C = Matrix([[int(x*ilcm(*[y.q for y in k])) for x in k] for k in K1])
            sat = C.nullspace()
            basis = [[int(x*ilcm(*[y.q for y in s])) for x in s] for s in sat]
    consts = [int((Matrix([b]) * v(ks[0]))[0]) for b in basis]
    return basis, consts

EXAMPLES = {
    'sigma1 (012,120,201)': ([[0,1,2],[1,2,0],[2,0,1]], [[1,1,0],[1,0,0]]),
    'sigma2 (0112,2010,0021)': ([[0,1,1,2],[2,0,1,0],[0,0,2,1]], [[1,1,0],[1,0,0]]),
    'sec159 (01201,10210,20212)': ([[0,1,2,0,1],[1,0,2,1,0],[2,0,2,1,2]], [[1,1,0]]),
}

def run(examples):
    for name, (sig, pis) in examples.items():
        d = len(sig); l = len(sig[0])
        M = incidence(sig, d)
        q, ev = nondeg_modulus(M)
        print(f'== {name}: l={l}, M={M}, eigenvalues={dict(ev)}, q0={q}')
        for pi in pis:
            Mm = Matrix(M); P = Matrix(pi)
            vs = [list(((Mm**k)*P).T) for k in range(6)]
            Wdim = Matrix.hstack(Matrix([1]*d), *[(Mm**k)*P for k in range(d, 2*d)]).rank()
            print(f'   pi={pi}: v_0..v_5 = {vs}; dim W (k>=d) = {Wdim}')
            for r in range(q):
                basis, consts = lattice_data(M, pi, q, r, k0=q*((d+q-1)//q))
                print(f'     k = {r} mod {q}: Lambda basis {basis}, constants nu.v_k = {consts}, '
                      f'rank Z^d/Lambda = {d - len(basis)}')

if __name__ == '__main__':
    run(EXAMPLES)
