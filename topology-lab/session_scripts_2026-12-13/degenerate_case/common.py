"""Shared helpers for the degenerate-case checks (orbit closure S, restricted series, A matrix)."""
import cmath
from fractions import Fraction
from sympy import Matrix, ilcm, symbols, zeros, Integer, expand, Poly

P = (1 << 61) - 1


def incidence(sig):
    d = len(sig)
    return [[sig[a].count(b) for b in range(d)] for a in range(d)]


def fixed_point(sig, n):
    u = [0]
    while len(u) < n:
        u = [x for a in u for x in sig[a]]
    return u[:n]


def torsion_q(M):
    ev = [complex(e) for e in Matrix(M).eigenvals(multiple=True)]
    ev = [e for e in ev if abs(e) > 1e-9] + [1.0 + 0j]
    q = 1
    for a in ev:
        for b in ev:
            z = a / b
            if abs(abs(z) - 1) < 1e-9:
                for o in range(1, 61):
                    if abs(z ** o - 1) < 1e-7:
                        q = int(ilcm(q, o)); break
    return q


def vk(M, pi, k):
    return list((Matrix(M) ** k) * Matrix(pi))


def lattice(M, pi, q, cls, k0):
    """Saturated Lambda for levels k = cls mod q (k >= k0): nu with |nu|=0, nu.v_k constant."""
    d = len(M)
    Mm = Matrix(M); Pv = Matrix(pi)
    v = lambda k: (Mm ** k) * Pv
    base = k0 + ((cls - k0) % q)
    ks = [base + q * j for j in range(d + 3)]
    rows = [[1] * d] + [list((v(k + q) - v(k)).T) for k in ks]
    ns = Matrix(rows).nullspace()
    basis = []
    for b in ns:
        den = ilcm(*[x.q for x in b]) if len(b) else 1
        basis.append([int(x * den) for x in b])
    if basis:
        B = Matrix(basis)
        K1 = B.nullspace()
        if K1:
            C = Matrix([[int(x * ilcm(*[y.q for y in k])) for x in k] for k in K1])
            sat = C.nullspace()
            basis = [[int(x * ilcm(*[y.q for y in s])) for x in s] for s in sat]
        # else Lambda is everything of degree 0... handled: B full rank d means impossible (|nu|=0 row)
    perp = Matrix(basis).nullspace() if basis else [Matrix([1 if i == j else 0 for i in range(d)]) for j in range(d)]
    perp = [[int(x * ilcm(*[y.q for y in s])) for x in s] for s in perp]
    return basis, perp, base


def A_sym(sig):
    d = len(sig); l = len(sig[0])
    z = symbols('z0:%d' % d)
    A = zeros(d, d)
    for b in range(d):
        pre = Integer(1)
        for j in range(l):
            a = sig[b][j]
            A[a, b] += pre
            pre *= z[sig[b][j]]
    return A, z


def A_num(sig, zv, mod=None):
    """A evaluated at a numeric point zv (Fractions or ints mod `mod`)."""
    d = len(sig); l = len(sig[0])
    A = [[0] * d for _ in range(d)]
    for b in range(d):
        pre = 1
        for j in range(l):
            a = sig[b][j]
            A[a][b] = A[a][b] + pre
            pre = pre * zv[sig[b][j]]
            if mod: pre %= mod; A[a][b] %= mod
    return A


def point(M, pi, K, l):
    v = vk(M, pi, K)
    return [Fraction(2 ** (l ** K), 3 ** int(x)) for x in v]


def point_mod(M, pi, K, l, mod):
    v = vk(M, pi, K)
    return [pow(2, l ** K, mod) * pow(pow(3, int(x), mod), -1, mod) % mod for x in v]


def det_mod(A, mod):
    A = [row[:] for row in A]; n = len(A); det = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] % mod), None)
        if piv is None: return 0
        if piv != c: A[c], A[piv] = A[piv], A[c]; det = -det
        det = det * A[c][c] % mod
        inv = pow(A[c][c], -1, mod)
        for r in range(c + 1, n):
            f = A[r][c] * inv % mod
            if f:
                for k in range(c, n): A[r][k] = (A[r][k] - f * A[c][k]) % mod
    return det % mod


def rank_mod(rows, mod):
    rows = [[x % mod for x in r] for r in rows]
    rk = 0; ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((r for r in range(rk, len(rows)) if rows[r][c]), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][c], -1, mod)
        rows[rk] = [x * inv % mod for x in rows[rk]]
        for r in range(len(rows)):
            if r != rk and rows[r][c]:
                f = rows[r][c]
                rows[r] = [(x - f * y) % mod for x, y in zip(rows[r], rows[rk])]
        rk += 1
    return rk


def nullspace_mod(rows, ncol, mod):
    """Basis of {x : rows x = 0} over F_mod."""
    rows = [[x % mod for x in r] for r in rows]
    pivcols = []; rk = 0
    for c in range(ncol):
        piv = next((r for r in range(rk, len(rows)) if rows[r][c]), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][c], -1, mod)
        rows[rk] = [x * inv % mod for x in rows[rk]]
        for r in range(len(rows)):
            if r != rk and rows[r][c]:
                f = rows[r][c]
                rows[r] = [(x - f * y) % mod for x, y in zip(rows[r], rows[rk])]
        pivcols.append(c); rk += 1
    free = [c for c in range(ncol) if c not in pivcols]
    basis = []
    for fc in free:
        x = [0] * ncol; x[fc] = 1
        for i, pc in enumerate(pivcols):
            x[pc] = (-rows[i][fc]) % mod
        basis.append(x)
    return basis
