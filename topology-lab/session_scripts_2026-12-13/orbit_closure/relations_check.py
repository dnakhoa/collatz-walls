"""Item 6 sanity checks.

For each (sigma, pi) and level K (K >= d, residue class r = K mod q0):
 (a) 2-adic: x = (1, G_0(z^(K)), ..., G_{d-1}(z^(K))) mod 2^NBITS, z^(K)_a = 2^(l^K) 3^-(M^K pi)_a;
     LLL on the lattice {c in Z^(d+1): c.x = 0 mod 2^NBITS}; report log2 of the norms of the
     reduced basis (a genuine relation shows up as a vector far below 2^(NBITS/(d+1))).
 (b) formal: relations p.(1, rho(G)) = 0 on S_r with p_a in the span of rho(z^n), |n| <= e,
     truncated at total degree < T, computed modulo the prime P; their specialisations at z^(K).
 (c) every short LLL vector lies in the F_P-span of the specialisations, and the ranks agree.
"""
import sys, math
sys.path.insert(0, '.')
from orbit_closure import incidence, fixed_point, nondeg_modulus, lattice_data
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ

NBITS = 300
P = (1 << 61) - 1

def vk(M, pi, k):
    return [int(x) for x in (Matrix(M)**k) * Matrix(pi)]

def twoadic_values(sig, M, pi, K, nbits):
    d, l = len(sig), len(sig[0])
    mod = 1 << nbits
    inv3 = pow(3, -1, mod)
    v = vk(M, pi, K)
    z = [(pow(2, l**K, mod) * pow(inv3, v[a], mod)) % mod for a in range(d)]
    nterms = nbits // (l**K) + 2
    u = fixed_point(sig, nterms)
    G = [0]*d; prod = 1
    for i in range(nterms):
        G[u[i]] = (G[u[i]] + prod) % mod
        prod = prod * z[u[i]] % mod
    return [1] + G

def lll_relations(x, nbits):
    m = len(x); mod = 1 << nbits
    rows = []
    for i in range(1, m):
        r = [0]*m; r[i] = 1; r[0] = (-x[i]) % mod
        rows.append(r)
    r = [0]*m; r[0] = mod; rows.append(r)
    from lll import lll
    vecs = lll(rows)
    for c in vecs:
        assert sum(ci*xi for ci, xi in zip(c, x)) % mod == 0
    vecs.sort(key=lambda c: sum(a*a for a in c))
    return vecs

def formal_relations(sig, M, pi, q, r, kb, e, T):
    """Relations over the coordinate ring of S_r, modulo P. kb = base level, kb = r mod q."""
    d = len(sig)
    vb = vk(M, pi, kb)
    win = [vk(M, pi, kb + q*j) for j in range(1, d + 3)]
    def key(n):
        return (sum(n),) + tuple(sum(a*(w[i] - vb[i]) for i, a in enumerate(n)) for w in win)
    def fac(n):  # 3^(-n.v_kb) mod P
        s = sum(a*b for a, b in zip(n, vb))
        return pow(3, -s, P) if s >= 0 else pow(3, -s, P)
    inv3 = pow(3, -1, P)
    def fac(n):
        s = sum(a*b for a, b in zip(n, vb))
        return pow(inv3, s, P) if s >= 0 else pow(3, -s, P)
    # rho(G_a) up to degree T: prefix exponent vectors of u
    u = fixed_point(sig, T)
    rhoG = [dict() for _ in range(d)]
    n = [0]*d
    for i in range(T):
        kk = key(n)
        rhoG[u[i]][kk] = (rhoG[u[i]].get(kk, 0) + fac(n)) % P
        n[u[i]] += 1
    series = [{key([0]*d): 1}] + rhoG          # f = (1, G)
    # class representatives of degree <= e
    reps = {}
    def comps(total, parts):
        if parts == 1:
            yield (total,); return
        for i in range(total + 1):
            for rest in comps(total - i, parts - 1):
                yield (i,) + rest
    for deg in range(e + 1):
        for nn in comps(deg, d):
            reps.setdefault(key(nn), nn)
    reps = list(reps.values())
    unknowns = [(a, nn) for a in range(d + 1) for nn in reps]
    eqs = {}
    for j, (a, nn) in enumerate(unknowns):
        kn, fn = key(nn), fac(nn)
        for kk, val in series[a].items():
            if kk[0] + kn[0] >= T:
                continue
            tgt = tuple(x + y for x, y in zip(kk, kn))
            eqs.setdefault(tgt, {})
            eqs[tgt][j] = (eqs[tgt].get(j, 0) + val * fn) % P
    # nullspace mod P by Gaussian elimination
    rows = [row for row in eqs.values()]
    ncols = len(unknowns)
    piv = {}
    mat = []
    for row in rows:
        vec = [row.get(j, 0) for j in range(ncols)]
        for c, prow in piv.items():
            if vec[c]:
                f = vec[c]
                vec = [(x - f*y) % P for x, y in zip(vec, prow)]
        nz = [j for j in range(ncols) if vec[j]]
        if nz:
            c = nz[0]; invc = pow(vec[c], -1, P)
            vec = [x*invc % P for x in vec]
            for c2 in list(piv):
                if piv[c2][c]:
                    f = piv[c2][c]
                    piv[c2] = [(x - f*y) % P for x, y in zip(piv[c2], vec)]
            piv[c] = vec
    free = [j for j in range(ncols) if j not in piv]
    basis = []
    for fj in free:
        sol = [0]*ncols; sol[fj] = 1
        for c, prow in piv.items():
            sol[c] = (-prow[fj]) % P
        basis.append(sol)
    return unknowns, basis, len(eqs)

def specialise(unknowns, sol, d, M, pi, K, l):
    v = vk(M, pi, K)
    inv3 = pow(3, -1, P)
    out = [0]*(d + 1)
    for (a, nn), coef in zip(unknowns, sol):
        if coef:
            s = sum(x*y for x, y in zip(nn, v))
            val = pow(2, sum(nn) * l**K, P) * (pow(inv3, s, P) if s >= 0 else pow(3, -s, P)) % P
            out[a] = (out[a] + coef * val) % P
    return out

def rank_mod_p(vecs):
    m = Matrix(vecs) if vecs else Matrix([])
    if not vecs:
        return 0
    from sympy import GF
    from sympy.polys.matrices import DomainMatrix as DM
    dm = DM([[GF(P)(x) for x in row] for row in vecs], (len(vecs), len(vecs[0])), GF(P))
    return dm.rank()

TERMS = 110   # 2-adic precision measured in terms: NBITS(K) = TERMS * l^K

def A_at(sig, z):
    """A_{ea}(z) = sum over j with sigma(a)_j = e of prod_{i<j} z_{sigma(a)_i}, entries mod P."""
    d = len(sig)
    A = [[0]*d for _ in range(d)]
    for a in range(d):
        prod = 1
        for j, e in enumerate(sig[a]):
            A[e][a] = (A[e][a] + prod) % P
            prod = prod * z[e] % P
    return A

def point_mod_p(M, pi, K, l):
    v = vk(M, pi, K); inv3 = pow(3, -1, P)
    return [pow(2, l**K, P) * pow(inv3, x, P) % P for x in v]

def transport(sig, M, pi, c, K0, K1, l):
    """c at level K0 -> c . diag(1, A(z^(K0)) ... A(z^(K1-1))) mod P."""
    d = len(sig)
    row = [x % P for x in c]
    for k in range(K0, K1):
        A = A_at(sig, point_mod_p(M, pi, k, l))
        g = row[1:]
        row = [row[0]] + [sum(g[e]*A[e][a] for e in range(d)) % P for a in range(d)]
    return row

def check(name, sig, pi, levels, KLam, e, T):
    d, l = len(sig), len(sig[0])
    M = incidence(sig, d)
    q, _ = nondeg_modulus(M)
    print(f'== {name}, pi={pi}, q0={q}, K_Lambda={KLam}; precision {TERMS} terms (NBITS = {TERMS}*l^K)')
    found = {}
    spans = {}
    for K in levels:
        nb = max(TERMS * l**K, 400)
        x = twoadic_values(sig, M, pi, K, nb)
        vecs = lll_relations(x, nb)
        norms = [0.5*math.log2(max(1, sum(a*a for a in c))) for c in vecs]
        short = [c for c, nm in zip(vecs, norms) if nm < nb/(d+1) - 40]
        found[K] = short
        line = (f'   K={K}: NBITS={nb}, generic ~2^{nb/(d+1):.0f}; log2 norms of LLL basis '
                f'{[round(t,1) for t in norms]}; short: {short}')
        if K >= KLam:
            r = K % q
            unknowns, basis, neq = formal_relations(sig, M, pi, q, r, K, e, T)
            specs = [specialise(unknowns, s, d, M, pi, K, l) for s in basis]
            rk = rank_mod_p(specs) if specs else 0
            spans[K] = (specs, rk)
            line += (f'\n          formal relations on S_{r} (deg<={e}, trunc {T}, {neq} eqs, '
                     f'{len(unknowns)} unknowns): Q-dim {len(basis)}, rank of specialisations at z^(K) = {rk}')
        print(line)
    # every short relation, transported to every level K1 >= K_Lambda, lies in the formal span there
    for K0, short in found.items():
        for c in short:
            for K1, (specs, rk) in spans.items():
                if K1 < K0 or (K1 - K0) % 1:
                    continue
                t = transport(sig, M, pi, c, K0, K1, l)
                inside = rank_mod_p(specs + [t]) == rk if specs else all(v == 0 for v in t)
                print(f'     relation {c} at level {K0} -> level {K1}: in the span of formal relations on S: {inside}')

if __name__ == '__main__':
    S1 = [[0,1,2],[1,2,0],[2,0,1]]
    S2 = [[0,1,1,2],[2,0,1,0],[0,0,2,1]]
    cases = [
        ('sigma1', S1, [1,1,0], [0, 1, 2], 1, 3, 60),
        ('sigma1', S1, [1,0,0], [0, 1, 2], 1, 3, 60),
        ('sigma2', S2, [1,1,0], [0, 1, 2], 1, 3, 60),
        ('sigma2', S2, [1,0,0], [0, 1, 2], 1, 3, 60),
        ('sec159 (r_S=1)', [[0,1,2,0,1],[1,0,2,1,0],[2,0,2,1,2]], [1,1,0], [0, 1, 2], 1, 2, 24),
        ('full torus, eigenvalues 4, (3+-sqrt5)/2', [[0,2,2,0],[1,1,2,1],[2,1,2,0]], [1,0,0], [0, 1], 0, 2, 14),
        ('full torus, eigenvalues 4, -1/2+-i sqrt15/2', [[0,1,1,1],[2,1,0,2],[0,0,0,2]], [1,0,0], [0, 1], 0, 2, 14),
    ]
    sel = sys.argv[1:]
    for i, c in enumerate(cases):
        if not sel or str(i) in sel:
            check(*c)
