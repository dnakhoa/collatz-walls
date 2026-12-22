"""Find type-(i) examples (det A == 0 identically) with orbit-closure rank r >= 1."""
import random
from sympy import Matrix
from common import *

rng = random.Random(11)
found = 0
for trial in range(3000):
    d = rng.choice((3, 4)); l = rng.choice((2, 3))
    sig = [[rng.randrange(d) for _ in range(l)] for _ in range(d)]
    sig[0][0] = 0
    M = incidence(sig)
    if not all(x > 0 for x in Matrix(M) ** (d * d)):
        continue
    pi = [rng.randrange(2) for _ in range(d)]
    if len(set(pi)) == 1:
        continue
    A, z = A_sym(sig)
    if A.det().expand() != 0:
        continue
    q = torsion_q(M)
    if q > 2:
        continue
    rs = []
    for cls in range(q):
        basis, perp, base = lattice(M, pi, q, cls, d)
        rs.append(d - len(basis) - 1)
    if max(rs) >= 1:
        u = fixed_point(sig, 3000); w = [pi[a] for a in u]
        print(sig, pi, 'q', q, 'r per class', rs, 'eig', Matrix(M).eigenvals(), ''.join(map(str, w[:40])))
        found += 1
    if found >= 6:
        break
