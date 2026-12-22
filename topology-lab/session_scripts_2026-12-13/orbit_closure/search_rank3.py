"""Search 3-letter l-uniform substitutions (sigma(0) starts with 0, primitive) and codings pi
for which the orbit closure is the full 3-torus (Lambda = 0, r_S + 1 = 3). Report a few,
including one with non-real eigenvalues. Deterministic (seeded)."""
import random, sys
sys.path.insert(0, '.')
from orbit_closure import incidence, nondeg_modulus, lattice_data
from sympy import Matrix

random.seed(1)
found = {'real': [], 'complex': []}
for trial in range(4000):
    l = random.choice([3, 4])
    sig = [[0] + [random.randrange(3) for _ in range(l-1)]] + \
          [[random.randrange(3) for _ in range(l)] for _ in range(2)]
    M = incidence(sig, 3)
    if any(x == 0 for row in (Matrix(M)**2).tolist() for x in row):
        continue  # want primitive (M^2 > 0 is sufficient)
    ev = Matrix(M).eigenvals(multiple=True)
    if any(abs(complex(e)) < 1e-9 for e in ev):
        continue
    kind = 'complex' if any(abs(complex(e).imag) > 1e-9 for e in ev) else 'real'
    if len(found[kind]) >= 2:
        continue
    q, _ = nondeg_modulus(M)
    for pi in ([1, 0, 0], [0, 1, 0], [1, 1, 0]):
        ok = True
        for r in range(q):
            basis, _ = lattice_data(M, pi, q, r, k0=3)
            if basis:
                ok = False
        if ok:
            found[kind].append((sig, pi, M, [complex(e) for e in ev], q))
            break
    if all(len(v) >= 2 for v in found.values()):
        break
for kind, lst in found.items():
    for sig, pi, M, ev, q in lst:
        print(kind, 'sigma =', [''.join(map(str, w)) for w in sig], 'pi =', pi, 'M =', M,
              'eigenvalues =', [complex(round(e.real, 4), round(e.imag, 4)) for e in ev], 'q0 =', q)
