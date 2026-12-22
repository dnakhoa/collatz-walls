"""Scratch: sizes of the L3 and L1 quantities at small J (not kept in the repo)."""
from collections import defaultdict
def run(J):
    lam = defaultdict(int); lama = defaultdict(lambda: defaultdict(int)); cnta = defaultdict(int)
    for n in range(1 << J):
        y, k = n, 0
        for j in range(J):
            if y & 1: y, k = (3*y+1) >> 1, k+1
            else: y >>= 1
        lam[(k, y)] += 1
        for a in (1, 2):
            lama[(a, n % 3**a)][(k, y)] += 1; cnta[(a, n % 3**a)] += 1
    out = {}
    for a in (1, 2):
        tvs = []
        for al in range(3**a):
            d = lama[(a, al)]; Na = cnta[(a, al)]
            keys = set(d) | set(lam)
            tvs.append(0.5*sum(abs(d.get(x, 0)/Na - lam.get(x, 0)/2**J) for x in keys))
        out[('L3', a)] = max(tvs)
    for mp in (1, 2):
        fib = defaultdict(int)
        for (k, y), v in lam.items(): fib[(k, y % 3**mp)] += v
        E = 0.0
        present = defaultdict(int)
        for (k, y), v in lam.items():
            if k < mp: continue
            avg = fib[(k, y % 3**mp)] / 3**(k-mp)
            E += abs(v - avg); present[(k, y % 3**mp)] += 1
        for (k, r), tot in fib.items():
            if k < mp: continue
            E += (3**(k-mp) - present[(k, r)]) * tot / 3**(k-mp)
        out[('L1', mp)] = E / 2**J
    return out
for J in (12, 16, 18):
    o = run(J)
    print(f"J={J}: max_alpha TV(lambda_alpha, lambda): a=1 {o[('L3',1)]:.4f}, a=2 {o[('L3',2)]:.4f};  E(J,m'): m'=1 {o[('L1',1)]:.4f}, m'=2 {o[('L1',2)]:.4f}")
