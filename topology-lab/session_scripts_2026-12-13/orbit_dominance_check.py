"""Elementary finiteness of zeros of P in Q[s0,s1] along T^k alpha, alpha=(2,2/3), c>0, |lam|>=2.
Claim: B_m(k) := (m T^k)_2 = |m| rho l^k + (m2 - rho |m|) lam^k, rho=c/(l-lam); pairwise gaps -> infinity,
so for large k the 3-adically dominant term is unique and P(T^k alpha) != 0.
Test: formula for B_m; random P; P vanishing at one chosen orbit point (only that k is a zero)."""
import random
from fractions import Fraction
random.seed(1)
def matpow(T, k):
    R = [[1, 0], [0, 1]]
    for _ in range(k): R = [[sum(R[i][t] * T[t][j] for t in range(2)) for j in range(2)] for i in range(2)]
    return R
fails = 0; zeros_seen = []
for (l, c, lam) in [(5, 2, 2), (5, 1, 3), (3, 2, -2), (4, 3, -2), (7, 2, 5), (4, 1, 3), (5, 3, -3)]:
    assert 0 <= c <= l and 0 <= c + lam <= l
    T = [[l - c, c], [l - c - lam, c + lam]]; rho = Fraction(c, l - lam)
    for k in range(6):
        Tk = matpow(T, k)
        for m in [(a, b) for a in range(4) for b in range(4)]:
            B = m[0] * Tk[0][1] + m[1] * Tk[1][1]
            if B != (m[0] + m[1]) * rho * l**k + (m[1] - rho * (m[0] + m[1])) * lam**k: fails += 1
    def pt(k):
        Tk = matpow(T, k)
        return tuple(Fraction(2)**Tk[r][0] * Fraction(2, 3)**Tk[r][1] for r in range(2))
    pts = [pt(k) for k in range(5)]
    for trial in range(40):
        supp = random.sample([(a, b) for a in range(3) for b in range(3)], random.randint(2, 5))
        P = {m: random.choice([-9, -3, -2, -1, 1, 2, 3, 6, 27]) for m in supp}
        if trial % 4 == 0:   # force a zero at orbit point k0 by adjusting the constant term
            k0 = random.randint(0, 2); P.pop((0, 0), None)
            P[(0, 0)] = -sum(cf * pts[k0][0]**m[0] * pts[k0][1]**m[1] for m, cf in P.items())
        for k in range(5):
            val = sum(cf * pts[k][0]**m[0] * pts[k][1]**m[1] for m, cf in P.items() if cf != 0)
            if val == 0: zeros_seen.append((l, c, lam, k))
print("B formula failures:", fails)
print("zeros found (l,c,lam,k):", sorted(set(zeros_seen))[:20], "count", len(zeros_seen))
