"""Section 36, item 20: reciprocal sums along orbits and the siblings 4y+1, 16y+5.

For an odd n write y_0 = n, y_1, ... for the odd numbers on its orbit (Syracuse steps) and J for the
number of steps before the first y_j equal to 1.

(1) sup over odd n <= N of  S(n) = sum_{j < J} 1/y_j  and of  Res(n) = prod_{j < J} (1 + 1/(3 y_j))
    = 2^A / (3^J n), A the total number of halvings before reaching 1.  Corollary 36.11 says both are
    bounded by absolute constants (given Proposition 36.3); the constants there are far larger than
    the observed suprema.  Res is Roosendaal's residue; his record value is Res(993) = 1.253142...
(2) The antichain used in the proof (in the form of Theorem 36.12: every odd y_j other than 1 is
    used, the last one before 1 included), checked directly on every orbit from an odd n <= M: the chosen
    siblings z_j (4 y_j + 1, or 16 y_j + 5 when 3 divides 4 y_j + 1) are pairwise different, none is
    divisible by 3, each has Syr(z_j) = y_{j+1}, and none lies on the orbit of another.

Usage: python3 orbit_reciprocal_check.py [N] [M]     (defaults 1000000 3000)
"""
import sys
from fractions import Fraction

def syr(n):
    n = 3 * n + 1
    while n % 2 == 0:
        n //= 2
    return n

def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 1000000
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
    ok = True
    # (1) floating point for the scan, exact rational arithmetic for the record holder
    import math
    S = {1: 0.0}; L = {1: 0.0}          # sum of reciprocals; log of the product
    best_s = (0.0, 1); best_r = (0.0, 1)
    for n in range(3, N + 1, 2):
        path = []; y = n
        while y not in S:
            path.append(y); y = syr(y)
        s, l = S[y], L[y]
        for y in reversed(path):
            s += 1.0 / y; l += math.log1p(1.0 / (3 * y))
            if y <= N:
                S[y] = s; L[y] = l
        if s > best_s[0]: best_s = (s, n)
        if l > best_r[0]: best_r = (l, n)
    n = best_r[1]; r = Fraction(1); y = n; A = 0; J = 0
    while y != 1:
        r *= Fraction(3 * y + 1, 3 * y); t = 3 * y + 1
        while t % 2 == 0: t //= 2; A += 1
        y = t; J += 1
    exact = (r == Fraction(2 ** A, 3 ** J * n))
    ok &= exact
    print("(1) odd n <= %d: sup S = %.6f at n = %d;  sup Res = %.9f at n = %d" %
          (N, best_s[0], best_s[1], math.exp(best_r[0]), best_r[1]))
    print("    exact check at n = %d: prod (1 + 1/(3y)) = 2^%d / (3^%d n): %s, value %.9f" %
          (n, A, J, exact, float(r)))
    # (2) the antichain
    bad = 0; pairs = 0
    for n in range(3, M + 1, 2):
        ys = [n]
        while ys[-1] != 1: ys.append(syr(ys[-1]))
        J = len(ys) - 1                      # ys[J] = 1; indices j < J are before the cycle
        zs = []
        for j in range(J):
            z = 4 * ys[j] + 1
            if z % 3 == 0: z = 16 * ys[j] + 5
            if z % 3 == 0 or syr(z) != ys[j + 1]: bad += 1
            zs.append(z)
        if len(set(zs)) != len(zs): bad += 1
        zset = set(zs)
        for j, z in enumerate(zs):
            # orbit of z: z, then ys[j+1], ys[j+2], ..., 1.  Another sibling on it would be one of these.
            hit = zset.intersection(ys[j + 1:])
            pairs += len(zs) - 1
            if hit: bad += 1
    ok &= (bad == 0)
    print("(2) odd n <= %d: %d ordered pairs of siblings checked, violations: %d" % (M, pairs, bad))
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)

main()
