"""Numerical test for Section 147 of OPEN_BARRIER.md.

For an l-uniform substitution on letters 0..d-1 with fixed point u from letter
0, put g_a(t) = sum over positions i with u_i = a of t^i. At the rational
point t0 (2-adically small and 0 < t0 < 1) find the integer vectors c of small
size with  c_0 + sum_a c_{a+1} g_a(t0) = 0  in Z_2 (modulo 2^N, by lattice
reduction), and evaluate each on the REAL values g_a(t0).

If 2-adic relations lift to polynomial identities, every short vector found
must also vanish on the real values. Vectors of length near 2^(N/(d+1)) are
the generic ones every lattice of that determinant has, and say nothing.

Usage: python3 lifting_relation_test.py N NUM DEN block_0 block_1 ...
  e.g. python3 lifting_relation_test.py 400 8 9 012 120 201
"""
import sys
from fractions import Fraction
from decimal import Decimal, getcontext


def fixed_point(sub, n):
    w = list(sub[0])
    i = 1
    while len(w) < n:
        w.extend(sub[w[i]])
        i += 1
    return w[:n]


def lll(basis):
    n = len(basis)
    b = [list(v) for v in basis]

    def gso():
        bs, mu = [], [[Fraction(0)] * n for _ in range(n)]
        for i in range(n):
            v = [Fraction(x) for x in b[i]]
            for j in range(i):
                mu[i][j] = sum(Fraction(b[i][k]) * bs[j][k] for k in range(len(v))) / sum(x * x for x in bs[j])
                v = [v[k] - mu[i][j] * bs[j][k] for k in range(len(v))]
            bs.append(v)
        return bs, mu

    k = 1
    while k < n:
        bs, mu = gso()
        for j in range(k - 1, -1, -1):
            q = round(mu[k][j])
            if q:
                b[k] = [b[k][i] - q * b[j][i] for i in range(len(b[k]))]
                bs, mu = gso()
        nk = sum(x * x for x in bs[k])
        nk1 = sum(x * x for x in bs[k - 1])
        if nk >= (Fraction(3, 4) - mu[k][k - 1] ** 2) * nk1:
            k += 1
        else:
            b[k], b[k - 1] = b[k - 1], b[k]
            k = max(k - 1, 1)
    return b


def main():
    N, num, den = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    sub = [[int(ch) for ch in blk] for blk in sys.argv[4:]]
    d = len(sub)
    mod = 1 << N
    v2 = (num & -num).bit_length() - 1
    assert v2 >= 1 and den % 2 == 1 and 0 < num < den
    terms2 = N // v2 + 2
    getcontext().prec = 70
    tr = Decimal(num) / Decimal(den)
    terms_r = int(Decimal(10) ** -68 .ln() / tr.ln()) + 5 if False else int(-160 / float(tr.ln())) + 5
    u = fixed_point(sub, max(terms2, terms_r))
    t2 = num * pow(den, -1, mod) % mod
    g2 = [0] * d
    p = 1
    for i in range(terms2):
        g2[u[i]] = (g2[u[i]] + p) % mod
        p = p * t2 % mod
    gr = [Decimal(0)] * d
    pr = Decimal(1)
    for i in range(terms_r):
        gr[u[i]] += pr
        pr *= tr
    basis = [[mod] + [0] * d]
    for a in range(d):
        row = [(-g2[a]) % mod] + [0] * d
        row[a + 1] = 1
        basis.append(row)
    red = lll(basis)
    print("rule", sys.argv[4:], "t0 =", Fraction(num, den), "N =", N, "generic length about 2^%d" % (N // (d + 1)))
    for c in red:
        size = max(abs(x) for x in c).bit_length()
        ok2 = (c[0] + sum(c[a + 1] * g2[a] for a in range(d))) % mod == 0
        real = Decimal(c[0]) + sum(Decimal(c[a + 1]) * gr[a] for a in range(d))
        shown = c if size <= 40 else "(%d-bit entries)" % size
        print("  bits %3d  2-adic zero %s  real value %.3e  %s" % (size, ok2, real, shown))


if __name__ == "__main__":
    main()
