"""Census for Section 140 of OPEN_BARRIER.md.

For every primitive substitution on three letters with blocks of length at
most MAXLEN, every fixed point and every non-constant coding to {0,1}:
is the coded word eventually periodic, and is it the parity word of a
rational with odd denominator (T(x) = x/2 or (3x+1)/2)?

Windows fixed before looking: the word has N letters; "eventually periodic"
means a preperiod at most N/4 and a period at most N/40 fit the whole word;
"rational" means the value modulo 2^(N/3) has a fraction p/q with |p|, q
below 2^(N/12) whose own parity word agrees with all N letters.

Usage: python3 morphic_three_letter_census.py MAXLEN N
"""
import sys
from itertools import product
from fractions import Fraction


def primitive(sub):
    M = [[sub[a].count(b) for b in range(3)] for a in range(3)]
    P = [row[:] for row in M]
    for _ in range(10):
        if all(v > 0 for row in P for v in row):
            return True
        P = [[min(1, sum(P[i][k] * M[k][j] for k in range(3))) for j in range(3)] for i in range(3)]
    return all(v > 0 for row in P for v in row)


def fixed_point(sub, a, n):
    w = list(sub[a])
    i = 1
    while len(w) < n:
        w.extend(sub[w[i]])
        i += 1
    return w[:n]


def eventually_periodic(w):
    n = len(w)
    for per in range(1, n // 40 + 1):
        j = n - 1
        while j - per >= 0 and w[j] == w[j - per]:
            j -= 1
        if j - per < n // 4:
            return True
    return False


def value_mod(w, bits):
    mod = 1 << bits
    inv3 = pow(3, -1, mod)
    s = 0
    t = inv3
    for j in range(bits):
        if w[j]:
            s = (s + (t << j)) % mod
            t = t * inv3 % mod
    return (-s) % mod


def reconstruct(x, mod, bound):
    r0, r1, s0, s1 = mod, x, 0, 1
    while r1 >= bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) >= bound or s1 % 2 == 0:
        return None
    return Fraction(r1, s1)


def parity_word(x, n):
    out = []
    for _ in range(n):
        b = x.numerator & 1
        out.append(b)
        x = (3 * x + 1) / 2 if b else x / 2
    return out


def main():
    maxlen, n = int(sys.argv[1]), int(sys.argv[2])
    blocks = [list(p) for L in range(1, maxlen + 1) for p in product(range(3), repeat=L)]
    codings = [c for c in product((0, 1), repeat=3) if 0 < sum(c) < 3]
    rules = words = periodic = rational = both = 0
    odd_ones = []
    for s0, s1, s2 in product(blocks, repeat=3):
        sub = (s0, s1, s2)
        if not primitive(sub):
            continue
        rules += 1
        for a in range(3):
            if sub[a][0] != a or len(sub[a]) < 2:
                continue
            u = fixed_point(sub, a, n)
            for c in codings:
                w = [c[x] for x in u]
                words += 1
                per = eventually_periodic(w)
                bits = n // 3
                cand = reconstruct(value_mod(w, bits), 1 << bits, 1 << (n // 12))
                rat = cand is not None and parity_word(cand, n) == w
                periodic += per
                rational += rat
                both += per and rat
                if per != rat and len(odd_ones) < 10:
                    odd_ones.append((sub, a, c, per, rat, cand))
    print("primitive rules", rules, "coded fixed points", words)
    print("eventually periodic", periodic, "rational", rational, "both", both)
    print("disagreements (first 10):", odd_ones)


if __name__ == "__main__":
    main()
