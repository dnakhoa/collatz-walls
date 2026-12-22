"""Leading-bit dynamics of the limited-carry maps.  An odd step of T_d is n -> (n [+]_d (2n+1))/2; an even step is
n -> n/2 and does not change the leading bits.  The leading bits after an odd step depend on the leading bits
before it (a carry reaches at most d places), so along any orbit the leading bits follow one fixed map G_d at
the odd steps, whatever the parities are.  Growth of an orbit over a stretch = sum of psi_d over its odd steps
minus the number of even steps, psi_d(n) = log2(T_d(n)/n) at an odd step.  So if every long sum of psi_d along
G_d is negative, every T_d orbit is bounded.
This script: random starts with P leading bits, M odd steps each (low bits are cut off after each step and the
last bit set to 1); prints the mean of psi_d per odd step: average, minimum and maximum over the starts, and the
largest partial-sum excursion.      usage: top_bit_dynamics.py P M STARTS d [d ...]"""
import sys, random, math
P, M, S = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
def addd(a, b, d):
    g, p = a & b, a ^ b
    c = 0; wave = g
    for _ in range(d):
        wave <<= 1; c |= wave; wave &= p
    return p ^ c
def flog2(n):
    L = n.bit_length()
    return L + math.log2((n >> (L - 60)) / (1 << 60)) if L > 60 else math.log2(n)
random.seed(11)
for d in [int(x) for x in sys.argv[4:]]:
    means = []; exc = 0.0
    for s in range(S):
        n = random.getrandbits(P) | (1 << P) | 1
        tot = 0.0; best = 0.0; lo = 0.0
        for _ in range(M):
            m = addd(n, 2 * n + 1, d) >> 1
            if m == 0: tot = float("-inf"); break
            tot += flog2(m) - flog2(n)
            lo = min(lo, tot); best = max(best, tot - lo)
            L = m.bit_length()
            n = ((m >> (L - P - 1)) if L > P + 1 else (m << (P + 1 - L))) | 1
        means.append(tot / M); exc = max(exc, best)
    fin = [x for x in means if x > float("-inf")]
    print("d=%2d: psi per odd step over %d starts x %d steps: mean %+.4f  min %+.4f  max %+.4f | largest rise of a partial sum %.2f bits | true map value +0.5850"
          % (d, S, M, sum(fin) / len(fin), min(fin), max(fin), exc), flush=True)
