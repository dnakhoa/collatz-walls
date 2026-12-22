"""Is the worst cycle of the leading-bit graph (depth 3, period 10 odd steps, +2 bits) followed by real numbers?
Refine a start bit by bit: keep the completions of the prefix whose true T_3 odd-step orbit gains the most over
M steps (beam search over appended bits).  Prints the gain per odd step for growing M and the leading bits found."""
import sys, math, random
def addd(a, b, d):
    g, p = a & b, a ^ b
    c = 0; wave = g
    for _ in range(d):
        wave <<= 1; c |= wave; wave &= p
    return p ^ c
def gain(n, M, pad=400):
    n = (n << pad) | 1; tot = 0.0; worst = 0.0
    for _ in range(M):
        m = addd(n, 2 * n + 1, 3) >> 1
        if m == 0: return -1e9
        L1, L2 = n.bit_length(), m.bit_length()
        tot += (L2 - L1) + math.log2((m >> (L2 - 60)) / (n >> (L1 - 60)))
        n = m | 1
    return tot
random.seed(2)
beam = [int("1100111101001100", 2)]
for rnd in range(1, 13):
    M = 10 * rnd + 10
    cand = set()
    for b in beam:
        for ext in range(1 << 10): cand.add((b << 10) | ext)
    scored = sorted(((gain(c, M), c) for c in cand), reverse=True)[:6]
    beam = [c for g, c in scored]
    print("after %3d leading bits: best gain over %3d odd steps = %+.3f bits (%+.4f per step)" % (16 + 10 * rnd, M, scored[0][0], scored[0][0] / M), flush=True)
x = beam[0]; L = x.bit_length()
print("leading bits found:", bin(x)[2:][:136])
print("as a fraction of 2^L times 54953 (= 3^10 - 2^12): %.6f" % (x * 54953 / 2 ** L))
