"""Ledger Section 127.  For a binary substitution 1->x, 0->y: strip the common prefix of the two blocks repeatedly
(x -> p^-1 x p, y -> p^-1 y p) until neither block is a prefix of the other, or report that the blocks commute.
With q the product of the stripped prefixes and (x', y') the final blocks, a fixed point w of the original rule satisfies
w = q sigma'(w), hence   F(z) = P(z) + m(q)(z) A'(z) F(Omega z)   with P the prefix sums over q.
Checks, modulo 2^N at alpha = (2/3, 2): the word identity on N letters, the inhomogeneous equation, and whether det A'(alpha) is odd
(odd only when the final blocks begin with different letters; the proof needs non-zero, which is ledger Section 126 item 2,
not tested by this script).
usage: substitution_conjugate_check.py N START x y"""
import sys
N, start, x, y = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]; M = 1 << N; inv3 = pow(3, -1, M)
def lcp(a, b):
    n = 0
    while n < min(len(a), len(b)) and a[n] == b[n]: n += 1
    return n
if x + y == y + x: print("blocks commute: the fixed point is periodic"); sys.exit()
q = ""; xx, yy = x, y
while True:
    n = lcp(xx, yy)
    if n < min(len(xx), len(yy)): break
    p = xx[:n]; q += p; xx, yy = xx[n:] + p, yy[n:] + p
w = start
while len(w) < N + 5: w = "".join(x if c == "1" else y for c in w)
w2 = q + "".join(xx if c == "1" else yy for c in w[:N])
print("stripped prefix q =", q, "| final blocks", xx, yy, "| word identity:", w[:N] == w2[:N])
z1, z2 = 2 * inv3 % M, 2
def parts(block, a, b):
    q1 = q0 = 0; m = 1
    for ch in block:
        if ch == "1": q1 = (q1 + m) % M; m = m * a % M
        else: q0 = (q0 + m) % M; m = m * b % M
    return q1, q0, m
def series(word, a, b):
    f1 = f0 = 0; m = 1
    for ch in word:
        if m == 0: break
        if ch == "1": f1 = (f1 + m) % M; m = m * a % M
        else: f0 = (f0 + m) % M; m = m * b % M
    return f1, f0
F1, F0 = series(w, z1, z2)
P1, P0, mq = parts(q, z1, z2)
Q11, Q01, o1 = parts(xx, z1, z2); Q10, Q00, o0 = parts(yy, z1, z2)
G1, G0 = series(w, o1, o0)
print("inhomogeneous equation:", F1 == (P1 + mq * (Q11 * G1 + Q10 * G0)) % M, F0 == (P0 + mq * (Q01 * G1 + Q00 * G0)) % M,
      "| det A' odd:", (Q11 * Q00 - Q10 * Q01) % 2 == 1)
