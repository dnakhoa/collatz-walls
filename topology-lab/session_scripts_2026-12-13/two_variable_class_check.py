"""Class of OPEN_BARRIER Section 157: ones in the block of a letter depend only on its code.
Usage: python3 two_variable_class_check.py N block_0 block_1 ... -- code   (code like 110)
Checks, modulo 2^N: G(alpha) = A(alpha) G(T alpha) for alpha = (2, 2/3); and that the rational
reconstructed from N letters fails against 2N letters. Also prints the real sum and density."""
import sys
from fractions import Fraction
from decimal import Decimal, getcontext
getcontext().prec = 60
N = int(sys.argv[1]); i = sys.argv.index("--"); blocks = [[int(c) for c in b] for b in sys.argv[2:i]]
pi = [int(c) for c in sys.argv[i+1]]; d = len(blocks); l = len(blocks[0])
ones = [sum(pi[x] for x in b) for b in blocks]
c0 = {ones[a] for a in range(d) if pi[a] == 0}; c1 = {ones[a] for a in range(d) if pi[a] == 1}
assert len(c0) == 1 and len(c1) == 1, "counts must depend only on the code"
c = c0.pop(); lam = c1.pop() - c
print("l=%d c=%d lambda'=%d density=%s (ln2/ln3=0.6309)" % (l, c, lam, Fraction(c, l - lam)))
u = [0]
while len(u) < 2 * N: u = [x for a in u for x in blocks[a]]
assert u[:len(blocks[0])] == blocks[0]
w = [pi[a] for a in u[:2 * N]]
M = 1 << N; inv3 = pow(3, -1, M)
def G(s0, s1, n):          # G_a(s0, s1) truncated to n letters, mod M
    g = [0] * d; m = 1
    for k in range(n):
        g[u[k]] = (g[u[k]] + m) % M; m = m * (s1 if pi[u[k]] else s0) % M
    return g
a0, a1 = 2, 2 * inv3 % M
Ta = (pow(a0, l - c, M) * pow(a1, c, M) % M, pow(a0, l - c - lam, M) * pow(a1, c + lam, M) % M)
g = G(a0, a1, N); gT = G(Ta[0], Ta[1], N // l + 1)
A = [[0] * d for _ in range(d)]
for a in range(d):
    m = 1
    for x in blocks[a]:
        A[x][a] = (A[x][a] + m) % M; m = m * (a1 if pi[x] else a0) % M
rhs = [sum(A[e][a] * gT[a] for a in range(d)) % M for e in range(d)]
print("G(alpha) == A(alpha) G(T alpha) mod 2^%d:" % N, g == rhs)
s = sum(g[a] for a in range(d) if pi[a]) % M; xi = (-s * inv3) % M
mu = Decimal(1); S = Decimal(0)
for b in w[:400]:
    if b: S += mu; mu = mu * 2 / 3
    else: mu = mu * 2
print("real sum over 400 letters: %.12f  last term size %.2e" % (S, mu))
r0, r1, t0, t1 = M, xi, 0, 1
while r1.bit_length() > N // 2: q = r0 // r1; r0, r1, t0, t1 = r1, r0 - q * r1, t1, t0 - q * t1
if t1 % 2 == 0: print("candidate has even denominator"); sys.exit()
x = Fraction(r1, t1); bad = None
for k in range(2 * N):
    b = x.numerator & 1
    if b != w[k]: bad = k; break
    x = (3 * x + 1) / 2 if b else x / 2
print("candidate bits %d/%d; first mismatch at letter %s of %d" % (r1.bit_length(), abs(t1).bit_length(), bad, 2 * N))
