"""Check of the two-variable functional equation of ledger Section 119 for a binary substitution 1->s1, 0->s0 whose fixed
point w begins with START.  With m(v) = z1^(ones in v) z2^(zeros in v), F1 = sum over positions of ones of m(prefix),
F0 = the same over zeros, and Omega(z1,z2) = (m(s1), m(s0)):
    F1(z) = Q11(z) F1(Omega z) + Q10(z) F0(Omega z),   F0(z) = Q01(z) F1(Omega z) + Q00(z) F0(Omega z),
where Q_ec = sum over positions of letter e inside sigma(c) of m(prefix inside sigma(c)).
Evaluated at z = (2/3, 2) modulo 2^N (exact rationals reduced mod 2^N), also at Omega z; and the identities
F1 = -3x, F0 = -(x+1) against x computed by inverting the parity word.  Prints True/False per identity and det A(z) mod 2.
usage: substitution_matrix_mahler.py N START s1 s0"""
import sys
from fractions import Fraction as Fr
N, start, s1, s0 = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]; M = 1 << N
inv3 = pow(3, -1, M)
def red(fr): return fr.numerator * pow(fr.denominator, -1, M) % M
def series(w, z1, z2):               # (F1, F0) mod 2^N at a point with 2-adic valuations >= 1, from enough letters
    f1 = f0 = 0; m = 1
    for ch in w:
        if m == 0: break
        if ch == "1": f1 = (f1 + m) % M; m = m * z1 % M
        else: f0 = (f0 + m) % M; m = m * z2 % M
    return f1, f0
def Q(block, z1, z2):
    q1 = q0 = 0; m = 1
    for ch in block:
        if ch == "1": q1 += m; m = m * z1
        else: q0 += m; m = m * z2
    return q1 % M, q0 % M, m % M     # (ones part, zeros part, monomial of the whole block)
w = start
while len(w) < N + 5: w = "".join(s1 if ch == "1" else s0 for ch in w)
z1, z2 = 2 * inv3 % M, 2
F1, F0 = series(w, z1, z2)
Q11, Q01, o1 = Q(s1, z1, z2); Q10, Q00, o0 = Q(s0, z1, z2)
G1, G0 = series(w, o1, o0)
print("functional equation:", F1 == (Q11 * G1 + Q10 * G0) % M, F0 == (Q01 * G1 + Q00 * G0) % M)
c = 0; k = 0
for i, ch in enumerate(w[:N]):
    if ch == "1": c = 3 * c + (1 << i); k += 1
x = (-c * pow(3 ** k, -1, M)) % M
print("F1 = -3x:", F1 == (-3 * x) % M, "  F0 = -(x+1):", F0 == (-(x + 1)) % M)
print("det A(z) mod 2:", (Q11 * Q00 - Q10 * Q01) % 2, "  blocks begin", s1[0], s0[0])
