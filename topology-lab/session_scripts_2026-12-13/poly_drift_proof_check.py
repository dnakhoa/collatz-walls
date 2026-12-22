"""Mechanical check of each line of the proof in Section 83 (map A = x^3+x+1, B = x^2+1 on F_2[x]).
Polynomials are ints.  Power series are compared modulo x^P."""
def mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def inv(a, P):                       # inverse of a power series with constant term 1, modulo x^P
    r = 1
    for i in range(1, P):
        if mul(a, r) >> i & 1: r ^= 1 << i
    return r
P = 300; M = (1 << P) - 1; A = 11; B = 5
fs = inv(5, P)                                   # f* = 1/(1+x)^2 = 1/(1+x^2)
R = mul(0b1110, inv(5, P)) & M                   # x(1+x+x^2)/(1+x^2)
print("f* = 1 mod x^2:", fs & 3 == 1, "| A f* + 1 + x = x^2 f*:", (mul(A, fs) ^ 3) & M == (fs << 2) & M)
print("B(1+x) + 1 + x = x^2 (1+x):", mul(B, 3) ^ 3 == 3 << 2)
print("f* + R = 1 + x:", (fs ^ R) & M == 3)
for N in (8, 16, 32, 64):
    g = sum(1 << e for e in range(0, N + 1, 2)) | 1 << (N + 1)
    print("N=%d: g_N = f* + x^N R (mod x^%d): %s" % (N, P, (fs ^ (R << N)) & M == g))
# the six identities in y (polynomials in y as ints), each of the form  left = right
def Y(*es): return sum(1 << e for e in es)
one = 1
checks = [
 ("run 1 hand-over", mul(Y(0,4,12), one) ^ one, mul(Y(4), Y(0,8))),                       # f*+(1+y^4+y^12)R = (1+x)+y^4(1+y^8)R
 ("run 2",           mul(Y(0,4), Y(0,8)) ^ one, mul(Y(4), Y(0,4,8))),
 ("run 3",           mul(Y(0,2,6), Y(0,4,8)) ^ one, mul(Y(2), Y(0,2,6,12))),
 ("run 4",           mul(Y(0,2), Y(0,2,6,12)) ^ one, mul(Y(4), Y(0,2,4,8,10))),
 ("run 5",           mul(Y(0,2,6), Y(0,2,4,8,10)) ^ one, mul(Y(10), Y(0,2,4,6))),
 ("run 6",           mul(mul(Y(0,2), Y(0,8)), Y(0,2,4,6)), Y(0,16)),
]
for nm, l, r in checks: print("%-16s identity holds: %s" % (nm, l == r))
# lowest exponent of each deviation (in y) must be 8 x (run length)/N:  runs N/2,N/4,N/4,N/8,N/4,5N/8 need y^8,y^4,y^4,y^2,y^4,y^10
dev = [Y(8), mul(Y(4), Y(0,8)), mul(Y(4), Y(0,4,8)), mul(Y(2), Y(0,2,6,12)), mul(Y(4), Y(0,2,4,8,10)), mul(Y(10), Y(0,2,4,6))]
need = [8, 4, 4, 2, 4, 10]
print("lowest exponent of each deviation equals twice the run length:", [(d & -d).bit_length() - 1 for d in dev] == need)
for k in (1, 2, 4, 8, 16):
    pA = 1
    for _ in range(4 * k): pA = mul(pA, A)
    print("A^(%d) = 1 + x^%d + x^%d: %s" % (4 * k, 4 * k, 12 * k, pA == Y(0, 4 * k, 12 * k)), end="; ")
print()
