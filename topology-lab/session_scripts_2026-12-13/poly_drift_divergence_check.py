"""Check of the divergence identity for the carry-free map on F_2[x] with A = x^3+x+1, B = x^2+1:
  T(f) = f/x (f even);  (A f + 1 + x)/x^2 (f = 1 mod x^2);  (B f + 1 + x)/x^2 (f = 1+x mod x^2).
Claim: g_N = 1 + x^2 + x^4 + ... + x^N + x^(N+1) satisfies T^(2N)(g_N) = g_(2N) for N = 8, 16, 32, ...,
with the branch word  A^(N/2) B^(N/4) A^(N/4) B^(N/8) A^(N/4) B^(5N/8)  and no even step."""
def mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
A, B = 11, 5
def T(f):
    if f & 1 == 0: return f >> 1, "E"
    if f & 3 == 1: return (mul(f, A) ^ 3) >> 2, "A"
    return (mul(f, B) ^ 3) >> 2, "B"
def g(N): return sum(1 << e for e in range(0, N + 1, 2)) | (1 << (N + 1))
N = 8
while N <= 1 << 15:
    x = g(N); w = []
    for _ in range(2 * N):
        x, c = T(x); w.append(c)
    want = "A" * (N // 2) + "B" * (N // 4) + "A" * (N // 4) + "B" * (N // 8) + "A" * (N // 4) + "B" * (5 * N // 8)
    print("N=%6d: T^(2N)(g_N) == g_2N: %s; branch word as claimed: %s; degree %d -> %d" % (N, x == g(2 * N), "".join(w) == want, N + 1, x.bit_length() - 1), flush=True)
    N *= 2
x = 213
for k in range(200):
    if x == g(32): print("the orbit of 213 = x^7+x^6+x^4+x^2+1 reaches g_32 at step", k); break
    x, _ = T(x)
for N in (12, 20, 24, 40):
    x = g(N)
    for _ in range(2 * N): x, _ = T(x)
    print("control, N=%d not a power of two: identity holds: %s" % (N, x == g(2 * N)))
