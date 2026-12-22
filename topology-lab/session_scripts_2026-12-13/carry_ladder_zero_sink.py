"""Which odd n have T_d(n) = 0?  Claim (derived by hand): exactly n = (2^(d+1) - 1)/3 when d is odd, and none when d is even.
Also: for each depth, how many starts end at 0, at 1, or in another cycle.   usage: carry_ladder_zero_sink.py N dmax"""
import sys
def addd(a, b, d):
    g, p = a & b, a ^ b
    c = 0; wave = g
    for _ in range(d):
        wave <<= 1; c |= wave; wave &= p
    return p ^ c
def T(n, d): return n >> 1 if n & 1 == 0 else addd(n, 2 * n + 1, d) >> 1
N, dmax = int(sys.argv[1]), int(sys.argv[2])
for d in range(0, dmax + 1):
    zero = [n for n in range(1, N, 2) if T(n, d) == 0]
    want = [(2 ** (d + 1) - 1) // 3] if d % 2 == 1 else []
    want = [w for w in want if w < N]
    end = {}; M = min(N, 200000)
    for n in range(1, M):
        x = n; seen = set()
        while x > 1 and x not in seen and len(seen) < 5000: seen.add(x); x = T(x, d)
        if x <= 1 and d % 2 == 1 and x == 1 and T(1, d) == 0: x = 0
        k = 0 if x == 0 else (1 if x == 1 else 2); end[k] = end.get(k, 0) + 1
    print("d=%2d: odd n < %d with T_d(n) = 0: %s  claim %s: %s | starts < %d ending at 0: %d, at 1: %d, elsewhere or unresolved: %d"
          % (d, N, zero, want, zero == want, M, end.get(0, 0), end.get(1, 0), end.get(2, 0)), flush=True)
