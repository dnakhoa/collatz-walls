"""Parity word 1^a 0^b 1^(2a) 0^b 1^(4a) 0^b ...  (odd runs double, even runs stay b).
Claim: x = (3/2)^a [ (1/c - 1) H(z) - z/c ],  c = 2^b, z = (2/3)^a, H(z) = sum_k c^k z^(2^k)  (2-adic), H(z^2) = (H(z) - z)/c.
Checks the formula against step-by-step inversion mod 2^M, and whether each odd run fits in the number:
bits available at the start of run k ~ log2(x0) + sum_{i<k} (a 2^i log2(3/2) - b)  versus the run length a 2^k.
usage: run_doubling_fixed_gap.py M a b [a b ...]"""
import sys, math
from fractions import Fraction
M = int(sys.argv[1]); BIG = 1 << (M + 64); MOD = 1 << M
i3 = pow(3, -1, BIG)
v = [int(t) for t in sys.argv[2:]]
for a, b in zip(v[0::2], v[1::2]):
    w = []; k = 0
    while len(w) < M: w += [1] * (a << k) + [0] * b; k += 1
    x = 0
    for p in reversed(w[:M]): x = (2 * x) % MOD if p == 0 else ((2 * x - 1) * pow(3, -1, MOD)) % MOD
    # H(z) mod 2^(M+64)
    H = 0; k = 0
    while b * k + a * (1 << k) < M + 64:
        H += pow(2, b * k + a * (1 << k), BIG) * pow(i3, a * (1 << k), BIG); k += 1
    z = pow(2, a, BIG) * pow(i3, a, BIG)
    num = ((1 - (1 << b)) * H - z) % BIG              # c * [ (1/c - 1) H - z/c ]
    # multiply by (3/2)^a / c : divide by 2^(a+b)
    assert num % (1 << (a + b)) == 0
    f = ((num >> (a + b)) * pow(3, a, BIG)) % MOD
    fits = all(sum(a * (1 << i) * math.log2(1.5) - b for i in range(kk)) + 8 >= 0 and
               a * (1 << kk) <= 1 + a + sum(a * (1 << i) * math.log2(1.5) - b for i in range(kk)) + a * (1 << kk) * 0 + 10**9 for kk in range(1, 12))
    need = [round(a * (1 << kk) - sum(a * (1 << i) * math.log2(1.5) - b for i in range(kk)), 1) for kk in (4, 8, 12)]
    print("a=%d b=%d: formula = inversion mod 2^%d: %s | run length minus bits gained so far at k=4,8,12: %s (bounded => a start of that many bits fits every run? %s)"
          % (a, b, M, x == f, need, need[2] <= need[0] + 1e-6 or need[2] - need[1] < need[1] - need[0]))
