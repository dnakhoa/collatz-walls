"""Several runs per period.  Parity word: for k = 0, 1, 2, ...: 1^(a_1 2^k) 0^(b_1 2^k) ... 1^(a_m 2^k) 0^(b_m 2^k).
Claim: with sigma = sum(a_i + b_i), A = sum(a_i), sigma_j = sum_{i<j}(a_i + b_i), A_j = sum_{i<j} a_i,
   x = 2^(-sigma) 3^A * sum_j [ F(beta_j^+) - F(beta_j^-) ],   F(z) = sum_k z^(2^k)  (2-adic sums),
   beta_j^- = 2^(sigma + sigma_j) / 3^(A + A_j),   beta_j^+ = beta_j^- * (2/3)^(a_j).
Checks modulo 2^M that this equals the number obtained by inverting the word, and that the exponent vectors of
the 2m points are pairwise unrelated by a power of two (first coordinates strictly increasing inside [sigma, 2 sigma)).
usage: run_doubling_multi.py M "a1,b1,a2,b2,..." [...]"""
import sys
M = int(sys.argv[1]); MOD = 1 << M; inv3 = pow(3, -1, MOD)
def from_word(w):
    x = 0
    for p in reversed(w):
        x = (2 * x) % MOD if p == 0 else ((2 * x - 1) * inv3) % MOD
    return x
for spec in sys.argv[2:]:
    v = [int(t) for t in spec.split(",")]; a = v[0::2]; b = v[1::2]; m = len(a)
    w = []; k = 0
    while len(w) < M:
        for j in range(m): w += [1] * (a[j] << k) + [0] * (b[j] << k)
        k += 1
    x1 = from_word(w[:M])
    sigma = sum(a) + sum(b); A = sum(a)
    pts = []; sj = 0; Aj = 0
    for j in range(m):
        pts.append((sigma + sj, A + Aj, -1)); pts.append((sigma + sj + a[j], A + Aj + a[j], +1))
        sj += a[j] + b[j]; Aj += a[j]
    # F at 2^s / 3^t modulo 2^(M + sigma): work modulo a larger power, then divide by 2^sigma
    BIG = 1 << (M + sigma); i3 = pow(3, -1, BIG); tot = 0
    for s, t, sign in pts:
        k = 0
        while s * (1 << k) < M + sigma:
            tot += sign * pow(2, s << k, BIG) * pow(i3, t << k, BIG); k += 1
    tot %= BIG
    assert tot % (1 << sigma) == 0
    x2 = ((tot >> sigma) * pow(3, A, MOD)) % MOD
    firsts = [p[0] for p in pts]
    print("runs %s: formula = inversion mod 2^%d: %s | first coordinates %s strictly increasing in [%d, %d): %s"
          % (spec, M, x1 == x2, firsts, sigma, 2 * sigma, all(x < y for x, y in zip(firsts, firsts[1:])) and firsts[0] == sigma and firsts[-1] < 2 * sigma))
