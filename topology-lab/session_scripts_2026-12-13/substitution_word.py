"""Parity word = fixed point w of a binary morphism 1 -> s1, 0 -> s0 of equal length L with the same number h of ones.
Claim: x = -(1/3) [ pi_0/(1-z) + (pi_1 - pi_0) W(z) ] in Q_2, z = 2^L/3^h, W(z) = sum_i w_i z^i,
       pi_s = sum over ones of s at offset r of 2^r 3^(-(ones of s before r)),
and W(z) = (P1(z) - P0(z)) W(z^L) + P0(z)/(1 - z^L), P_s(z) = sum over ones of s of z^r   (formal identity; checked on coefficients).
Also reports the longest prefix repetition: the largest e*|u| - (|u| + 0.585*ones(u)) over prefixes u^e, to compare with Lemma S.
usage: substitution_word.py M s1 s0 [s1 s0 ...]"""
import sys
M = int(sys.argv[1]); MOD = 1 << M; inv3 = pow(3, -1, MOD)
def run(s1, s0):
    L = len(s1); h = s1.count("1"); assert len(s0) == L and s0.count("1") == h and s1[0] == "1"
    w = "1"
    while len(w) < M: w = "".join(s1 if c == "1" else s0 for c in w)
    w = w[:M]
    x = 0
    for c in reversed(w): x = (2 * x) % MOD if c == "0" else ((2 * x - 1) * inv3) % MOD
    def pi(s):
        t = 0; c = 0
        for r, ch in enumerate(s):
            if ch == "1": t += pow(2, r, MOD) * pow(inv3, c, MOD); c += 1
        return t % MOD
    z = pow(2, L, MOD) * pow(inv3, h, MOD) % MOD
    W = 0; zp = 1
    for i in range(M // L + 2):
        if w[i] == "1": W += zp
        zp = zp * z % MOD
    f = (-inv3 * (pi(s0) * pow(1 - z, -1, MOD) + (pi(s1) - pi(s0)) * W)) % MOD
    # Mahler equation on coefficients, first M terms
    P = lambda s: [r for r, ch in enumerate(s) if ch == "1"]
    ok = True
    for n in range(M):
        i, r = divmod(n, L)
        want = (1 if r in P(s1) else 0) * (w[i] == "1") + (1 if r in P(s0) else 0) * (w[i] == "0")
        if want != (w[n] == "1"): ok = False; break
    # prefix repetitions u^e (fractional allowed): surplus = matched length - (|u| + 0.585 ones(u))
    best = (-1e9, 0, 0)
    for p in range(1, M // 3):
        m = p
        while m < M and w[m] == w[m - p]: m += 1
        if m < M:
            sur = m - (p + 0.585 * w[:p].count("1"))
            if sur > best[0]: best = (sur, p, m)
    print("1->%s 0->%s: z=2^%d/3^%d, grows: %s | formula = inversion mod 2^%d: %s | Mahler equation on %d coefficients: %s | largest prefix surplus %.1f (period %d, matched %d)"
          % (s1, s0, L, h, 3 ** h > 2 ** L, M, x == f, M, ok, best[0], best[1], best[2]))
for a, b in zip(sys.argv[2::2], sys.argv[3::2]): run(a, b)
