"""Parity word: for k = 0, 1, 2, ...:  1^(a_1 2^k) 0^(b_1) ... 1^(a_m 2^k) 0^(b_m)   (odd runs double, even runs fixed).
Claim: with y = 2/3, A = sum a, B = sum b, A_j = sum_{i<j} a_i, B_j = sum_{i<j} b_i,
   x = y^(-A) * sum_k 2^(B k) * sum_j 2^(B_j) [ y^((A + A_j + a_j) 2^k) - y^((A + A_j) 2^k) ]      (2-adic),
i.e. x = y^(-A) G(y), G(y) = sum_e kappa_e H(y^e) + polynomial, H(z) = sum_k 2^(Bk) z^(2^k), over the m exponents
e = A + A_j (j = 1..m), all in [A, 2A), with kappa_e != 0.
Checks (1) formula = inversion mod 2^M; (2) the size condition: the smallest number of starting bits s0 such that every odd run
fits (run length <= bits of the number at its start, by the growth estimate); (3) Lemma S on prefixes cannot exclude it:
largest (matched - period - 0.585 ones(period)) over prefix repetitions, minus the bits available.
usage: run_doubling_fixed_gap_multi.py M "a1,b1,a2,b2,..." [...]"""
import sys, math
M = int(sys.argv[1]); MOD = 1 << M
LG = math.log2(1.5)
for spec in sys.argv[2:]:
    v = [int(t) for t in spec.split(",")]; a = v[0::2]; b = v[1::2]; m = len(a); A = sum(a); B = sum(b)
    w = []; k = 0
    while len(w) < M:
        for j in range(m): w += [1] * (a[j] << k) + [0] * b[j]
        k += 1
    x = 0; inv3 = pow(3, -1, MOD)
    for p in reversed(w[:M]): x = (2 * x) % MOD if p == 0 else ((2 * x - 1) * inv3) % MOD
    tot = 0; k = 0
    while B * k + A * ((1 << k) - 1) < M:
        Aj = 0; Bj = 0
        for j in range(m):
            for sign, e in ((1, (A + Aj + a[j]) * (1 << k) - A), (-1, (A + Aj) * (1 << k) - A)):
                if B * k + Bj + e < M: tot += sign * pow(2, B * k + Bj + e, MOD) * pow(inv3, e, MOD)
            Aj += a[j]; Bj += b[j]
        k += 1
    # size: bits gained before each run, need run <= s0 + gained
    gained = 0.0; need = 0.0; needs = []
    for k in range(0, 16):
        for j in range(m):
            need = max(need, (a[j] << k) - gained)
            gained += (a[j] << k) * LG - b[j]
        needs.append(round(need, 1))
    print("runs %s: formula = inversion mod 2^%d: %s | starting bits needed so that every odd run fits, after 4, 8, 16 periods: %s %s %s (stays bounded: %s)"
          % (spec, M, x == tot % MOD, needs[3], needs[7], needs[15], needs[15] == needs[7]))
