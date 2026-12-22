"""Run lengths affine in 2^k.  Period k of the word:  1^(al_1 2^k + be_1) 0^(ga_1 2^k + de_1) ... (m pairs), all lengths >= 1.
(1) Identity valid for ANY parity word that starts with an odd step and has infinitely many even runs (2-adic sum):
        x + 1 = - sum over even runs E of (2^(b_E) - 1) * 2^(S_E) / 3^(T_E),
    S_E = position where E starts, T_E = number of odd steps before it.   Checked against step-by-step inversion.
(2) Stretch coefficients: positions are grouped into stretches separated by doubling runs (al > 0 or ga > 0); the merged
    coefficient of each stretch, computed exactly as a rational, must be non-zero (claimed in the ledger by a parity argument).
Degenerate cases are included on purpose: all runs fixed (periodic word; no stretch boundary), a single pair, equal parameters.
usage: run_affine_word.py M "al,be,ga,de;al,be,ga,de;..." [...]"""
import sys
from fractions import Fraction
M = int(sys.argv[1]); MOD = 1 << M; inv3 = pow(3, -1, MOD)
for spec in sys.argv[2:]:
    pairs = [tuple(int(t) for t in q.split(",")) for q in spec.split(";")]
    runs = []; k = 0; total = 0                 # list of (kind, length, doubling?)
    while total < M + 5:
        for al, be, ga, de in pairs:
            a = al * (1 << k) + be; b = ga * (1 << k) + de
            assert a >= 1 and b >= 1
            runs.append((1, a, al > 0)); runs.append((0, b, ga > 0)); total += a + b
        k += 1
    w = []
    for kind, ln, _ in runs: w += [kind] * ln
    x = 0
    for p in reversed(w[:M]): x = (2 * x) % MOD if p == 0 else ((2 * x - 1) * inv3) % MOD
    S = 0; T = 0; tot = 0
    for kind, ln, _ in runs:
        if kind == 0 and S < M: tot -= ((1 << ln) - 1) * pow(2, S, MOD) * pow(inv3, T, MOD)
        S += ln; T += ln * kind
    ident = (x + 1) % MOD == tot % MOD
    # stretch coefficients over the first periods: exact rationals relative to the value mu at the stretch start
    coefs = []; cur = Fraction(0); mu = Fraction(1); nstretch = 0; anyd = any(d for _, _, d in runs)
    for kind, ln, dbl in runs[: 6 * 2 * len(pairs)]:
        if kind == 0:
            if dbl:                                # start term stays in this stretch, end term opens the next
                cur += mu; coefs.append(cur); nstretch += 1; cur = Fraction(-1); mu = Fraction(1)
            else:
                cur += mu * (1 - (1 << ln)); mu *= (1 << ln)
        else:
            if dbl: coefs.append(cur); nstretch += 1; cur = Fraction(0); mu = Fraction(1)
            else: mu *= Fraction(2, 3) ** ln
    zero = sum(1 for c in coefs[1:] if c == 0)     # the first stretch may be the empty one before the first run
    print("%s: identity mod 2^%d: %s | doubling runs present: %s | stretches examined %d, zero coefficients %d"
          % (spec, M, ident, anyd, max(0, len(coefs) - 1), zero))
