"""The 2-adic integer whose parity word under T(x) = x/2, (3x+1)/2 is  1^a 0^b 1^(2a) 0^(2b) 1^(4a) 0^(4b) ...
Derived:  x = (F(q r) - F(q)) / q  in Q_2,  with q = 2^(a+b)/3^a, r = (2/3)^a, F(z) = sum_k z^(2^k).
Checks, modulo 2^M: (1) the value got by inverting the word step by step equals the formula; (2) its parity
word under T is the intended one; (3) its binary digits show no period up to M/3 (not a proof of anything).
usage: run_doubling_word.py M a b [a b ...]"""
import sys
M = int(sys.argv[1]); MOD = 1 << M
inv3 = pow(3, -1, MOD)
def word(a, b, n):
    w = []; k = 0
    while len(w) < n:
        w += [1] * (a << k) + [0] * (b << k); k += 1
    return w[:n]
def from_word(w):
    """x mod 2^len(w) with parity word w: go backwards from 0, working modulo 2^M with M >= len(w)."""
    x = 0
    for p in reversed(w):
        x = (2 * x) % MOD if p == 0 else ((2 * x - 1) * inv3) % MOD
    return x
def formula(a, b):
    def q_pow(e2, e3): return (pow(2, e2, MOD) * pow(inv3, e3, MOD)) % MOD
    tot = 0; k = 0
    while (a + b) * ((1 << k) - 1) < M:
        e = (1 << k)
        # term q^(2^k - 1) (r^(2^k) - 1)
        tot += q_pow((a + b) * (e - 1), a * (e - 1)) * (q_pow(a * e, a * e) - 1); k += 1
    return tot % MOD
args = [int(x) for x in sys.argv[2:]]
for a, b in zip(args[0::2], args[1::2]):
    w = word(a, b, M)
    x1 = from_word(w); x2 = formula(a, b)
    # (2) recompute the parity word of x1 with exact rational-free arithmetic modulo a larger modulus
    y = x1; ok = True
    for i in range(M // 2):                      # the first M/2 parities are determined by x mod 2^M
        if (y & 1) != w[i]: ok = False; break
        y = (y >> 1) if y & 1 == 0 else ((3 * y + 1) >> 1)
    bits = bin(x1)[2:].zfill(M)[::-1]
    per = next((p for p in range(1, M // 3) if all(bits[i] == bits[i + p] for i in range(M // 3, M - p))), None)
    print("a=%d b=%d: formula = inversion mod 2^%d: %s | parity word reproduced for %d steps: %s | period of the digits beyond bit %d: %s | growing word (3^a > 2^(a+b)): %s"
          % (a, b, M, x1 == x2, M // 2, ok, M // 3, per, 3 ** a > 2 ** (a + b)))
