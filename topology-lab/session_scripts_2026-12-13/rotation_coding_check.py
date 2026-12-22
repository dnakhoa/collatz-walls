"""Section 175: codings of an irrational rotation by one interval [0,theta).
Checks p(n) = 2n for large n, the density, and that no rational below 2^(N/2-10)
has the word as parity word (verification over 3N letters).
Window fixed first: alpha = sqrt(2)-1, beta = 0.3, theta in (0.65,0.7,0.8,0.9,0.94), N = 600.
usage: python3 rotation_coding_check.py"""
from fractions import Fraction
from decimal import Decimal, getcontext
getcontext().prec = 60
A = Decimal(2).sqrt() - 1; B = Decimal('0.3')
def word(theta, n):
    th = Decimal(theta); out = []
    for i in range(n):
        x = (A * i + B) % 1
        out.append(1 if x < th else 0)
    return out
def ratrec(v, M):
    # rational a/d with odd d, |a|,d < 2^(M/2-5), congruent to v mod 2^M
    mod = 1 << M; r0, r1, t0, t1 = mod, v % mod, 0, 1; bound = 1 << (M // 2 - 5)
    while abs(r1) >= bound: q = r0 // r1; r0, r1, t0, t1 = r1, r0 - q * r1, t1, t0 - q * t1
    return (Fraction(r1, t1) if t1 % 2 and abs(t1) < bound else None)
def parity(x, n):
    out = []
    for _ in range(n):
        b = x.numerator & 1; out.append(b); x = (3 * x + 1) / 2 if b else x / 2
    return out
N = 600
for theta in ('0.65', '0.7', '0.8', '0.9', '0.94'):
    w = word(theta, 3 * N); s = ''.join(map(str, w)); long = ''.join(map(str, word(theta, 20000)))
    p = {n: len({long[i:i + n] for i in range(len(long) - n + 1)}) for n in (30, 40, 60)}
    # 2-adic value: -3 xi = sum_{w_i=1} 2^i / 3^{h_i}
    mod = 1 << N; inv3 = pow(3, -1, mod); acc = 0; pw = 1; h = 0
    for i in range(N):
        if w[i]: acc = (acc + pow(2, i, mod) * pow(inv3, h, mod)) % mod; h += 1
    xi = (-acc * inv3) % mod
    c = ratrec(xi, N)
    res = 'no rational under the bound' if c is None else ('mismatch at %s' % next((i for i, (a, b) in enumerate(zip(parity(c, 3 * N), w)) if a != b), None))
    print(theta, 'density %.3f' % (sum(w) / len(w)), 'p(n)/n', [round(p[n] / n, 2) for n in p], 'needed >= %.2f' % (1 / (sum(w) / len(w) * 1.5849625 - 1)), res)
