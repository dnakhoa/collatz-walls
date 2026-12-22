"""Section 176: rotation codings with a long interval. For alpha = [0;a,a,a,...]
counts, in the window [0, q_{k+1}), the positions i where w_i != w_{i+q_k}
(claimed at most 4 for one interval), and searches for a rational.
Window fixed first: a in (2, 10), theta in (0.95, 0.97, 0.99), beta = 0.3, N = 600.
usage: python3 rotation_shift_check.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from decimal import Decimal, getcontext
getcontext().prec = 80
from fractions import Fraction
def ratrec(v, M):
    mod = 1 << M; r0, r1, t0, t1 = mod, v % mod, 0, 1; bound = 1 << (M // 2 - 5)
    while abs(r1) >= bound: q = r0 // r1; r0, r1, t0, t1 = r1, r0 - q * r1, t1, t0 - q * t1
    return (Fraction(r1, t1) if t1 % 2 and abs(t1) < bound else None)
def parity(x, n):
    out = []
    for _ in range(n):
        b = x.numerator & 1; out.append(b); x = (3 * x + 1) / 2 if b else x / 2
    return out
N = 600; B = Decimal('0.3')
for a in (2, 10):
    A = (Decimal(a * a + 4).sqrt() - a) / 2
    qs = [1, a]
    while qs[-1] < 3000: qs.append(a * qs[-1] + qs[-2])
    for theta in ('0.95', '0.97', '0.99'):
        th = Decimal(theta)
        w = [1 if (A * i + B) % 1 < th else 0 for i in range(max(3 * N, qs[-1] + qs[-2] + 5))]
        bad = [sum(1 for i in range(qs[k + 1]) if w[i] != w[i + qs[k]]) for k in range(1, len(qs) - 1)]
        mod = 1 << N; inv3 = pow(3, -1, mod); acc = 0; h = 0
        for i in range(N):
            if w[i]: acc = (acc + pow(2, i, mod) * pow(inv3, h, mod)) % mod; h += 1
        c = ratrec((-acc * inv3) % mod, N)
        res = 'no rational' if c is None else 'mismatch at %s' % next((i for i, (x, y) in enumerate(zip(parity(c, 3 * N), w)) if x != y), None)
        print('a=%d theta=%s q=%s bad per level=%s %s' % (a, theta, qs[1:6], bad, res))
