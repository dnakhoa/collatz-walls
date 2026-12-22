"""For a substitution rule and a starting letter: the 2-adic integer x whose parity word is the fixed point, computed modulo 2^N
by inverting the first N steps, then (1) its size as a residue for several N (an integer would stabilise), (2) rational
reconstruction: the smallest max(|p|,q) with p/q = x mod 2^N, q odd (a fraction of small height would stabilise), and a
control on a known periodic word.
usage: substitution_survivor_value.py N START s1 s0"""
import sys
def value(w):                      # x mod 2^len(w): run the affine map backwards
    a, b = 1, 0                    # x_N = (3^k x + b)/2^N  ->  solve 3^k x + b = 0 mod 2^N
    k = 0; N = len(w); c = 0
    for i, ch in enumerate(w):
        if ch == "1": c = 3 * c + (1 << i); k += 1
    M = 1 << N
    return (-c * pow(3 ** k, -1, M)) % M
def recon(x, M):                   # shortest vector of the lattice {(p,q): p = q x mod M} by the Euclidean algorithm
    r0, r1, t0, t1 = M, x, 0, 1; best = None
    while r1:
        h = max(abs(r1), abs(t1))
        if best is None or h < best[0]: best = (h, r1, t1)
        qq = r0 // r1; r0, r1, t0, t1 = r1, r0 - qq * r1, t1, t0 - qq * t1
    return best
N, start, s1, s0 = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
w = start
while len(w) < N: w = "".join(s1 if ch == "1" else s0 for ch in w)
for n in (N // 4, N // 2, N):
    x = value(w[:n]); h, p, q = recon(x, 1 << n)
    print("N=%5d  residue bits %5d  (2^N - residue) bits %5d  best fraction height bits %5d" % (n, x.bit_length(), ((1 << n) - x).bit_length(), h.bit_length()))
ctl = ("110" * N)[:N]; x = value(ctl); h, p, q = recon(x, 1 << N)
print("control (110)^inf: fraction", p, "/", q)
