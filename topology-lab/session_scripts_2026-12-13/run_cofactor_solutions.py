"""Run structure of T(n) = n/2, (3n+1)/2.  If n starts a maximal run of a odd steps then n + 1 = 2^a u with u odd,
the run ends at 3^a u - 1 = 2^b v (v odd, b >= 1 even steps), and v + 1 = 2^a' u' starts the next run.  So
      3^a u = 2^b (2^a' u' - 1) + 1.
(1) All solutions with odd u, u' <= U and a <= AMAX: for each (u, a) the right side fixes b, v, a', u'.
(2) Along real orbits: how small can max(u, u') be relative to n?  Report the smallest value of
    log2 max(u, u') / log2 n over all consecutive runs of all odd n < X.
usage: run_cofactor_solutions.py U AMAX X"""
import sys, math
U, AMAX, X = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
sols = []
for u in range(1, U + 1, 2):
    p = u
    for a in range(1, AMAX + 1):
        p *= 3; w = p - 1
        b = (w & -w).bit_length() - 1; v = w >> b
        w2 = v + 1; a2 = (w2 & -w2).bit_length() - 1; u2 = w2 >> a2
        if u2 <= U: sols.append((a, u, b, a2, u2, (u << a) - 1))
print("solutions with u, u' <= %d and a <= %d: %d" % (U, AMAX, len(sols)))
print("largest a among them:", max(s[0] for s in sols), "; largest start n:", max(s[5] for s in sols))
big = sorted(sols, key=lambda s: -s[0])[:12]
print("the 12 with the longest first run (a, u, b, a', u', n):", big)
by_a = {}
for s in sols: by_a[s[0]] = by_a.get(s[0], 0) + 1
print("count by a:", sorted(by_a.items()))
worst = (9, None)
for n in range(3, X, 2):
    x = n
    w = x + 1; a = (w & -w).bit_length() - 1; u = w >> a
    for _ in range(400):
        y = 3 ** a * u - 1
        b = (y & -y).bit_length() - 1; v = y >> b
        if v == 1: break
        w = v + 1; a2 = (w & -w).bit_length() - 1; u2 = w >> a2
        start = (u << a) - 1
        if start > 1000:
            r = math.log2(max(u, u2)) / math.log2(start)
            if r < worst[0]: worst = (r, (start, a, u, b, a2, u2))
        a, u = a2, u2
print("smallest log2 max(u,u') / log2 n over run starts n > 1000 on orbits of odd n < %d: %.4f at (n, a, u, b, a', u') = %s" % (X, worst[0], worst[1]))
