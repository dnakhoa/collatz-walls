"""One escaping orbit of a carry-free map of poly_drift_maps.py: degree growth and the word of branches taken.
usage: poly_drift_escape.py A B   (A, B as integers: bit i = coefficient of x^i; default 11 5 = x^3+x+1, x^2+1)"""
import sys
def mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def make(A, B):
    a = A & 3; b = mul(B, 3) & 3
    def T(f):
        if f & 1 == 0: return f >> 1
        if f & 3 == 1: return (mul(f, A) ^ a) >> 2
        return (mul(f, B) ^ b) >> 2
    return T
def name(p): return "+".join(("x^%d" % i if i > 1 else ("x" if i else "1")) for i in range(p.bit_length() - 1, -1, -1) if p >> i & 1)
A, B = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (11, 5)
T = make(A, B)
for f in range(1, 1 << 14):
    x = f; k = 0; seen = set()
    while x not in seen and x.bit_length() < 400 and k < 60000: seen.add(x); x = T(x); k += 1
    if x.bit_length() >= 400: break
else: sys.exit("no escaping start of degree < 14")
print("map A=%s B=%s; smallest escaping start: %s (%d), degree 400 after %d steps" % (name(A), name(B), name(f), f, k))
x = f; degs = []; br = []; N = 12000
for k in range(N):
    degs.append(x.bit_length() - 1); br.append("E" if x & 1 == 0 else ("A" if x & 3 == 1 else "B")); x = T(x)
print("degree at steps 0, 1000, ...:", degs[::1000])
s = "".join(br)
print("branch word, first 100:", s[:100])
print("counts in %d steps: E %d  A %d  B %d   (drift needs A > E to grow)" % (N, s.count("E"), s.count("A"), s.count("B")))
for start in (0, 200, 1000, 3000):
    for P in range(1, 1500):
        if start + 6 * P < N and s[start:start + 5 * P] == s[start + P:start + 6 * P]:
            w = s[start:start + P]
            print("from step %d the branch word has period %d: E %d, A %d, B %d; net degree change per period %+d" % (start, P, w.count("E"), w.count("A"), w.count("B"), w.count("A") - w.count("E"))); break
    else: print("from step %d: no period below 1500" % start)
