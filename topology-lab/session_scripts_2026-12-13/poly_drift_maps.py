"""Carry-free maps on F_2[x] with Collatz-like drift.  Polynomials are Python ints (bit i = coefficient of x^i).
T(f) = f/x                    if f = 0 mod x          (degree -1)
     = (A f + a)/x^2          if f = 1 mod x^2        (deg A = 3: degree +1)
     = (B f + b)/x^2          if f = 1+x mod x^2      (deg B = 2: degree  0)
with a = A mod x^2 and b = B(1+x) mod x^2.  Mean degree change per step -1/4 if the three cases have
frequencies 1/2, 1/4, 1/4.  For every pair (A,B): follow all f of degree <= D; report cycles and escapes.
usage: poly_drift_maps.py D"""
import sys
D = int(sys.argv[1])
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
for A in range(8, 16):
    for B in range(4, 8):
        T = make(A, B); cyc = {}; esc = []; worst = 0
        for f in range(1, 1 << (D + 1)):
            x = f; seen = {}; k = 0; top = f.bit_length()
            while x not in seen and x.bit_length() < 400 and k < 60000:
                seen[x] = k; x = T(x); k += 1
                if x.bit_length() - f.bit_length() > worst: worst = x.bit_length() - f.bit_length()
            if x in seen:
                m = min(y for y, j in seen.items() if j >= seen[x]); cyc[m] = cyc.get(m, 0) + 1
            else: esc.append(f)
        big = sorted(cyc.items(), key=lambda kv: -kv[1])[:4]
        print("A=%-12s B=%-8s cycles %3d  escapes(deg>400 or 60000 steps) %5d %s  max rise %3d  main basins %s"
              % (name(A), name(B), len(cyc), len(esc), ("first " + name(esc[0])) if esc else "", worst, big), flush=True)
