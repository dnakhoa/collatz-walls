# Small sanity checks for proof.md (exact rational arithmetic, 2-adic reductions).
from fractions import Fraction as Fr

def v2(x):
    x = Fr(x)
    if x == 0: return 10**9
    n, d, v = x.numerator, x.denominator, 0
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v

K = 60          # 2-adic precision checked
NT = 4*K        # number of series terms used

# 1. trivial example: f2 = 1/(1-t), l = 2, B = diag(1, 1+t); t0 = 2/3
t0 = Fr(2, 3)
s = sum(t0**n for n in range(NT))
print("ex1: v2((1-t0)*f2(t0) - 1) >=", v2((1 - t0)*s - 1), "(expect >= ~", NT, ")")
# functional equation check on coefficients: f2(t) = (1+t) f2(t^2)
f2 = [Fr(1)]*NT
rhs = [Fr(0)]*NT
for n in range(NT):
    if n % 2 == 0: rhs[n] += f2[n//2]
    if n % 2 == 1: rhs[n] += f2[(n-1)//2]
print("ex1: functional equation holds on", NT, "coeffs:", f2 == rhs)

# 2. counterexample: g = 1 + (t - 2) g(t^2), t0 = 2, det B(t0) = t0 - 2 = 0
g = [Fr(0)]*NT
g[0] = Fr(1, 3)
for n in range(1, NT):
    val = Fr(0)
    if n % 2 == 1: val += g[(n-1)//2]
    else: val += -2*g[n//2]
    g[n] = val
assert g[0] == 1 - 2*g[0]
print("ex2: all coefficients 2-integral:", all(v2(c) >= 0 for c in g if c != 0))
gv = sum(g[n]*Fr(2)**n for n in range(NT))
print("ex2: v2(g(2) - 1) >=", v2(gv - 1))
# g(2) = 1 although g is not rational (see proof.md, Section 9)

# 3. Fredholm series sum 2^(2^k): digits at positions 2^k, not eventually periodic
pos = [2**k for k in range(7)]
print("ex3: gaps between 1-digits:", [b - a for a, b in zip(pos, pos[1:])])
