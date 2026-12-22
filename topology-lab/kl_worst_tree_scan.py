import numpy as np, math
from fractions import Fraction
al = math.log2(3)
def step(V, w4, w2, w8):
    P = len(V); s_ = np.arange(3*P, dtype=np.int64); m = 3*s_+2
    new = w4*V[(((4*m) % (3*P))-2)//3]; c9 = m % 9
    sel = c9 == 2; u = ((4*m[sel]-2)//3) % (3*P); new[sel] += w2*V[(u-2)//3]
    sel = c9 == 8; u = ((2*m[sel]-1)//3) % (3*P); new[sel] += w8*V[(u-2)//3]
    return new
def ratrec(m, M):
    # rational reconstruction of m mod M with small numerator/denominator
    r0, r1, s0, s1 = M, m, 0, 1
    B = math.isqrt(M // 2)
    while r1 > B:
        q = r0 // r1; r0, r1 = r1, r0 - q*r1; s0, s1 = s1, s0 - q*s1
    return Fraction(r1, s1) if s1 != 0 else None
V = np.ones(1)
for n in range(1, 15):
    V = step(V, 0.25, 0.75, 1.5)
    M = 3**(n+1)
    order = np.argsort(V)[:3]
    ms = [int(3*o+2) for o in order]
    digs = []
    x = ms[0]
    for _ in range(n+1): digs.append(x % 3); x //= 3
    print(n, 'min=%.5f'%V[order[0]], 'sqrt(n)*min=%.3f'%(math.sqrt(n)*V[order[0]]), 'argmin m=', ms[0], 'digits(low first)=', ''.join(map(str,digs)), 'ratrec=', ratrec(ms[0], M), ' next mins: %.5f %.5f'%(V[order[1]], V[order[2]]))
