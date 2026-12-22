# For each black point (k,B) in the window of Statement T, the label n(k,B) = 2^B*m (centred),
# m0 = n / 2^{v2(n)}, v = v3(n - h).  Additive extent x = v - log3|m0| ; depth d = log2(eps0 / norm).
import math, sys
L23 = math.log2(3)
def v3(x):
    v = 0
    while x % 3 == 0: x //= 3; v += 1
    return v
def run(K, h):
    W = K ** (2/3); best_x = (-1e9,); best_d = (-1e9,); nblack = 0; labels = set()
    for k in range(1, K + 1):
        M = 3 ** k; c = K - k * L23
        lo = max(1, math.ceil(c - W)); hi = math.floor(c + W)
        if hi < lo: continue
        r = (h * pow(2, -lo, M)) % M          # h * 2^{-B} mod 3^k at B = lo
        inv2 = pow(2, -1, M)
        for B in range(lo, hi + 1):
            m = r if 2 * r <= M else r - M      # centred residue; n = 2^B * m
            if abs(m) * 1024 < M:               # norm = |m|/3^k < 2^-10 : black
                nblack += 1
                n = m << B
                if n not in labels:
                    labels.add(n)
                    b0 = (n & -n).bit_length() - 1 if n > 0 else ((-n) & n).bit_length() - 1
                    m0 = abs(n) >> b0
                    v = v3(n - h)
                    x = v - math.log(m0, 3) if m0 > 1 else float(v)
                    if x > best_x[0]: best_x = (round(x, 2), k, B, v, round(math.log(max(m0,1), 3), 1))
                d = math.log2(M) - math.log2(abs(m)) - 10
                if d > best_d[0]: best_d = (round(d, 2), k, B)
            r = (r * inv2) % M
    return nblack, len(labels), best_x, best_d
for K in (300, 600, 1200):
    for h in (1, 5, 7):
        nb, nl, bx, bd = run(K, h)
        print(f"K={K} h={h} black={nb} labels={nl} max(v-log3|m0|)={bx} max depth={bd} 2log3K={2*math.log(K,3):.1f}")
