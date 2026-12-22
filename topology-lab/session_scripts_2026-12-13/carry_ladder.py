"""Carry-depth ladder T_d between the F_2[x] Collatz map (d=0) and the integer map (d=inf).
T_d(n) = n>>1 if n even, else (n [+]_d (2n+1)) >> 1, where [+]_d is binary addition in which a carry
generated at bit j may land on bits j+1..j+d only.  usage: carry_ladder.py N dmax"""
import sys
def addd(a, b, d):
    if d == 0: return a ^ b
    g, p = a & b, a ^ b
    c = 0; wave = g
    for _ in range(d):
        wave <<= 1; c |= wave; wave &= p      # carry lands, survives only through propagate bits
        if not wave: break
    return p ^ c
def T(n, d): return n >> 1 if n & 1 == 0 else addd(n, 2*n+1, d) >> 1
def Tinf(n): return n >> 1 if n & 1 == 0 else (3*n+1) >> 1
if __name__ == "__main__":
    N, dmax = int(sys.argv[1]), int(sys.argv[2])
    # sanity: large d equals the integer map; d=0 equals n ^ (n>>1) on odd n
    assert all(T(n, 70) == Tinf(n) for n in range(1, 20000))
    assert all(T(n, 0) == n ^ (n >> 1) for n in range(1, 20000, 2))
    for d in range(dmax+1):
        cyc = {}; grow = 0; worst = (0, 0); unresolved = 0; cap = 1 << 200
        for n in range(1, N):
            x = n; seen = {}; path = []; mx = n
            L0 = n.bit_length()
            while x not in seen and x < cap and len(path) < 100000:
                seen[x] = len(path); path.append(x); x = T(x, d); mx = max(mx, x)
            if x >= cap or len(path) >= 100000: unresolved += 1; continue
            c = path[seen[x]:]; m = min(c); cyc.setdefault(m, [len(c), 0]); cyc[m][1] += 1
            ex = mx.bit_length() - L0
            if ex > worst[0]: worst = (ex, n)
        top = sorted(cyc.items(), key=lambda kv: -kv[1][1])[:6]
        print("d=%d cycles %d unresolved %d max excess bits %d (n=%d) | biggest basins (min,len,count): %s"
              % (d, len(cyc), unresolved, worst[0], worst[1], [(m, v[0], v[1]) for m, v in top]), flush=True)
