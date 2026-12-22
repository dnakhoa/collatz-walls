"""Stage 27 side experiment: the Collatz map with carry chains cut after c propagation steps.

Usage: python3 topology-lab/carry_cut_lab.py [N]   (default N = 20000, about 60 s)
For each cutoff c, follows every start 1..N to a cycle and reports the cycles and basins.
With c large the map is the Collatz map T(n) = n/2 or (3n+1)/2 (asserted below).
"""
# 3n+1 = n + (2n+1).  G = a&b generates a carry, P = a^b propagates one.
# carry_{k+1} = (G | (P & carry_k)) << 1 ; after c+1 rounds every chain with at most c propagations is complete.
import sys
def add_trunc(a, b, c):
    G, P = a & b, a ^ b
    carry = 0
    for _ in range(c + 1):
        carry = (G | (P & carry)) << 1
    return P ^ carry
def T(n, c):
    return n >> 1 if n & 1 == 0 else add_trunc(n, 2 * n + 1, c) >> 1
def collatz(n):
    return n >> 1 if n & 1 == 0 else (3 * n + 1) >> 1
# sanity: with c huge the map is Collatz
assert all(T(n, 400) == collatz(n) for n in range(1, 5000))
N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000; LIM_BITS = 600; LIM_STEPS = 200000
for c in [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24]:
    cycles = {}          # min element -> length
    blow = []            # starting points that exceed LIM_BITS
    slow = []
    reach = {}           # memo: start -> cycle min (or None)
    differ = 0
    for n0 in range(1, N + 1):
        n, path, steps = n0, [], 0
        res = None
        while True:
            if n in reach:
                res = reach[n]; break
            path.append(n)
            reach[n] = 'pending:%d' % n0
            n = T(n, c); steps += 1
            if n.bit_length() > LIM_BITS:
                res = 'BLOW'; break
            if steps > LIM_STEPS:
                res = 'SLOW'; break
            if reach.get(n) == 'pending:%d' % n0:
                # found a new cycle
                i = path.index(n); cyc = path[i:]
                res = min(cyc); cycles[res] = len(cyc); break
        for p in path:
            reach[p] = res
        if res == 'BLOW': blow.append(n0)
        if res == 'SLOW': slow.append(n0)
    from collections import Counter
    basin = Counter(reach[n0] for n0 in range(1, N + 1))
    top = sorted(((v, k) for k, v in basin.items()), key=lambda z: -z[0])[:6]
    print("c=%2d: %d cycles (minima %s%s), blow-ups %d%s, basins %s" % (
        c, len(cycles), sorted(cycles)[:8], '...' if len(cycles) > 8 else '',
        len(blow), (' first ' + str(blow[:5])) if blow else '',
        [(k if isinstance(k, str) else int(k), v) for v, k in top]))
    sys.stdout.flush()
