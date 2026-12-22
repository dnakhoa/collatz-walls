"""Checks for the claim: a set S of positive integers with (n in S iff T(n) in S) that is recognised by a
finite automaton in base 2 or base 3 is empty or everything.  s = +1 for 3x+1, s = -1 for 3x-1.
1. T^N(u 2^N + m) = 3^a u + T^N(m), 0 <= T^N(m) < 3^a, a = odd steps of m in N steps.
2. the pairs (a, T^N(m)) are exactly (0,0) and all (a,t), a>=1, t<3^a, 3 not dividing t.
3. on Z/M, gcd(M,6)=1, the maps c->2c and c->3c+s generate one orbit.
4. sibling 3x-1: the three basins have a growing number of distinct binary residuals (theorem says: unbounded)."""
import sys, math, random
def T(n, s): return n // 2 if n % 2 == 0 else (3*n + s) // 2
def run(m, N, s):
    a = 0
    for _ in range(N):
        a += m & 1; m = T(m, s)
    return a, m
for s in (1, -1):
    random.seed(7); bad = 0; cases = 0
    for N in range(0, 15):
        for m in range(2**N):
            a, t = run(m, N, s)
            if not (0 <= t < 3**a): bad += 1
            for u in (1, 2, 3, 7, random.randrange(1, 10**6)):
                cases += 1
                if run(u * 2**N + m, N, s)[1] != 3**a * u + t: bad += 1
    print("s=%+d 1. identity and range: %d cases, %d failures" % (s, cases, bad))
    seen = {}
    for N in range(0, 23):
        for m in range(2**N):
            a, t = run(m, N, s)
            if a <= 6: seen.setdefault(a, set()).add(t)
    ok = seen[0] == {0}
    for a in range(1, 7):
        want = {t for t in range(3**a) if t % 3}
        ok = ok and seen[a] == want
        print("   a=%d: %d values of t found, %d units expected, multiples of 3 found: %d" % (a, len(seen[a]), len(want), sum(1 for t in seen[a] if t % 3 == 0)))
    print("s=%+d 2. image is exactly the units (N<=22, a<=6): %s" % (s, ok))
    fail = []
    for M in range(1, 2000):
        if math.gcd(M, 6) != 1: continue
        comp = {0}; stack = [0]
        while stack:
            c = stack.pop()
            for d in ((2*c) % M, (3*c + s) % M):
                if d not in comp: comp.add(d); stack.append(d)
        if len(comp) != M: fail.append(M)
    print("s=%+d 3. one orbit on Z/M for all M<2000 prime to 6: failures %s" % (s, fail))
# 4. 3x-1 basins: cycles with minima 1, 5, 17
cache = {}
def basin(n):
    path = []
    while n not in cache and n not in (1, 5, 17):
        path.append(n); n = T(n, -1)
    b = cache.get(n, n)
    for x in path: cache[x] = b
    return b
for target in (1, 5, 17):
    row = []
    for N in range(1, 9):
        sig = {tuple(basin(u * 2**N + m) == target for m in range(2**N)) for u in range(1, 4000)}
        row.append(len(sig))
    print("4. 3x-1 basin of %d: distinct residual patterns of 3999 prefixes at suffix length 1..8: %s" % (target, row))
