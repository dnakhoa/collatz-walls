#!/usr/bin/env python3
"""Checks for ledger Section 36, item 13: the maps 3x + k on all integers, where several basins coexist.

For an odd k not divisible by 3, S_k(n) = (3n + k) / 2^v on odd integers n (v the exact power of 2).

  (1) Signed words and predecessors (asserted, exact).  For an odd target a not divisible by 3, the words w
      with |w| = d, A(w) = A and k B(w) = 2^A a mod 3^d correspond one to one to the odd integers n, of
      either sign, with S_k^d(n) = a and valuations summing to A, by n = (2^A a - k B(w)) / 3^d.  For k = 1
      and a < 0 every such n is negative; for k = 5 some predecessors of a positive a are negative.
  (2) Basins (printed; exact counts, no assertion beyond bookkeeping).  For 3x - 1 on the positive integers
      (which is 3x + 1 on the negative ones) and for 3x + 5, the share of the odd n <= N whose orbit ends in
      each cycle.  Several basins have a share that does not go to 0: the situation Theorem 36.7 cannot
      exclude for 3x + 1 on the positive integers.

Usage: python3 signed_basins_check.py [N=1000000]
"""
import sys


def B(w):
    A = sum(w); part = 0; s = 0
    for i, a in enumerate(w):
        part += a; s += 3 ** i * 2 ** (A - part)
    return s


def step(n, k):
    m = 3 * n + k; v = 0
    while m % 2 == 0:
        m //= 2; v += 1
    return m, v


def compositions(d, A):
    if d == 1:
        if A >= 1: yield (A,)
        return
    for x in range(1, A - d + 2):
        for rest in compositions(d - 1, A - x): yield (x,) + rest


# (1)
checked = neg_for_pos = 0
for k in (1, -1, 5, 7):
    for a in (1, 5, 7, 11, -1, -5, -7, -17):
        for d in range(1, 5):
            for A in range(d, 2 * d + 4):
                found = set()
                for w in compositions(d, A):
                    num = 2 ** A * a - k * B(w)
                    if num % 3 ** d: continue
                    n = num // 3 ** d
                    assert n % 2 == 1
                    x = n; vals = []
                    for _ in range(d):
                        x, v = step(x, k); vals.append(v)
                    assert x == a and tuple(reversed(vals)) == w, (k, a, w, n)
                    assert n not in found
                    found.add(n)
                    if k == 1 and a < 0: assert n < 0
                    if k > 0 and a > 0 and n < 0: neg_for_pos += 1
                # direct search over odd integers of either sign
                bound = (2 ** A * abs(a) + abs(k) * 3 ** d * 2 ** A) // 3 ** d + 2
                direct = set()
                for n in range(-bound | 1, bound + 1, 2):
                    x = n; tot = 0
                    for _ in range(d):
                        x, v = step(x, k); tot += v
                    if x == a and tot == A: direct.add(n)
                assert direct == found, (k, a, d, A)
                checked += len(found)
print("(1) signed words <-> predecessors: exact for k in {1, -1, 5, 7}; %d predecessors, %d of them negative with a positive target" % (checked, neg_for_pos))

# (2)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 1000000

def basins(k, N):
    """label[n] = least odd element of the cycle that the orbit of odd n <= N ends in."""
    label = {}
    marks = [10 ** e for e in range(3, 10) if 10 ** e <= N]
    table = []
    counts = {}
    for n in range(1, N + 1, 2):
        path = []; x = n; seen = {}
        while True:
            if x in label and x <= n and x != n:
                c = label[x]; break
            if x in seen:                       # a new cycle: its least element names it
                cyc = path[seen[x]:]; c = min(cyc); break
            seen[x] = len(path); path.append(x)
            x, _ = step(x, k)
        label[n] = c
        counts[c] = counts.get(c, 0) + 1
        if n + 1 in marks or n + 2 in marks or n == N or n + 1 == N:
            total = sum(counts.values())
            table.append((n + 1, {c: counts[c] / total for c in sorted(counts)}))
    return table

for k, name in ((-1, "3x - 1 on positive n (= 3x + 1 on negative n)"), (5, "3x + 5 on positive n")):
    tab = basins(k, N)
    cycles = sorted(tab[-1][1])
    print("(2) %s: cycles through %s" % (name, cycles))
    for upto, shares in tab:
        print("      odd n <= %-9d " % upto + "  ".join("%s: %.4f" % (c, shares.get(c, 0.0)) for c in cycles))
print("all assertions hold")
