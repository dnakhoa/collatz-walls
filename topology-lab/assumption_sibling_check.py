#!/usr/bin/env python3
"""Sanity test of the Section 37 assumptions on the sibling maps.

The ledger's Section 37 proves: assumption A (every odd a not divisible by 3 is reached by at
least c*x/a odd integers up to x) together with one density bound gives the conjecture.  An
assumption set that also held for a map where the conclusion is false would be useless, so each
assumption is tested on

    3x+1 :  T(x) = x/2 or (3x+1)/2      (conclusion expected true)
    3x-1 :  T(x) = x/2 or (3x-1)/2      (conclusion false: cycles through 5 and 17)
    5x+1 :  T(x) = x/2 or (5x+1)/2      (conclusion false: most orbits appear to escape)

What the derivation predicts, and what this script checks by direct iteration:

  * 3x-1: A is expected to hold in the same form, so each of the three cycles should keep a
    positive share of the integers; the share that stays above M = 4 for ever (the basins of 5 and 17) is far above
    c/(2(M+1)).  The rate assumption R fails at M = 4 and M = 16; from M = 17 on nothing is
    known to stay above M.  The
    only thing that separates 3x-1 from 3x+1 in Section 37 is therefore the finite verification
    ("every n <= M0 reaches 1"), which fails at n = 5.
  * 5x+1: A appears to fail: the share of integers reaching 1 falls as x grows.
  * 3x+1: the count of odd n <= x reaching a, times a/x, stays bounded below over a range of a.

  * 3x+1, the window count (Proposition 37.2): with K = floor(log2 x) and M >= K, at most
    2 * (1.4 x / M)^s * 2^((1 - eta) K) integers n <= x have T^j(n) > M for all j <= K, where
    s = 0.4881 and eta = 0.05004.  The script counts them, and then counts how many are still
    above M after 2K, 4K, ... steps.  The random model predicts a loss of a factor 2^(-eta) per
    step, so that none is left after about log2(M) / eta steps, less a logarithmic correction.

This is a numerical illustration over a finite range.  It proves nothing about any of the maps.

Usage: python3 assumption_sibling_check.py [X]     (default X = 10**6)
"""
import math
import sys

X = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 6
CAP = 10 ** 30          # an orbit passing this is recorded as "escaped (not decided)"
MAXSTEPS = 20000


def classify(mult, add, limit):
    """end[n] for 1 <= n <= limit: the least element of the cycle the orbit of n falls into,
    or 0 if the orbit passed CAP or ran MAXSTEPS steps first."""
    end = [-1] * (limit + 1)
    for n in range(1, limit + 1):
        path = []
        x = n
        seen = {}
        res = None
        steps = 0
        while True:
            if x <= limit and end[x] >= 0:
                res = end[x]
                break
            if x in seen:
                # a new cycle: its least element
                cyc = [x]
                y = (x // 2) if x % 2 == 0 else (mult * x + add) // 2
                while y != x:
                    cyc.append(y)
                    y = (y // 2) if y % 2 == 0 else (mult * y + add) // 2
                res = min(cyc)
                break
            if x > CAP or steps > MAXSTEPS:
                res = 0
                break
            seen[x] = True
            path.append(x)
            x = (x // 2) if x % 2 == 0 else (mult * x + add) // 2
            steps += 1
        for y in path:
            if y <= limit:
                end[y] = res
    return end


def shares(end, limit):
    out = {}
    for n in range(1, limit + 1):
        out[end[n]] = out.get(end[n], 0) + 1
    return {k: v / limit for k, v in sorted(out.items())}


def main():
    print(f"range: 1 <= n <= {X}")
    print()
    print("3x-1: share of integers by the cycle they fall into (key = least element of the cycle)")
    e = classify(3, -1, X)
    for x in (X // 100, X // 10, X):
        print(f"  x = {x:>9}: " + ", ".join(f"{k}: {v:.4f}" for k, v in shares(e, x).items()))
    sh = shares(e, X)
    stay4 = sum(v for k, v in sh.items() if k > 4)
    stay16 = sum(v for k, v in sh.items() if k > 16)
    print(f"  share staying above 4 for ever: {stay4:.4f}   (rate assumption at M = 4 needs < c/10)")
    print(f"  share staying above 16 for ever: {stay16:.4f}  (rate assumption at M = 16 needs < c/34)")
    print()
    print("5x+1: share of integers by end (0 = passed 10^30 or 20000 steps, not decided)")
    e5 = classify(5, 1, X)
    for x in (X // 100, X // 10, X):
        s5 = shares(e5, x)
        print(f"  x = {x:>9}: " + ", ".join(f"{k}: {v:.4f}" for k, v in s5.items()))
    print()
    print("3x+1: (number of odd n <= x reaching a) * a / x, for odd a not divisible by 3")
    e3 = classify(3, 1, X)
    assert all(v == 1 for v in e3[1:]), "an orbit below X did not reach 1"
    # reach counts by direct iteration with a visited set per target
    targets = [1, 5, 7, 11, 13, 17, 25, 35, 49, 77, 91, 125, 155, 203, 301, 455, 605, 1001]
    tset = set(targets)
    counts = {a: 0 for a in targets}
    for n in range(1, X + 1, 2):
        x = n
        hit = set()
        while x != 1:
            if x in tset:
                hit.add(x)
            x = (x // 2) if x % 2 == 0 else (3 * x + 1) // 2
        hit.add(1)
        for a in hit:
            counts[a] += 1
    vals = []
    for a in targets:
        v = counts[a] * a / X
        vals.append(v)
        print(f"  a = {a:>5}: count = {counts[a]:>7}, count*a/x = {v:.4f}")
    print(f"  least value of count*a/x over these a: {min(vals):.4f}; greatest: {max(vals):.4f}")


def window(logM, L):
    """Integers n in (M, L*M] that stay above M: bound of Proposition 37.2 and survival beyond K."""
    S_STAR = math.log(math.log(2) / math.log(1.5)) / math.log(3)      # 0.4881
    ETA = 1 - math.log2((1 + 3 ** S_STAR) / 2 ** S_STAR)             # 0.05004
    M = 2 ** logM
    x = L * M
    K = int(math.floor(math.log2(x)))
    assert M >= K
    # first time the orbit is <= M, for each n in (M, x]
    first = []
    for n in range(M + 1, x + 1):
        y = n
        j = 0
        while y > M:
            y = (y // 2) if y % 2 == 0 else (3 * y + 1) // 2
            j += 1
        first.append(j)
    upto_K = sum(1 for j in first if j > K)
    bound = 2 * (1.4 * x / M) ** S_STAR * 2 ** ((1 - ETA) * K)
    print(f"  M = 2^{logM}, x = {L} M, K = {K}: staying above M for K steps: {upto_K}; "
          f"bound {bound:.0f}; all integers in the window: {x - M}")
    assert upto_K <= bound
    line = []
    mult = 2
    while True:
        c = sum(1 for j in first if j > mult * K)
        line.append(f"{mult}K: {c}")
        if c == 0:
            break
        mult *= 2
    last = max(first)
    print("    still above M after " + ", ".join(line))
    print(f"    last one falls to M or below at step {last} = {last / logM:.1f} log2(M); "
          f"model: at most log2(M)/eta = {logM / ETA:.0f} steps")


def main2():
    print()
    print("3x+1: integers staying above M (Proposition 37.2, and what happens after K steps)")
    for logM, L in ((12, 4), (16, 4), (18, 4), (16, 64)):
        window(logM, L)


if __name__ == "__main__":
    main()
    main2()
