"""Axiom X'' on fractions n/q (OPEN_BARRIER.md Sections 43 and 44).

U_q(m) = m/2 (m even), (3m+q)/2 (m odd), so U_q(m)/q = T(m/q).  A start is "alive at step s"
when 3^(a_r) > 2^r for every r <= s, a_r the number of odd steps among the first r.
L(K) is the first step L >= K at which 2^(K-L) * #{words alive at step L} < K^-2.

For every reduced n/q with 0 < n < 2^K (or -2^K < n < 0 with --neg), q < 2^K odd, this prints
  - how many starts are alive at step L(2K), and how many of those are not at a periodic point,
  - the longest survival of a start that is not yet at a periodic point, and the steps to spare.
X'' says the second number of the first line is 0.

Starts are followed in numpy for 12K steps, then every survivor in exact integers.
The margin is valid only if it is at least the switch step (12K); the script says so when it is not
(this happens with --neg, where the long-lived starts are at periodic points early).

    python3 capped_run.py 6 600 python3 -u fraction_axiom_check.py 8 10 12 14
    python3 capped_run.py 6 600 python3 -u fraction_axiom_check.py --neg 8 10
    python3 capped_run.py 6 1200 python3 -u fraction_axiom_check.py 16      # about 2 minutes
"""
import math
import sys
from fractions import Fraction

import numpy as np

L3 = math.log2(3)
def switch(K):
    return 12 * K     # steps followed in numpy before exact tracking


def alive_word_counts(lmax):
    cur = {0: 1}
    out = [1]
    for s in range(1, lmax + 1):
        nxt = {}
        for a, c in cur.items():
            for b in (a, a + 1):
                if 3 ** b > 2 ** s:
                    nxt[b] = nxt.get(b, 0) + c
        cur = nxt
        out.append(sum(cur.values()))
    return out


ALIVE = alive_word_counts(1200)


def limit(K):
    for L in range(K, 1201):
        if Fraction(ALIVE[L], 2 ** (L - K)) < Fraction(1, K * K):
            return L
    raise ValueError(K)


def follow(n, q, L):
    """Exact.  Returns (alive at step L, U^L(n) periodic, last step alive and not yet periodic)."""
    m, a = n, 0
    seen = {m: 0}
    death = entry = None
    s = 0
    while entry is None or s < L or (death is None and s < entry + 4 * L):
        s += 1
        if m & 1:
            m = (3 * m + q) // 2
            a += 1
        else:
            m //= 2
        if death is None and 3 ** a < 2 ** s:
            death = s
        if entry is None:
            if m in seen:
                entry = seen[m]          # first index of a periodic point
            else:
                seen[m] = s
        if s > 200000:
            raise RuntimeError("no cycle and no death within 200000 steps: %d/%d" % (n, q))
    if death is None:                # alive for ever inside a cycle that expands in the coefficient
        death = s + 1
    return death > L, entry <= L, min(death - 1, entry - 1)


def run(K, sign):
    N = 1 << K
    L = limit(2 * K)
    qs = np.arange(1, N, 2, dtype=np.int64)
    per_n = max(1, (1 << 22) // len(qs))
    total = alive_L = not_periodic = 0
    best = (0, None)
    for lo in range(1, N, per_n):
        ns = np.arange(lo, min(lo + per_n, N), dtype=np.int64)
        n = np.repeat(ns, len(qs))
        q = np.tile(qs, len(ns))
        g = np.gcd(n, q) == 1
        n, q = sign * n[g], q[g]
        total += len(n)
        m = n.copy()
        a = np.zeros(len(m), dtype=np.int64)
        for s in range(1, switch(K) + 1):
            o = (m & 1) == 1
            m = np.where(o, (3 * m + q) >> 1, m >> 1)
            a += o
            keep = a * L3 > s
            m, q, n, a = m[keep], q[keep], n[keep], a[keep]
        for nn, qq in zip(n.tolist(), q.tolist()):
            al, per, surv = follow(nn, qq, L)
            if al:
                alive_L += 1
                not_periodic += not per
            if surv > best[0]:
                best = (surv, (nn, qq))
    valid = best[0] >= switch(K)
    print("K=%d sign %+d: %d reduced fractions; L(2K)=%d; alive at L(2K): %d, of which not at a "
          "periodic point: %d; longest survival before a periodic point: %d (start %d/%d), "
          "%d steps to spare%s"
          % (K, sign, total, L, alive_L, not_periodic, best[0], best[1][0], best[1][1],
             L - best[0], "" if valid else " [margin NOT valid: below the switch step %d]" % switch(K)),
          flush=True)


if __name__ == "__main__":
    args = sys.argv[1:]
    sign = -1 if "--neg" in args else 1
    for K in (int(x) for x in args if x != "--neg"):
        run(K, sign)
