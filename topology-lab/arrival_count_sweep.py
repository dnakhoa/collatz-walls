"""Starts below 2^K not yet at 1 by time t (Axiom P, OPEN_BARRIER.md Section 39, items 51 and 59).

Processes the starts in blocks of 2^22 and accumulates the histogram of the number of steps
needed to reach 1, so memory stays small.

    python3 capped_run.py 5 3000 python3 -u arrival_count_sweep.py 26
"""
import sys
import numpy as np

K = int(sys.argv[1])
N = 1 << K
B = 1 << 22
TM = 2000
hist = np.zeros(TM + 1, dtype=np.int64)   # hist[t] = starts in [2, N) first at 1 at time t
exact = 0
for lo in range(0, N, B):
    y = np.arange(max(lo, 2), min(lo + B, N), dtype=np.int64)
    t = 0
    big = []
    while y.size:
        t += 1
        o = (y & 1) == 1
        y = np.where(o, (3 * y + 1) >> 1, y >> 1)
        m = y > (1 << 60)
        if m.any():
            big += [(int(v), t) for v in y[m]]
            y = y[~m]
        one = y == 1
        k = int(one.sum())
        if k:
            hist[t] += k
            y = y[~one]
    for v, t0 in big:                      # rare: finish in exact integers
        t = t0
        while v != 1:
            v = (3 * v + 1) >> 1 if v & 1 else v >> 1
            t += 1
        hist[t] += 1
        exact += 1
assert hist.sum() == N - 2
left = (N - 2) - np.cumsum(hist)          # left[t] = starts not yet at 1 after t steps
out = {}
for g in (0.915, 0.84, 0.5):
    out[g] = int(np.argmax(left < N ** g))
last = int(np.nonzero(hist)[0].max())
print("K=%d: not yet at 1 falls below 2^(0.915K) at t=%d (%.2f K), below 2^(0.84K) at t=%d (%.2f K), "
      "below 2^(K/2) at t=%d (%.2f K); all at 1 by t=%d (%.2f K); orbits finished in exact integers: %d"
      % (K, out[0.915], out[0.915] / K, out[0.84], out[0.84] / K, out[0.5], out[0.5] / K, last, last / K, exact))
