"""Cycles of the limited-carry maps T_d (see carry_ladder.py): every odd n < N is followed until it drops below
its start or closes a cycle; cycle minima are listed per depth.  usage: carry_ladder_cycles.py N dmin dmax"""
import sys
from carry_ladder import T
N, d0, d1 = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
for d in range(d0, d1 + 1):
    minima = []; stuck = 0
    for n in range(1, N, 2):
        x = T(n, d); steps = 1
        while x > n and steps < 20000: x = T(x, d); steps += 1
        if x == n: minima.append((n, steps))
        elif x > n: stuck += 1
    print("d=%d odd cycle minima below %d: %d  unresolved %d  %s" % (d, N, len(minima), stuck,
          " ".join("%d(%d)" % m for m in minima[:40])), flush=True)
