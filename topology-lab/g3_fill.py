#!/usr/bin/env python3
"""
Compute every G_3 value that  beast_a_g3_cert.py prove G3 G2 [bits]  needs, one ladder level at a time.
Each round runs the driver in plan mode, reads the uncomputed widths whose ladder below is exact,
and computes them with g3_lab.exact_G3 (results go to g3_cache.json).

Usage: python3 g3_fill.py G3 G2 bits [nproc] [max_width]
"""
import os
import subprocess
import sys
import time

import g3_lab

HERE = os.path.dirname(os.path.abspath(__file__))
g3, g2, bits = sys.argv[1], sys.argv[2], sys.argv[3]
nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 6
max_width = int(sys.argv[5]) if len(sys.argv) > 5 else 10 ** 9
t0 = time.perf_counter()
while True:
    out = subprocess.run([sys.executable, os.path.join(HERE, "beast_a_g3_cert.py"), "plan", g3, g2, bits],
                         capture_output=True, text=True, check=True).stdout
    miss = []
    for line in out.splitlines():
        if line.startswith("FIRST_MISSING"):
            miss = [int(v) for v in line.split()[1:]]
        if line.startswith("X_0"):
            print("plan:", line, flush=True)
    miss = [b for b in miss if b <= max_width]
    if not miss:
        break
    for b in miss:
        t = time.perf_counter()
        u3, a3, _, aw = g3_lab.exact_G3(b, nproc)
        print(f"G_3({b}): a3={a3} (B+{a3 - b}) u3={u3:.3f}  {time.perf_counter() - t:.1f}s  witness {aw}", flush=True)
print(f"all needed widths computed in {time.perf_counter() - t0:.0f}s", flush=True)
