#!/usr/bin/env python3
"""Compare the stored three-block values (g3_cache.json, from g3_exact.c and g3_lab.py) with the second
implementation g3_second.c, which walks parity prefixes and shares no code or method with the first.

For each stored width B <= BMAX:
    a3(B) must equal max(B - 3, maxK)            (generic bound, exceptional maximum)
    u3(B) must equal max(B + (delta-1)(B-3) - 3 + 1e-8 B, maxU)  within 1e-9
(the first implementation pads log2 upwards by about 1e-11).

Usage: python3 g3_second_check.py [BMAX] [nproc]        (default 566 and 4; 566 takes some minutes)
Ledger Section 33, item 8.
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 566
NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 4
DM1 = 1.5849625007211563 - 1.0

cache = json.load(open(os.path.join(HERE, "g3_cache.json")))
widths = sorted(int(b) for b in cache if int(b) <= BMAX)
bins = {}


def binary(nl):
    if nl not in bins:
        path = "/tmp/collatz_g3_second_%d" % nl
        subprocess.run(["cc", "-O2", "-DNL=%d" % nl, "-o", path, os.path.join(HERE, "g3_second.c"), "-lm"], check=True)
        bins[nl] = path
    return bins[nl]


subprocess.run([binary(5), "test"], check=True)
bad = 0
print("%6s %6s %6s %16s %16s %12s %7s" % ("B", "a3", "second", "u3", "second", "exceptional", "sec"))
for B in widths:
    nl = B // 30 + 3
    t0 = time.time()
    procs = [subprocess.Popen([binary(nl), str(B), str(NPROC), str(i)], stdout=subprocess.PIPE, text=True) for i in range(NPROC)]
    leaves, maxK, maxU = 0, 0, -1e300
    for p in procs:
        out, _ = p.communicate()
        assert p.returncode == 0, (B, p.returncode)
        f = out.split()
        assert int(f[0]) == B
        leaves += int(f[2]); maxK = max(maxK, int(f[3])); maxU = max(maxU, float(f[4]))
    a2 = max(B - 3, maxK)
    u2 = max(B + DM1 * (B - 3) - 3.0 + 1e-8 * B, maxU)
    a1, u1 = cache[str(B)]["a3"], cache[str(B)]["u3"]
    ok = a1 == a2 and abs(u1 - u2) < 1e-9
    bad += not ok
    print("%6d %6d %6d %16.9f %16.9f %12d %7.1f %s" % (B, a1, a2, u1, u2, leaves, time.time() - t0, "ok" if ok else "MISMATCH"), flush=True)
print("widths compared: %d, mismatches: %d" % (len(widths), bad))
sys.exit(1 if bad else 0)
