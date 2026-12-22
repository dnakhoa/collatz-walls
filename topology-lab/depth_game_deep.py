#!/usr/bin/env python3
"""Section 38, item 6(e): where the depth-game value crosses log_3 2, at depths
too large for quenched_bit_lab.py.  Same game, same relative value iteration.

Usage: python3 depth_game_deep.py  j  p_low  p_high  bisections  float64|float32  [...]
  e.g. python3 capped_run.py 5 3500 python3 depth_game_deep.py 28 0.0595 0.0625 6 float32
Memory: three arrays of 2^j numbers (1.5 GB at depth 26 in float64, 3 GB at
depth 28 in float32).  Results of 2026-12-12: depth 24: 0.0680, depth 26:
0.0642, depth 28 (float32): 0.0608.  Agrees with the lab script at depths 8,
16, 20 in both precisions.  Bisection on a computed value; not a certificate.
       python3 depth_game_deep.py cover j a b   certifies the value below log_3 2
       on [a, b] as quenched_bit_lab.py cover does (double precision).
"""
# Depth game without index tables.  The action only toggles the top bit of the
# next state, and the next state of s = 2k is k, of s = 2k+1 is 3k+2 (mod 2^j).
import numpy as np, math, sys, time
TH = math.log(2, 3)
def gain(j, p, dt, iters=3000, tol=None, with_slope=False):
    n = 1 << j; half = n >> 1
    tol = tol or (2e-8 if dt == np.float64 else 3e-5)
    h = np.zeros(n, dtype=dt)
    w = np.empty(n, dtype=dt); m = np.empty(n, dtype=dt)
    k1 = (n - 2 + 2) // 3            # number of k with 3k+2 < n
    while 3 * k1 + 2 < n: k1 += 1
    while k1 > 0 and 3 * (k1 - 1) + 2 >= n: k1 -= 1
    for it in range(iters):
        # v = parity + h, stored in h temporarily
        h[1::2] += 1
        # w[x] = (1-p) v[x] + p v[x+2]
        np.multiply(h, 1 - p, out=w)
        np.multiply(h[2:], p, out=m[:-2]); w[:-2] += m[:-2]; w[-2:] += p * h[:2]
        h[1::2] -= 1
        # m[x] = max(w[x], w[x ^ top])
        np.maximum(w[:half], w[half:], out=m[:half]); m[half:] = m[:half]
        # new[2k] = m[k]; new[2k+1] = m[(3k+2) mod n]
        w[0::2] = m[:half]
        w[1:2 * k1:2] = m[2:3 * k1 + 2:3][:k1]
        r0 = 3 * k1 + 2 - n
        w[2 * k1 + 1::2] = m[r0::3][:half - k1]
        w -= h                         # d = new - h
        lo, hi = float(w.min()), float(w.max())
        w += h
        h, w = w, h
        h -= h[0]
        if hi - lo < tol: break
    if not with_slope:
        return lo, hi, it
    if j < 2:
        raise ValueError("the slope needs depth j >= 2")
    # bounds and slope for the final h itself (as in quenched_bit_lab.depth_game):
    # one more sweep, then slope = max |v[x+2] - v[x]|, v = parity + h
    h[1::2] += 1
    np.multiply(h, 1 - p, out=w)
    np.multiply(h[2:], p, out=m[:-2]); w[:-2] += m[:-2]; w[-2:] += p * h[:2]
    np.subtract(h[2:], h[:-2], out=m[:-2]); np.abs(m[:-2], out=m[:-2])
    slope = max(float(m[:-2].max()), abs(float(h[0] - h[-2])), abs(float(h[1] - h[-1])))
    h[1::2] -= 1
    np.maximum(w[:half], w[half:], out=m[:half]); m[half:] = m[:half]
    w[0::2] = m[:half]
    w[1:2 * k1:2] = m[2:3 * k1 + 2:3][:k1]
    w[2 * k1 + 1::2] = m[3 * k1 + 2 - n::3][:half - k1]
    w -= h
    return float(w.min()), float(w.max()), slope
if __name__ == "__main__":
    t0 = time.time()
    jobs = sys.argv[1:]
    if jobs and jobs[0] == "cover":      # cover j a b: certify value < log_3 2 on [a, b]
        j, pa, pb = int(jobs[1]), float(jobs[2]), float(jobs[3])
        pcur, nev, worst = pa, 0, 1.0
        while pcur < pb:
            lo, hi, slope = gain(j, pcur, np.float64, with_slope=True)
            nev += 1
            margin = TH - hi - 1e-9
            if margin <= 0:
                print(f"cover depth {j}: FAIL at p = {pcur:.6f}, upper bound {hi:.6f}"); sys.exit(1)
            worst = min(worst, margin)
            pcur += margin / (2 * slope)
            print(f"  p covered up to {pcur:.5f} (margin {margin:.5f}, slope {slope:.2f}, t={time.time()-t0:.0f}s)", flush=True)
        print(f"cover depth {j}: value < log_3 2 for all p in [{pa}, {pb}] ({nev} evaluations, smallest margin {worst:.5f}): PASS")
        sys.exit(0)
    for i in range(0, len(jobs), 5):
        j, a, b, steps, dt = int(jobs[i]), float(jobs[i+1]), float(jobs[i+2]), int(jobs[i+3]), getattr(np, jobs[i+4])
        for _ in range(steps):
            mid = (a + b) / 2
            lo, hi, it = gain(j, mid, dt)
            if hi < TH: b = mid
            elif lo > TH: a = mid
            else:
                print(f"  undecided at p={mid:.6f}: [{lo:.6f},{hi:.6f}]"); break
        print(f"depth {j} ({jobs[i+4]}): crossing in ({a:.5f}, {b:.5f}); j*p = {j*(a+b)/2:.4f}; j*p/ln j = {j*(a+b)/2/math.log(j):.4f}; t={time.time()-t0:.0f}s", flush=True)
