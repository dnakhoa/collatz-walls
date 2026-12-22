# Depth game without index tables.  The action only toggles the top bit of the
# next state, and the next state of s = 2k is k, of s = 2k+1 is 3k+2 (mod 2^j).
import numpy as np, math, sys, time
TH = math.log(2, 3)
def gain(j, p, dt, iters=3000, tol=None):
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
    return lo, hi, it
if __name__ == "__main__":
    t0 = time.time()
    jobs = sys.argv[1:]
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
