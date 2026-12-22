import numpy as np, math, time, sys
TH = math.log(2, 3)
def model(j):
    n = 1 << j
    s = np.arange(n, dtype=np.int64)
    nx = []
    for a in (0, 1):
        x = s + (a << j)
        t = np.where(x & 1, (3 * x + 1) >> 1, x >> 1)
        nx.append(((t % n).astype(np.int32), ((t + 2) % n).astype(np.int32)))
    return nx
def gain_bounds(j, p, nx, iters=4000, tol=2e-9):
    n = 1 << j
    r = (np.arange(n) & 1).astype(float)
    h = np.zeros(n)
    for it in range(iters):
        v = r + h
        new = np.maximum((1 - p) * v[nx[0][0]] + p * v[nx[0][1]],
                         (1 - p) * v[nx[1][0]] + p * v[nx[1][1]])
        d = new - h
        lo, hi = d.min(), d.max()
        h = new - new[0]
        if hi - lo < tol:
            break
    return lo, hi, it
t0 = time.time()
for j, ps in ((20, (0.079, 0.075)), (22, (0.074, 0.070))):
    nx = model(j)
    for p in ps:
        lo, hi, it = gain_bounds(j, p, nx)
        print(f"depth {j} p={p}: {lo:.6f} <= gain <= {hi:.6f}; below log_3 2: {hi < TH}; above: {lo > TH}; iters {it}; t={time.time()-t0:.0f}s", flush=True)
