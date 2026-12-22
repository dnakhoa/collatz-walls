import numpy as np, math, time
TH = math.log(2, 3)
def model(j):
    n = 1 << j
    s = np.arange(n, dtype=np.int64)
    nx = []
    for a in (0, 1):
        x = s + (a << j)
        t = np.where(x & 1, (3 * x + 1) >> 1, x >> 1)
        nx.append(((t % n).astype(np.int32), ((t + 2) % n).astype(np.int32)))
        del x, t
    return nx
def gain(j, p, nx, iters=4000, tol=2e-8):
    n = 1 << j
    r = (np.arange(n) & 1).astype(np.float64)
    h = np.zeros(n)
    for it in range(iters):
        v = r + h
        new = np.maximum((1 - p) * v[nx[0][0]] + p * v[nx[0][1]],
                         (1 - p) * v[nx[1][0]] + p * v[nx[1][1]])
        d = new - h
        lo, hi = d.min(), d.max()
        h = new - new[0]
        if hi - lo < tol: break
    return lo, hi
t0 = time.time()
for j, a, b, steps in ((20, 0.075, 0.079, 5), (22, 0.070, 0.074, 5), (24, 0.062, 0.072, 6), (26, 0.058, 0.068, 5)):
    nx = model(j)
    for _ in range(steps):
        m = (a + b) / 2
        lo, hi = gain(j, m, nx)
        if hi < TH: b = m
        elif lo > TH: a = m
        else: break
    print(f"depth {j}: crossing in ({a:.5f}, {b:.5f}); j*p = {j*(a+b)/2:.3f}; t={time.time()-t0:.0f}s", flush=True)
    del nx
