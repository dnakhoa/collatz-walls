# Exact laws mu_m of the Syracuse variable on Z/3^m (X = 2^{-a}(1 + 3X'), a geometric), m <= 9.
# Checks: projective consistency, p_m = mu_m(-1) >= 2^-m, r_m = 2^m p_m non-decreasing,
# and Osc_{m,n} >= 2^-m / 6 for m < n.
import numpy as np
M = 9
mu = {0: np.array([1.0])}
for m in range(1, M + 1):
    q = 3 ** m
    P = 2 * 3 ** (m - 1)                      # order of 2 modulo 3^m
    prev = mu[m - 1]
    u = (1 + 3 * np.arange(3 ** (m - 1), dtype=np.int64)) % q
    inv2 = pow(2, -1, q)
    cur = np.zeros(q)
    f = 1.0; x = u.copy()
    norm = 1.0 - 2.0 ** (-P) if P < 1000 else 1.0
    for a in range(1, P + 1):
        x = (x * inv2) % q
        f *= 0.5
        if f < 1e-300: break
        np.add.at(cur, x, prev * (f / norm))
    mu[m] = cur
for m in range(1, M + 1):
    assert abs(mu[m].sum() - 1) < 1e-12
    proj = mu[m].reshape(3, 3 ** (m - 1)).sum(axis=0)          # reduce mod 3^(m-1)
    assert np.abs(proj - mu[m - 1]).max() < 1e-12, m
def osc(m, n):
    rep = np.tile(mu[m], 3 ** (n - m)) / 3 ** (n - m)
    return np.abs(mu[n] - rep).sum()
print(" m   r_m=2^m mu_m(-1)   Osc(m,m+1)   Osc(m,9)   2^-m/6    Osc(m,9)*2^m")
rprev = 0
for m in range(1, M):
    r = 2 ** m * mu[m][-1]
    assert r >= rprev - 1e-12 and r >= 1 - 1e-12
    rprev = r
    o1, o9 = osc(m, m + 1), osc(m, M)
    assert o9 >= o1 - 1e-12 and o1 >= 2.0 ** (-m) / 6 - 1e-15
    print(f"{m:2d}   {r:.6f}          {o1:.6f}     {o9:.6f}   {2.0**(-m)/6:.6f}   {o9*2**m:.3f}")
print("max atom at -1 for every m:", all(int(np.argmax(mu[m])) == 3**m - 1 for m in range(1, M + 1)))
