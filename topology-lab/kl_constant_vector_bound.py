# Two certified-by-formula lower bounds for gamma_{n+1} from the constant vector, n = depth:
#  direct : sup{ g : min_m (F_{2^g}^n 1)(m) > 1 }                              (criterion of Section 30)
#  gibbs  : min_m H/(H + log(1/Z)) over m with Z < 1, Z = F_2^n 1(m), H = entropy of the weights m/y
#           (sum_y w^g >= Z^g exp((1-g) H), Gibbs' inequality)
import numpy as np, math
al = math.log2(3)
def maps(P):
    s_ = np.arange(3 * P, dtype=np.int64); m = 3 * s_ + 2
    i4 = (((4 * m) % (3 * P)) - 2) // 3; c9 = m % 9
    sel2 = np.nonzero(c9 == 2)[0]; u2 = (((4 * m[sel2] - 2) // 3) % (3 * P) - 2) // 3
    sel8 = np.nonzero(c9 == 8)[0]; u8 = (((2 * m[sel8] - 1) // 3) % (3 * P) - 2) // 3
    return i4, sel2, u2, sel8, u8
def minF(g, n):
    lam = 2.0 ** g; w4, w2, w8 = lam ** -2, lam ** (al - 2), lam ** (al - 1)
    V = np.ones(1)
    for _ in range(n):
        i4, sel2, u2, sel8, u8 = maps(len(V))
        new = w4 * V[i4]; new[sel2] += w2 * V[u2]; new[sel8] += w8 * V[u8]; V = new
    return V.min()
def gibbs(n):
    a = (0.25, 0.75, 1.5); la = [x * math.log(1 / x) for x in a]
    Z = np.ones(1); E = np.zeros(1)
    for _ in range(n):
        i4, sel2, u2, sel8, u8 = maps(len(Z))
        nZ = a[0] * Z[i4]; nE = la[0] * Z[i4] + a[0] * E[i4]
        nZ[sel2] += a[1] * Z[u2]; nE[sel2] += la[1] * Z[u2] + a[1] * E[u2]
        nZ[sel8] += a[2] * Z[u8]; nE[sel8] += la[2] * Z[u8] + a[2] * E[u8]
        Z, E = nZ, nE
    H = np.log(Z) + E / Z
    thin = Z < 1
    val = H[thin] / (H[thin] + np.log(1 / Z[thin]))
    k = np.argmin(val)
    return float(val[k]), float(Z[thin][k]), float(H[thin][k]), float(H[np.argmin(Z)]), float(Z.min())
for n in range(3, 14):
    lo, hi = 0.0, 1.0
    for _ in range(30):
        mid = (lo + hi) / 2
        if minF(mid, n) > 1: lo = mid
        else: hi = mid
    gb, Zk, Hk, Hmin, Zmin = gibbs(n)
    print('n=%2d  direct=%.4f  gibbs=%.4f (at Z=%.4f, H=%.3f)   at the thinnest tree: Z=%.4f H=%.3f H/n=%.3f' % (n, lo, gb, Zk, Hk, Zmin, Hmin, Hmin / n))
