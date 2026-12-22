"""Referee, Section 186 uniformity.  For alpha = [0; d, 1, 1, ...], d in {1,2}^N (last digit idle),
window levels M..M+3 (M = N-5).  For every deep gap (endpoint position):
  * exact Ostrowski digits b_{j+1} of x (x = sum b_{j+1} theta_j, theta_j = q_j alpha - p_j),
  * mismatch index at level k by the 4-case formula (i_k = sum_{j<=k} b_{j+1} q_j, T_k = tail):
      sigma T_k > 0 -> i_k ; sigma T_k < 0 and b_{k+1} >= 1 -> i_k - q_k ;
      sigma T_k <= -delta_{k+1} and b_{k+1} = 0 -> i_k + q_{k+1} - q_k ; else none,
    CHECKED against an independent arc sweep (w_i != w_{i+q} iff an endpoint lies between P_i, P_{i+q}).
  * deep embedding: a window at levels K..K+3 of any alpha whose digits a_{K-M+1}.. equal d, with
    rho = q_{K-M-1}/q_{K-M} in [0,1] and endpoint low part E = sum_{j<=K-M} b q_j in [0, q_{K-M+1}):
    u = (sum_{j>=1} c_j (q_j + rho p_j) + t) / (q_k + rho p_k),  t in [0, a_1 + rho),
    lambda = (q_{k+1} + rho p_{k+1}) / (q_k + rho p_k).
Rigorous (termwise, interval) lower bound on the c needed by a pair at each level; pair LB = max
over levels; prints min over pairs and strings of LB / log2 3 (and the non-robust S* for comparison).
usage: robust.py N [procs] [mod] [res]"""
import sys, math, itertools
from fractions import Fraction as F
from multiprocessing import Pool
L3 = math.log2(3)
N = int(sys.argv[1]); M = N - 5; KMIN, KMAX = M, M + 3
PROCS = int(sys.argv[2]) if len(sys.argv) > 2 else 4
MOD = int(sys.argv[3]) if len(sys.argv) > 3 else 1
RES = int(sys.argv[4]) if len(sys.argv) > 4 else 0
SF = 1.20  # single filter slack (necessary condition)

def conv(a):
    p = [1, 0]; q = [0, 1]
    for x in a: p.append(x * p[-1] + p[-2]); q.append(x * q[-1] + q[-2])
    return p[1:], q[1:]

def run(digs):
    a = list(digs) + [1] * 60
    p, q = conv(a)
    P, QQ = p[-1], q[-1]
    n = q[N]
    pts = [(i * P) % QQ for i in range(n)]
    order = sorted(range(n), key=lambda i: pts[i])
    pos = [0] * n
    for r_, i in enumerate(order): pos[i] = r_
    alpha = F(P, QQ)
    th = [q[j] * alpha - p[j] for j in range(KMAX + 4)]
    dl = [abs(t) for t in th]
    # arc sweep (independent)
    sweep = {}
    for k in range(KMIN, KMAX + 1):
        qk, Q = q[k], q[k + 1]
        Mg = [[] for _ in range(n)]
        for i in range(Q):
            j = i + qk; dfw = (pts[j] - pts[i]) % QQ
            lo, hi = (pos[i], pos[j]) if dfw < QQ - dfw else (pos[j], pos[i])
            g = lo
            while g != hi: Mg[g].append(i); g = (g + 1) % n
        sweep[k] = Mg
    # per gap: digits, formula, check, robust data
    bad = 0
    data = {}
    for g in range(n):
        x0 = order[g]; x1 = order[(g + 1) % n]
        a0 = pts[x0]; a1_ = pts[x1] if g + 1 < n else pts[x1] + QQ
        x = F(a0 + a1_, 2 * QQ)
        if x >= 1 - alpha: x -= 1
        T = x; b = []
        for j in range(KMAX + 2):
            y = T / th[j]; eta = dl[j + 1] / dl[j]
            bj = 0 if y < eta else math.floor(y - eta) + 1
            b.append(bj); T -= bj * th[j]
        rec = []
        for k in range(KMIN, KMAX + 1):
            ik = sum(b[j] * q[j] for j in range(k + 1))
            Tk = x - sum(b[j] * th[j] for j in range(k + 1))
            s = 1 if th[k] > 0 else -1
            sT = s * Tk
            c = b[:k + 1] + [0]
            if sT > 0: pass
            elif b[k] >= 1: c[k] -= 1
            elif sT <= -dl[k + 1]: c[k + 1] += 1; c[k] -= 1
            else: c = None
            idx = None if c is None else sum(c[j] * q[j] for j in range(k + 2))
            sw = sweep[k][g]
            if (idx is None and sw) or (idx is not None and sw != [idx]): bad += 1
            rec.append(c)
        data[g] = rec
    # robust intervals per gap and level
    def qr(j, rho): return q[j] + rho * p[j]
    lam = []
    for k in range(KMIN, KMAX + 1):
        v = [qr(k + 1, r) / qr(k, r) for r in (0, 1)]
        lam.append((min(v), max(v), q[k + 1] / q[k]))
    cf2 = (SF * L3) ** 2
    tups = {}
    for g, rec in data.items():
        t = []; ok = True
        for li, (k, c) in enumerate(zip(range(KMIN, KMAX + 1), rec)):
            if c is None:
                if lam[li][0] + 1 > cf2: ok = False; break
                t.append(None); continue
            vals_lo = []; vals_hi = []
            for r in (0, 1):
                A = sum(c[j] * qr(j, r) for j in range(1, k + 2))
                vals_lo.append(A / qr(k, r))
                vals_hi.append((A + a[0] + r) / qr(k, r))
            lo, hi = min(vals_lo), max(vals_hi)
            exact = sum(c[j] * q[j] for j in range(k + 2)) / q[k]
            if lo + 1 > cf2: ok = False; break
            t.append((lo, hi, exact))
        if ok: tups.setdefault(tuple(t), g)
    T_ = list(tups)
    def lb_level(x, y, lm):
        pr = [z for z in (x, y) if z is not None]
        if not pr: return lm[0] + 1
        if len(pr) == 1:
            lo, hi, _ = pr[0]
            return max(lo + 1, (lm[0] + 1) / (hi + 1))
        best = 1e9
        for (u, v) in ((pr[0], pr[1]), (pr[1], pr[0])):
            if u[0] > v[1]: continue          # order u <= v impossible
            r = max(u[0] + 1, (v[0] + 1) / (u[1] + 1), (lm[0] + 1) / (v[1] + 1))
            best = min(best, r)
        return best
    def ex_level(x, y, lm):
        pr = sorted(z[2] for z in (x, y) if z is not None)
        if not pr: return lm[2] + 1
        if len(pr) == 1: return max(pr[0] + 1, (lm[2] + 1) / (pr[0] + 1))
        return max(pr[0] + 1, (pr[1] + 1) / (pr[0] + 1), (lm[2] + 1) / (pr[1] + 1))
    bestR = 9.0; bestE = 9.0; arg = None
    for i_, x in enumerate(T_):
        for y in T_[i_:]:
            s = 0.0
            for xx, yy, lm in zip(x, y, lam):
                s = max(s, lb_level(xx, yy, lm))
                if s >= bestR: break
            if s < bestR: bestR = s; arg = (x, y)
            e = max(ex_level(xx, yy, lm) for xx, yy, lm in zip(x, y, lam))
            bestE = min(bestE, e)
    return digs, bad, bestR / L3, bestE / L3, len(T_), arg

if __name__ == '__main__':
    strs = [d for d in itertools.product((1, 2), repeat=N - 1)]
    strs = [d + (1,) for t, d in enumerate(strs) if t % MOD == RES]
    with Pool(PROCS) as pool: res = pool.map(run, strs, chunksize=2)
    print('N=%d window %d..%d strings=%d formula-mismatches=%d' % (N, KMIN, KMAX, len(res), sum(r[1] for r in res)))
    R = sorted(res, key=lambda r: r[2])
    print('min robust LB S = %.5f   min exact S* = %.5f' % (R[0][2], min(r[3] for r in res)))
    for thr in (1.0, 1.01, 1.02, 1.03, 1.05):
        print('  robust LB <= %.2f: %d' % (thr, sum(1 for r in res if r[2] <= thr)))
    for r in R[:4]: print('   ', ''.join(map(str, r[0])), 'LB %.5f exact %.5f tuples %d' % (r[2], r[3], r[4]))
    print('worst pair', R[0][5])
