#!/usr/bin/env python3
"""Stage 240 -- the Krasikov-Lagarias inequalities are saturated at every level.

CORE_AXES: the level-k functions are infima over every integer a = m (mod 3^k),
  so neither cut is in the object: positivity is absent (the class of -1 is a
  class like any other) and all-prime integrality is absent (the classes of
  1/5, 187/5 mod 3^k are ordinary classes).  The lab proves this blindness as
  an exact conjugacy (T6) instead of assuming it.
KILL_GATE_1_STAGE: at fixed k in {5,6,7,8}, does any quadratic, min-of-sums or
  2-adic-coupled constraint give an exponent strictly above the linear
  programme, and does the level-k system separate 3x+1 from 3x-1 and 3x+5?
  Killed if (a) the linear optimum is an exact solution of the inequalities,
  (b) the 2-adic product system has the same optimum, (c) the only constraint
  that does beat level k is level k+1 rewritten, and (d) 3x-1, 3x+5 give the
  same optimum.

Object.  Classes m = 2 (mod 3) modulo 3^k, N = 3^(k-1) of them.  The linear
programme L_k(lam) of Krasikov-Lagarias (Acta Arith. 109, 2003) is feasible
iff there is c >= 1 with c <= F_lam(c), where

    F_lam(c)_m = lam^-2 c_{4m} + w_m(lam) * min_{d=0,1,2} c_{t(m) + d 3^(k-1)},

    m = 2 (mod 9):  t = (4m-2)/3 mod 3^(k-1),  w = lam^(alpha-2)
    m = 5 (mod 9):  no second term
    m = 8 (mod 9):  t = (2m-1)/3 mod 3^(k-1),  w = lam^(alpha-1)

and alpha = log2(3).  F_lam is monotone and homogeneous of degree one.

Run:  python3 stage240_kl_saturation_lab.py        (about a minute)
"""
import math
import sys
import time

import numpy as np
from scipy.optimize import linprog
from scipy.signal import lfilter
from scipy.sparse import coo_matrix

AL = math.log2(3)
checks = 0
errors = 0

# Table 2 of Krasikov-Lagarias 2003: k -> (gamma_k, C_k^max).  Their gamma_k
# is the exponent of a feasible point, so it is a lower bound for the optimum.
KL_TABLE = {
    2: (0.4365880, 1.8316920), 3: (0.6112620, 3.4881908),
    4: (0.6891080, 5.4951954), 5: (0.7335790, 9.0756176),
    6: (0.7608180, 12.8769418), 7: (0.7825670, 20.1963763),
    8: (0.8031960, 29.1315157), 9: (0.8168300, 43.3394210),
    10: (0.8295450, 64.9801068), 11: (0.8417560, 98.4009647),
}


def check(ok, msg):
    global checks, errors
    checks += 1
    if not ok:
        errors += 1
        print("  FAIL:", msg)
    return ok


# ---------------------------------------------------------------- the system

def build(k, c=1):
    """Level-k system for T(n) = (3n+c)/2 (n odd), n/2 (n even).

    Classes are m = 2c (mod 3) modulo 3^k, index i = (m - r0)/3.
    kind: 0 dead, 1 direct child (2m-c)/3 (weight lam^(alpha-1)),
          2 child through one doubling (4m-2c)/3 (weight lam^(alpha-2)).
    tgt:  index of the child class modulo 3^(k-1).
    """
    M, N, r0 = 3 ** k, 3 ** (k - 1), (2 * c) % 3
    ms = np.arange(N, dtype=np.int64) * 3 + r0
    perm4 = ((4 * ms) % M - r0) // 3
    n1 = ((2 * ms - c) // 3) % N
    res = n1 % 3
    direct, dead = res == r0, res == 0
    kind = np.where(dead, 0, np.where(direct, 1, 2)).astype(np.int8)
    t = np.where(direct, n1, (2 * n1) % N)
    tgt = np.where(dead, 0, (t - r0) // 3)
    return {"k": k, "c": c, "N": N, "r0": r0, "ms": ms, "perm4": perm4,
            "kind": kind, "tgt": tgt}


def weights(s, lam):
    return np.where(s["kind"] == 1, lam ** (AL - 1),
                    np.where(s["kind"] == 2, lam ** (AL - 2), 0.0))


def lift_min(c):
    n3 = len(c) // 3
    return np.minimum(np.minimum(c[:n3], c[n3:2 * n3]), c[2 * n3:])


def F(c, lam, s):
    return lam ** -2 * c[s["perm4"]] + weights(s, lam) * lift_min(c)[s["tgt"]]


def eigen(apply, n, x=None, tol=1e-13, itmax=400000):
    """Damped power iteration.  For a monotone homogeneous map with a positive
    eigenvector, min(F(x)/x) <= eigenvalue <= max(F(x)/x) for every x > 0."""
    x = np.ones(n) if x is None else x
    for _ in range(itmax):
        y = apply(x)
        q = y / x
        lo, hi = q.min(), q.max()
        if hi - lo < tol * hi:
            break
        x = 0.5 * (x + y)
        x /= x.min()
    return lo, hi, x


def root(make_apply, n, a=1.0, b=2.0, steps=60):
    """Largest lam with eigenvalue >= 1, by bisection."""
    x = None
    for _ in range(steps):
        mid = 0.5 * (a + b)
        lo, hi, x = eigen(make_apply(mid), n, x)
        if 0.5 * (lo + hi) >= 1:
            a = mid
        else:
            b = mid
    lam = 0.5 * (a + b)
    lo, hi, x = eigen(make_apply(lam), n, x)
    return lam, x, hi - lo


def lam_level(s):
    return root(lambda lam: (lambda c: F(c, lam, s)), s["N"])


# ------------------------------------------------- T1  the published table

def t1_table(levels):
    print("T1  level-k optimum against Table 2 of Krasikov-Lagarias 2003")
    out = {}
    for k in range(2, 12):
        s = build(k)
        lam, x, res = lam_level(s)
        g = math.log2(lam)
        gk, ck = KL_TABLE[k]
        spread = x.max() / x.min()
        check(-1e-7 <= g - gk <= 5e-6, "gamma_%d = %.7f vs published %.7f" % (k, g, gk))
        check(abs(spread / ck - 1) < 1e-5, "C_max at k = %d" % k)
        out[k] = (lam, x, s)
        print("    k = %2d  gamma = %.7f  (published %.7f)  lambda = %.9f  "
              "C_max = %.5f  (published %.5f)" % (k, g, gk, lam, spread, ck))
    levels.update(out)


# ------------------------------------------------------- T2  saturation

def t2_saturation(levels):
    print("T2  saturation: the optimum is an exact solution of the inequalities")
    for k in range(2, 12):
        lam, x, s = levels[k]
        # hypothesis of the eigenvector theorem: m -> 4m is one cycle
        seen, i, n = 0, 0, s["N"]
        while True:
            seen += 1
            i = int(s["perm4"][i])
            if i == 0 or seen > n:
                break
        check(seen == n, "m -> 4m is one cycle at k = %d" % k)
        y = F(x, lam, s)
        resid = np.abs(y / x - 1).max()
        check(resid < 1e-10, "eigenvector residual %.1e at k = %d" % (resid, k))
        check(x.min() >= 1.0 - 1e-12, "normalised to min 1")
        # the eigenvalue is at most g(lam) = lam^-2 + (lam^(al-2) + lam^(al-1))/3
        for lm in (1.2, 1.5, lam, 1.9, 2.0):
            lo, hi, _ = eigen(lambda c: F(c, lm, s), n)
            gl = lm ** -2 + (lm ** (AL - 2) + lm ** (AL - 1)) / 3
            check(hi <= gl + 1e-9, "eigenvalue <= g(lam) at k = %d" % k)
    # the eigenvalue is decreasing in lam, so the feasible set is an interval
    for k in (5, 6, 7, 8):
        s = levels[k][2]
        prev = None
        for lm in np.linspace(1.02, 2.0, 50):
            lo, hi, _ = eigen(lambda c: F(c, lm, s), s["N"])
            r = 0.5 * (lo + hi)
            if prev is not None:
                check(r < prev, "eigenvalue decreasing at k = %d, lam = %.2f" % (k, lm))
            prev = r
        check(prev <= 1 + 1e-9, "eigenvalue at lam = 2 is at most 1")
        print("    k = %d  eigenvalue decreasing on [1.02, 2], value at 2: %.6f" % (k, prev))


# ------------------------------------- T3 / T4  independent linear programmes

def lp_feasible(s, lam, j=0, big=1e7):
    """Feasibility of the linear programme by HiGHS.  With j > 0 the classes
    are refined by a modulo 2^j (the 2-adic product system)."""
    n, n3, q = s["N"], s["N"] // 3, 1 << j
    w = weights(s, lam)
    inv3 = pow(3, -1, q) if q > 1 else 0
    nv = n * q + n3 * q                     # c[i, r] then d[t, r]
    cv = lambda i, r: i * q + r
    dv = lambda t, r: n * q + t * q + r
    rows, cols, vals = [], [], []
    nr = 0
    r_all = np.arange(q)
    for r in range(q):
        r4 = (4 * r) % q
        rd = ((2 * r - 1) * inv3) % q if q > 1 else 0
        rv = ((4 * r - 2) * inv3) % q if q > 1 else 0
        i = np.arange(n)
        # c[i,r] - lam^-2 c[4i, 4r] - w d[tgt, r'] <= 0
        rr = nr + i
        rows += [rr, rr]
        cols += [cv(i, r), cv(s["perm4"], r4)]
        vals += [np.ones(n), -lam ** -2 * np.ones(n)]
        live = s["kind"] > 0
        rc = np.where(s["kind"] == 1, rd, rv)
        rows.append(rr[live])
        cols.append(dv(s["tgt"][live], rc[live]))
        vals.append(-w[live])
        nr += n
        # d[t,r] - c[t + d n3, r] <= 0
        t = np.arange(n3)
        for d in range(3):
            rr = nr + t
            rows += [rr, rr]
            cols += [dv(t, r), cv(t + d * n3, r)]
            vals += [np.ones(n3), -np.ones(n3)]
            nr += n3
    A = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                   shape=(nr, nv)).tocsr()
    bounds = [(1, big)] * (n * q) + [(None, big)] * (n3 * q)
    res = linprog(np.zeros(nv), A_ub=A, b_ub=np.zeros(nr), bounds=bounds, method="highs")
    return res.status == 0, (res.x[:n * q].reshape(n, q) if res.status == 0 else None)


def t3_lp(levels):
    print("T3  the same optimum from an independent LP solver (HiGHS)")
    for k in (5, 6, 7, 8):
        lam, x, s = levels[k]
        below, _ = lp_feasible(s, lam - 1e-6)
        above, _ = lp_feasible(s, lam + 1e-6)
        check(below, "LP feasible just below lambda_%d" % k)
        check(not above, "LP infeasible just above lambda_%d" % k)
        print("    k = %d  feasible at lambda - 1e-6: %s   at lambda + 1e-6: %s"
              % (k, below, above))


def t4_two_adic(levels):
    print("T4  2-adic product system (a modulo 2^j alongside a modulo 3^k)")
    for k, js in ((5, (1, 2, 3, 4)), (6, (1, 2, 3)), (7, (1, 2)), (8, (1, 2))):
        lam, x, s = levels[k]
        for j in js:
            below, sol = lp_feasible(s, lam - 1e-6, j)
            above, _ = lp_feasible(s, lam + 1e-6, j)
            check(below, "product LP feasible below, k = %d j = %d" % (k, j))
            check(not above, "product LP infeasible above, k = %d j = %d" % (k, j))
            # the projection c''_m = max_r c_{m,r} is feasible for level k
            if sol is not None:
                proj = sol.max(axis=1)
                gap = (proj - F(proj, lam - 1e-6, s)).max()
                check(gap < 1e-6, "max-projection feasible, k = %d j = %d" % (k, j))
        print("    k = %d  j in %s: optimum unchanged (within 1e-6 either side)" % (k, list(js)))


# ----------------------------------- T5  lift-consistent (min-of-sums) system

def consistent_apply(sK, lam):
    """Level K written in the N_K / 3 variables cbar(t) = min_d C(t + d 3^(K-1)).

    Along the single cycle m -> 4m the level-K value is the periodic solution of
    C(m) = lam^-2 C(4m) + w_m cbar(child(m)); the minimum over the three lifts
    is taken AFTER summing along the cycle."""
    n = sK["N"]
    order = np.empty(n, dtype=np.int64)
    i = 0
    for j in range(n):
        order[j] = i
        i = int(sK["perm4"][i])
    w = weights(sK, lam)
    a = lam ** -2
    tail = a ** (n - np.arange(n, dtype=np.float64))

    def apply(cbar):
        b = (w * cbar[sK["tgt"]])[order]
        srev = lfilter([1.0], [1.0, -a], b[::-1])      # S_j = b_j + a S_{j+1}
        S = srev[::-1]
        c0 = S[0] / (1 - a ** n)
        C = np.empty(n)
        C[order] = S + tail * c0
        return lift_min(C)

    return apply


def t5_consistent(levels):
    print("T5  lift-consistent min-of-sums constraints in level-(K-1) variables")
    for K in range(3, 10):
        sK = levels[K][2]
        lam_red, x, res = root(lambda lam: consistent_apply(sK, lam), sK["N"] // 3)
        lam_K, lam_prev = levels[K][0], levels[K - 1][0]
        check(abs(lam_red - lam_K) < 1e-10, "reduced system equals level %d" % K)
        check(lam_red > lam_prev + 1e-4, "reduced system beats level %d" % (K - 1))
        print("    %5d variables: gamma = %.7f   level %d: %.7f   level %d: %.7f"
              % (sK["N"] // 3, math.log2(lam_red), K - 1, math.log2(lam_prev),
                 K, math.log2(lam_K)))


# -------------------------------------------- T6  3x-1 and 3x+5 are conjugate

def t6_conjugate(levels):
    print("T6  3x-1 and 3x+5: the level-k system is conjugate to that of 3x+1")
    for k in (5, 6, 7, 8):
        s1 = levels[k][2]
        M = 3 ** k
        for c in (-1, 5):
            sc = build(k, c)
            # m -> c*m carries the classes of 3x+1 onto the classes of 3x+c
            img = ((c * s1["ms"]) % M - sc["r0"]) // 3
            check(np.array_equal(np.sort(img), np.arange(s1["N"])), "bijection")
            check(np.array_equal(sc["perm4"][img], img[s1["perm4"]]), "x4 conjugate")
            check(np.array_equal(sc["kind"][img], s1["kind"]), "kinds conjugate")
            n3 = s1["N"] // 3
            live = s1["kind"] > 0
            t1 = s1["tgt"][live] * 3 + s1["r0"]              # class mod 3^(k-1)
            tc = sc["tgt"][img][live] * 3 + sc["r0"]
            check(np.array_equal((c * t1) % (M // 3), tc), "children conjugate")
            lam_c, _, _ = lam_level(sc)
            check(abs(lam_c - levels[k][0]) < 1e-11, "same optimum for 3x%+d" % c)
        print("    k = %d  3x-1 and 3x+5 give gamma = %.7f, the same as 3x+1"
              % (k, math.log2(levels[k][0])))


def main():
    t0 = time.time()
    levels = {}
    t1_table(levels)
    t2_saturation(levels)
    t3_lp(levels)
    t4_two_adic(levels)
    t5_consistent(levels)
    t6_conjugate(levels)
    verdict = "KL_LEVEL_K_SATURATED" if errors == 0 else "CHECKS_FAILED"
    print("checks = %d   total_errors = %d   %.1f s" % (checks, errors, time.time() - t0))
    print("VERDICT:", verdict)
    return 0 if errors == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
