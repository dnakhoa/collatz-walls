#!/usr/bin/env python3
"""Stage 242 -- the m-block cycle system has one linear form, not m.

CORE_AXES: positivity is automatic in this object (the rational solution of a
  shape is positive exactly when D = 2^(K+L) - 3^K > 0, test E3).  All-prime
  integrality is the whole content: the shape has one rational solution N/D
  and 3x+c has a cycle of that shape iff D divides c*N (test E1).  No
  archimedean reduction sees that divisibility.
KILL_GATE_1_STAGE: does a simultaneous reduction over the m local excursions
  give a constraint beyond the single form Lam = (K+L) log 2 - K log 3, and
  does it separate 3x+1 from 3x+29 at (41, 65), 3x-1 and 3x+5 (187, 347)?
  Killed if (a) every cycle of 3x+c is c times the rational 3x+1 point of its
  shape, so scale-free block data cannot separate them, and (b) every shape
  with D > 0 satisfies all m local constraints identically, leaving only
  0 < Lam < sum 1/x_i.

Block system.  A block is k odd steps then l even steps.  With y = x + c an
odd step is y -> 3y/2, so the block starts are x_i = 2^(k_i) u_i - c and

    3^(k_i) u_i - 2^(l_i + k_(i+1)) u_(i+1) = c (1 - 2^(l_i)),   i mod m.

Run:  python3 stage242_block_geometry_lab.py        (a few seconds)
"""
import itertools
import math
import sys
import time
from fractions import Fraction
from math import gcd

checks = 0
errors = 0


def check(ok, msg):
    global checks, errors
    checks += 1
    if not ok:
        errors += 1
        print("  FAIL:", msg)
    return ok


def step(x, c):
    return (3 * x + c) // 2 if x & 1 else x // 2


def cycles(c, bound, cap=10 ** 30, maxsteps=20000):
    """Primitive positive cycles of 3x+c with minimum below `bound`."""
    out = []
    for x0 in range(1, bound, 2):
        if gcd(x0, abs(c)) != 1:
            continue
        x, n = x0, 0
        while n < maxsteps:
            x = step(x, c)
            n += 1
            if x <= x0 or x > cap:
                break
        if x == x0:
            out.append(x0)
    return out


def blocks_of(x0, c):
    """Cycle through x0 as block starts and (k_i, l_i).  None for an all-odd cycle."""
    orb = [x0]
    while True:
        x = step(orb[-1], c)
        if x == x0:
            break
        orb.append(x)
    n = len(orb)
    starts = [i for i in range(n) if orb[i] & 1 and not orb[i - 1] & 1]
    if not starts:
        return None
    rot = orb[starts[0]:] + orb[:starts[0]]
    xs, ks, ls, i = [], [], [], 0
    while i < n:
        xs.append(rot[i])
        k = 0
        while i < n and rot[i] & 1:
            k += 1
            i += 1
        l = 0
        while i < n and not rot[i] & 1:
            l += 1
            i += 1
        ks.append(k)
        ls.append(l)
    return xs, ks, ls


def solve_shape(ks, ls):
    """The unique rational solution for c = 1.  Returns (u, x, D)."""
    m = len(ks)
    K, L = sum(ks), sum(ls)
    D = 2 ** (K + L) - 3 ** K
    A, B = Fraction(1), Fraction(0)          # u_i = A u_1 + B
    for i in range(m):
        den = 2 ** (ls[i] + ks[(i + 1) % m])
        A, B = A * 3 ** ks[i] / den, (B * 3 ** ks[i] - (1 - 2 ** ls[i])) / den
    u = [B / (1 - A)]
    for i in range(m - 1):
        den = 2 ** (ls[i] + ks[i + 1])
        u.append((u[-1] * 3 ** ks[i] - (1 - 2 ** ls[i])) / den)
    x = [2 ** ks[i] * u[i] - 1 for i in range(m)]
    return u, x, D


# ---------------------------------------------- E1  cycles are scaled points

def e1_scaling():
    print("E1  every cycle of 3x+c is c times the rational 3x+1 point of its shape")
    plan = [(1, 2000), (-1, 2000), (5, 2000), (7, 2000), (11, 2000), (13, 2000),
            (-5, 2000), (-7, 2000), (17, 4000), (23, 2000), (29, 8000),
            (-17, 4000), (-11, 2000), (47, 2000)]
    table, total = [], 0
    for c, bound in plan:
        for x0 in cycles(c, bound):
            b = blocks_of(x0, c)
            if b is None:
                continue
            xs, ks, ls = b
            u, x, D = solve_shape(ks, ls)
            m, K, L = len(ks), sum(ks), sum(ls)
            total += 1
            check(all(c * x[i] == xs[i] for i in range(m)), "x = c * x1 for %d (c=%d)" % (x0, c))
            dens = set(xi.denominator for xi in x)
            check(dens == {abs(c)}, "denominator of the 3x+1 point is |c| (c=%d, x0=%d)" % (c, x0))
            check((D > 0) == (c > 0), "sign of D is the sign of c")
            check(all((c * D * x[i]) % D == 0 for i in range(m)), "D divides c N")
            # m equations, one unknown line: the cyclic matrix has determinant 3^K - 2^(K+L)
            check(2 ** (K + L) - 3 ** K == D and D != 0, "determinant")
            table.append((c, x0, m, K, K + L, min(x)))
    print("    %d primitive cycles, c in %s" % (total, sorted(set(t[0] for t in table))))
    for c, x0, m, K, n, xm in table:
        if (c, x0) in ((5, 187), (5, 347), (29, 3811), (29, 7055), (-1, 5), (-1, 17), (1, 1)):
            print("    3x%+d  min %5d  m = %2d  (K, K+L) = (%2d, %2d)  3x+1 point min = %s"
                  % (c, x0, m, K, n, xm))
    return table


# --------------------------------------- E2  the local forms carry one sum

def e2_local_forms(table):
    print("E2  local forms: exact product identity, and bounds from one sum")
    worst = 0.0
    for c, x0, m, K, n, _ in table:
        xs, ks, ls = blocks_of(x0, c)
        u, x, D = solve_shape(ks, ls)
        prod = Fraction(1)
        lam_sum = 0.0
        for i in range(m):
            j = (i + 1) % m
            ratio = (3 ** ks[i] * u[i]) / (2 ** (ls[i] + ks[j]) * u[j])
            t = (1 - Fraction(1, 2 ** ls[i])) / (x[j] + 1)
            check(ratio == 1 - t, "local identity")
            prod *= ratio
            lam_i = -math.log1p(-float(t))
            lam_sum += lam_i
            if c > 0:
                check(float(t) <= lam_i < 1 / float(x[j]), "0 < t_i <= Lam_i < 1/x_i")
        check(prod == Fraction(3 ** K, 2 ** n), "product of local ratios is 3^K / 2^(K+L)")
        lam = n * math.log(2) - K * math.log(3)
        worst = max(worst, abs(lam_sum - lam) / abs(lam))
        check(abs(lam_sum - lam) < 1e-9 * abs(lam), "sum of local forms is Lam")
        if c > 0:
            check(float(min(x)) < m / lam, "x_min < m / Lam")
    print("    sum of the m local forms equals Lam (worst relative error %.1e)" % worst)
    # the test pair: same shape data, one is a cycle and one is not
    for x0 in (3811, 7055):
        xs, ks, ls = blocks_of(x0, 29)
        u, x, D = solve_shape(ks, ls)
        lam = 65 * math.log(2) - 41 * math.log(3)
        r29 = [Fraction(xs[(i + 1) % len(xs)], xs[i]) for i in range(len(xs))]
        r1 = [x[(i + 1) % len(x)] / x[i] for i in range(len(x))]
        check(r29 == r1, "block ratios of 3x+29 cycle equal those of the 3x+1 point")
        check(D % 29 == 0 and all(xi.denominator == 29 for xi in x), "only 29 | D separates")
        print("    3x+29 at %d: m = %d, Lam = %.6f, m/Lam = %.0f, 3x+1 point min = %s "
              "(%.1f), block ratios identical" % (x0, len(ks), lam, len(ks) / lam,
                                                  min(x), float(min(x))))


# ------------------------------- E3  no shape is excluded by local constraints

def compositions(total, parts):
    for cut in itertools.combinations(range(1, total), parts - 1):
        prev, out = 0, []
        for v in cut + (total,):
            out.append(v - prev)
            prev = v
        yield out


def e3_all_shapes():
    print("E3  every shape with D != 0: sign of the solution is the sign of D")
    n_pos = n_neg = 0
    for K in range(1, 9):
        for L in range(1, 9):
            D = 2 ** (K + L) - 3 ** K
            for m in range(1, min(K, L, 4) + 1):
                for ks in compositions(K, m):
                    for ls in compositions(L, m):
                        u, x, D2 = solve_shape(ks, ls)
                        if D > 0:
                            n_pos += 1
                            check(all(v > 0 for v in u) and all(v > 0 for v in x),
                                  "D > 0 gives a positive solution")
                            for i in range(m):
                                j = (i + 1) % m
                                t = (1 - Fraction(1, 2 ** ls[i])) / (x[j] + 1)
                                check(0 < t < 1, "local constraint holds identically")
                        else:
                            n_neg += 1
                            check(all(v < 0 for v in u), "D < 0 gives a negative solution")
    print("    %d shapes with D > 0, all positive, every local constraint satisfied" % n_pos)
    print("    %d shapes with D < 0, all negative (the 3x-1 side)" % n_neg)


def main():
    t0 = time.time()
    table = e1_scaling()
    e2_local_forms(table)
    e3_all_shapes()
    verdict = "BLOCK_SYSTEM_ONE_LINEAR_FORM" if errors == 0 else "CHECKS_FAILED"
    print("checks = %d   total_errors = %d   %.1f s" % (checks, errors, time.time() - t0))
    print("VERDICT:", verdict)
    return 0 if errors == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
