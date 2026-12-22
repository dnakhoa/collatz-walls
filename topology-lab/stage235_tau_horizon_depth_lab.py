#!/usr/bin/env python3
"""Stage 235 lab: exact tau-horizon curve and constant-depth descent closure.

CORE_AXES: x > 0 and c = 1 enter through the exact identity 2^{s_a}/3^a = (x_0/x_a) * prod(1 + 1/(3 x_i)); the sign of c decides whether a bounded orbit passes tau.
KILL_GATE_1_STAGE: Stage 235 - the tau boundary is dead as a cycle tool if it holds eventually on 3x+5 (which has nontrivial cycles) and fails on every seed of 3x-1; the depth-d ceiling is dead as a route if the closure density falls with L_0 at every fixed d.

Prior art, not claimed here: the inverse parity-vector conjugacy (Bernstein and Lagarias 1996),
the large-deviation rate 0.079319 and the 12.607 horizon heuristic (Lagarias and Weiss 1992),
densities of finite stopping time (Terras 1976, Everett 1977), stopping-time record seeds.

Python 3.9 standard library only. Run: python3 topology-lab/stage235_tau_horizon_depth_lab.py
"""

import math
import sys
import time
from fractions import Fraction
from typing import Dict, List, Tuple

L_MAX = 18
D_CAP = 8
A_TABLE = 600
FL = [(3 ** a).bit_length() - 1 for a in range(A_TABLE)]  # floor(a log2 3); tau_a <=> s_a > FL[a]

errors = 0


def check(cond: bool, label: str) -> None:
    global errors
    if not cond:
        errors += 1
        print(f"ERROR: {label}")


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


# ---------------------------------------------------------------- sweep
def sweep(l_max: int):
    """One pass over all odd seeds below 2^l_max, in increasing order.

    Per seed: sigma = first odd step with x_a < x_0, last = last a with 2^{s_a} < 3^a,
    need = least d <= D_CAP with x_0 in the depth-d closure C_d (9 means > D_CAP).
    chain = largest first-drop time along the canonical descent chain x_0 > y_1 > ... > 1.
    Stop rule (exact): tau_a fails only if x_a > x_0, so once the orbit sits on a smaller
    seed whose whole forward orbit stays below x_0 nothing later can fail.
    """
    n = 1 << l_max
    half = n >> 1
    peak = [0] * half
    need = [9] * half
    chain = [0] * half
    sig = [0] * half
    last = [0] * half
    peak[0] = 1
    need[0] = 0
    fail_min: Dict[int, int] = {}
    fl = FL
    for x0 in range(3, n, 2):
        x = x0
        s = 0
        a = 0
        pk = x0
        sg = 0
        lf = 0
        nd = 9
        ch = 0
        while True:
            y = 3 * x + 1
            k = (y & -y).bit_length() - 1
            x = y >> k
            s += k
            a += 1
            if s <= fl[a]:
                lf = a
                if a not in fail_min:
                    fail_min[a] = x0
            if x < x0:
                h = x >> 1
                if sg == 0:
                    sg = a
                    p = peak[h]
                    if p > pk:
                        pk = p
                    ch = chain[h]
                    if ch < a:
                        ch = a
                if a <= D_CAP:
                    c = need[h]
                    if c < a:
                        c = a
                    if c < nd:
                        nd = c
                if a >= D_CAP and peak[h] < x0:
                    break
            elif sg == 0 and x > pk:
                pk = x
        i = x0 >> 1
        peak[i] = pk
        need[i] = nd
        chain[i] = ch
        sig[i] = sg
        last[i] = lf
    return need, chain, sig, last, fail_min


def slow_seed(x0: int, cap: int = 400) -> Tuple[int, int, List[int]]:
    """Independent slow recomputation: (sigma, last failing a, all failing a)."""
    x = x0
    s = 0
    sg = 0
    fails = []
    for a in range(1, cap + 1):
        y = 3 * x + 1
        k = v2(y)
        x = y >> k
        s += k
        if (1 << s) < 3 ** a:
            fails.append(a)
        if sg == 0 and x < x0:
            sg = a
    return sg, (fails[-1] if fails else 0), fails


# ---------------------------------------------------------------- exact densities
def drop_density(d_max: int):
    """theta_d = 2-adic density of odd x whose affine coefficient 3^j/2^{s_j} stays > 1
    for all j <= d (no coefficient drop within d odd steps). Exact rationals.
    Also M[j] = number of such words of length j."""
    layer = {0: 1}
    theta = [Fraction(1)]
    words = [1]
    for j in range(1, d_max + 1):
        nxt: Dict[int, int] = {}
        for s, cnt in layer.items():
            for k in range(1, FL[j] - s + 1):
                nxt[s + k] = nxt.get(s + k, 0) + cnt
        layer = nxt
        theta.append(sum(Fraction(cnt, 1 << s) for s, cnt in layer.items()))
        words.append(sum(layer.values()))
    return theta, words


def alpha_exponent(d: int, words: List[int]) -> float:
    """Root alpha of sum over first-drop words w (length j <= d, shift s) of
    3^{-j(1-alpha)} 2^{-s alpha} = 1. Derived under the hypothesis that C_d is spread
    evenly over residues mod 3^j; predicts |C_d below N| ~ N^alpha."""

    def g(al: float) -> float:
        tot = 0.0
        geo = 1.0 / (1.0 - 2.0 ** (-al))
        for j in range(1, d + 1):
            tot += 3.0 ** (-j * (1 - al)) * words[j - 1] * 2.0 ** (-(FL[j] + 1) * al) * geo
        return tot - 1.0

    lo, hi = 1e-6, 1.0 - 1e-12
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def ols(xs: List[float], ys: List[float]) -> Tuple[float, float]:
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    icpt = my - slope * mx
    rss = sum((y - icpt - slope * x) ** 2 for x, y in zip(xs, ys))
    se = math.sqrt(rss / (n - 2) / sxx)
    return slope, se


def tree_counts(l_max: int, d_max: int) -> List[List[int]]:
    """T[d][L] = number of odd x < 2^L reaching 1 within d odd steps (x = 1 included)."""
    n = 1 << l_max
    level = {1}
    seen = {1}
    out = []
    for _ in range(d_max + 1):
        out.append([sum(1 for x in seen if x < (1 << L)) for L in range(l_max + 1)])
        nxt = set()
        for y in level:
            z = 2 * y
            while z < 3 * n:
                if z % 3 == 1:
                    x = (z - 1) // 3
                    if x < n and x not in seen and x > 0:
                        nxt.add(x)
                z *= 2
        seen |= nxt
        level = nxt
    return out


def descending_tree_counts(l_max: int) -> List[int]:
    """C_1 = odd x whose every odd step has valuation >= 2 down to 1, built backwards from 1.
    Returns counts below 2^L for L = 0..l_max."""
    n = 1 << l_max
    level = [1]
    allx = [1]
    while level:
        nxt = []
        for y in level:
            k = 2
            while True:
                z = (y << k) - 1
                if z // 3 >= n:
                    break
                if z % 3 == 0 and z // 3 > y:
                    nxt.append(z // 3)
                k += 1
        allx.extend(nxt)
        level = nxt
    out = [0] * (l_max + 1)
    for x in allx:
        out[x.bit_length()] += 1
    acc = 0
    res = []
    for L in range(l_max + 1):
        acc += out[L]
        res.append(acc)
    return res


# ---------------------------------------------------------------- sibling tau
def sibling_tau(q: int, c: int, l0: int, cap: int) -> Tuple[int, int, int, int, int]:
    """Odd seeds x_0 < 2^l0 coprime to c, tau_a: 2^{s_a} > q^a, a <= cap.
    Returns (seeds, periodic, periodic and failing late, not periodic and failing late,
    1 + last failing a over seeds that do not fail late). 'Late' = some a in the last quarter.
    'Periodic' = the point reached at step cap recurs within 64 further steps."""
    seeds = periodic = per_late = non_late = horizon = 0
    qa = [q ** a for a in range(cap + 1)]
    for x0 in range(1, 1 << l0, 2):
        if math.gcd(x0, abs(c)) != 1:
            continue
        seeds += 1
        x = x0
        s = 0
        lf = 0
        for a in range(1, cap + 1):
            y = q * x + c
            k = (y & -y).bit_length() - 1
            x = y >> k
            s += k
            if (1 << s) < qa[a]:
                lf = a
        z = x
        is_per = False
        for _ in range(64):
            y = q * z + c
            z = y >> v2(y)
            if z == x:
                is_per = True
                break
        late = lf > cap - cap // 4
        if is_per:
            periodic += 1
            per_late += late
        else:
            non_late += late
        if not late and lf + 1 > horizon:
            horizon = lf + 1
    return seeds, periodic, per_late, non_late, horizon


def main() -> int:
    t0 = time.time()
    print("=== EXPERIMENT 1: exact horizon curve a_min(L_0), L_0 = 4..18 ===")
    need, chain, sig, last, fail_min = sweep(L_MAX)
    t_sweep = time.time() - t0
    print(f"sweep of {1 << (L_MAX - 1)} odd seeds: {t_sweep:.3f}s")
    print("L_0 | a_first | a_stable | x*_0 (last blocker) | a_stable/L_0 | /12.607 | D*(L_0) | record seed")
    rows = {}
    for L in range(4, L_MAX + 1):
        lim = 1 << (L - 1)
        fs = {a for a, x in fail_min.items() if x < (1 << L)}
        a_stable = max(fs) + 1
        a_first = 1
        while a_first in fs:
            a_first += 1
        blocker = 2 * max(range(lim), key=lambda i: last[i]) + 1
        d_star = max(sig[:lim])
        rec = 2 * sig.index(d_star) + 1
        rows[L] = (a_first, a_stable, blocker, d_star, rec)
        print(f"{L:3d} | {a_first:7d} | {a_stable:8d} | {blocker:19d} | {a_stable / L:12.3f} | "
              f"{a_stable / L / 12.607:7.3f} | {d_star:7d} | {rec}")
    check(all(rows[L][1] >= rows[L][3] for L in rows), "a_stable >= D*")
    check(all(rows[L][1] < 12.607 * L for L in rows if L >= 6), "a_stable below 12.607 L_0 for L_0 >= 6")
    non_mono = [L for L in rows if rows[L][0] != rows[L][1]]
    print(f"a_first != a_stable at L_0 = {non_mono} (tau at one a does not give tau at all larger a)")

    # independent slow cross-check for L_0 <= 10
    slow_fail: Dict[int, int] = {}
    slow_sig = {}
    for x0 in range(3, 1 << 10, 2):
        sg, lf, fails = slow_seed(x0)
        slow_sig[x0] = sg
        check(sg == sig[x0 >> 1] and lf == last[x0 >> 1], f"slow recomputation seed {x0}")
        for a in fails:
            if a not in slow_fail:
                slow_fail[a] = x0
    for L in range(4, 11):
        fs = {a for a, x in slow_fail.items() if x < (1 << L)}
        check(max(fs) + 1 == rows[L][1], f"slow a_stable L={L}")
    print("slow recomputation L_0 <= 10: agrees on sigma, last failure and a_stable")

    print()
    print("=== EXPERIMENT 2: depth-d certificates, three tiers ===")
    theta, words = drop_density(D_CAP)
    lim = 1 << (L_MAX - 1)
    print("tier (ii) one drop within d steps: exact 2-adic density F(d) = 1 - theta_d")
    for d in range(1, D_CAP + 1):
        f_exact = 1 - theta[d]
        f_meas = sum(1 for i in range(lim) if sig[i] <= d) / lim
        print(f"  d={d}: F(d) = {f_exact} = {float(f_exact):.6f} | measured below 2^18: {f_meas:.6f}")
        check(abs(float(f_exact) - f_meas) < 2e-3, f"drop density d={d}")
    check(all(theta[d] > 0 for d in range(D_CAP + 1)), "theta_d > 0")

    print("tier (iii-a) any-drop closure (some drop of length <= d, chained down to 1): mu_d(L_0)")
    print("L_0 | " + " | ".join(f"d={d}" for d in range(1, D_CAP + 1)) + " | least d with mu_d = 1")
    mu: Dict[int, List[float]] = {}
    mc: Dict[int, List[float]] = {}
    d_list = list(range(1, D_CAP + 1)) + [12, 16, 24, 36]
    for L in range(4, L_MAX + 1):
        lm = 1 << (L - 1)
        cnt = [0] * 10
        hist: Dict[int, int] = {}
        for i in range(lm):
            cnt[need[i]] += 1
            hist[chain[i]] = hist.get(chain[i], 0) + 1
        acc = 0
        row = []
        for d in range(0, D_CAP + 1):
            acc += cnt[d]
            if d >= 1:
                row.append(acc / lm)
        mu[L] = row
        mc[L] = [sum(v for kk, v in hist.items() if kk <= d) / lm for d in d_list]
        print(f"{L:3d} | " + " | ".join(f"{v:.4f}" for v in row) + f" | {rows[L][3]}")
        full = [d for d in range(1, D_CAP + 1) if row[d - 1] == 1.0]
        check((min(full) if full else None) == (rows[L][3] if rows[L][3] <= D_CAP else None),
              f"mu_d = 1 iff d >= D* at L={L}")
        check(max(chain[:lm]) == rows[L][3], f"largest chain depth = D* at L={L}")
        check(all(row[d - 1] <= sum(1 for i in range(lm) if sig[i] <= d) / lm for d in (1, 4, 8)),
              f"mu_d <= one-drop fraction at L={L}")
    print("tier (iii-b) canonical chain closure (first drops only): mu_d(18) and decay in L_0")
    print("  fitted slope of log2 mu over L_0 = 10..18 (9 points) | predicted -(1 - alpha_d) | theta_d")
    xs = [float(L) for L in range(10, L_MAX + 1)]
    for idx, d in enumerate(d_list):
        ys = [math.log2(mc[L][idx]) for L in range(10, L_MAX + 1)]
        slope, se = ols(xs, ys)
        line = f"  d={d:2d}: mu_d(18) = {mc[L_MAX][idx]:.4f} | chain slope = {slope:+.4f} +- {se:.4f}"
        if d <= D_CAP:
            al = alpha_exponent(d, words)
            line += f" | predicted {-(1 - al):+.4f} | theta_d = {float(theta[d]):.4f}"
            check(abs(slope + (1 - al)) < 0.012, f"chain decay matches alpha_d at d={d}")
            ys2 = [math.log2(mu[L][d - 1]) for L in range(10, L_MAX + 1)]
            s2, se2 = ols(xs, ys2)
            line += f" | any-drop slope = {s2:+.4f} +- {se2:.4f}"
            check(s2 + 3 * se2 < 0, f"any-drop mu_d decreasing in L_0 at d={d}")
            check(all(mu[L + 1][d - 1] < mu[L][d - 1] for L in range(8, L_MAX)),
                  f"any-drop mu_d strictly falling for L_0 >= 8 at d={d}")
        check(slope + 3 * se < 0, f"chain mu_d decreasing in L_0 at d={d}")
        print(line)
    dt = descending_tree_counts(36)
    al1 = alpha_exponent(1, words)
    loc = [math.log2(dt[L] / dt[L - 4]) / 4 for L in range(24, 37, 4)]
    print(f"  scale check d=1 (strictly descending orbits, counted to 2^36: {dt[36]} seeds): local exponents "
          f"{[round(v, 4) for v in loc]} vs alpha_1 = {al1:.4f}")
    check(dt[L_MAX] == round(mc[L_MAX][0] * (1 << (L_MAX - 1))), "backward tree = forward chain closure at d=1")
    check(all(abs(v - al1) < 0.01 for v in loc), "alpha_1 at scale 2^36")

    print("tier (i) literal y_k generalization: odd x < 2^L_0 reaching 1 within d odd steps")
    tc = tree_counts(L_MAX, D_CAP)
    for L in (6, 10, 14, 18):
        print(f"  L_0={L}: counts d=1..8 = {[tc[d][L] for d in range(1, D_CAP + 1)]} of {1 << (L - 1)}")
    for L in range(4, L_MAX + 1):
        yk = 1 + sum(1 for k in range(2, L) if (4 ** k - 1) // 3 < (1 << L))
        check(tc[1][L] == yk, f"depth-1 tree = y_k family at L={L}")
    dens = [tc[D_CAP][L] / (1 << (L - 1)) for L in range(8, L_MAX + 1)]
    check(all(dens[i + 1] < dens[i] for i in range(len(dens) - 1)), "tree tier density falls with L_0")
    print(f"  density at d=8: {dens[0]:.4f} (L_0=8) -> {dens[-1]:.4f} (L_0=18)")

    print()
    print("=== EXPERIMENT 3: tau identity and sibling kill gate ===")
    bad = 0
    for x0 in (27, 703, 10087, 35655, 142587):
        x = x0
        s = 0
        prod = Fraction(1)
        for a in range(1, 121):
            prod *= Fraction(3 * x + 1, 3 * x)
            y = 3 * x + 1
            k = v2(y)
            x = y >> k
            s += k
            if Fraction(1 << s, 3 ** a) != prod * Fraction(x0, x):
                bad += 1
    check(bad == 0, "identity 2^s/3^a = (x_0/x_a) prod(1 + 1/(3x_i))")
    print(f"identity 2^(s_a)/3^a = (x_0/x_a) * prod(1 + 1/(3 x_i)): 600 exact checks, mismatches = {bad}")
    print("sibling gate (L_0 = 8): seeds | periodic | periodic failing late | non-periodic failing late | horizon")
    for q, c, cap in ((3, 1, 400), (3, 5, 6000), (3, -1, 400), (5, 1, 1200)):
        seeds, per, per_late, non_late, horizon = sibling_tau(q, c, 8, cap)
        print(f"  {q}x{c:+d} (a <= {cap}): {seeds} | {per} | {per_late} | {non_late} | {horizon}")
        if (q, c) in ((3, 1), (3, 5)):
            check(per == seeds and per_late == 0, f"tau eventually holds on every seed of {q}x{c:+d}")
        if (q, c) == (3, -1):
            check(per == seeds and per_late == seeds, "tau fails forever on every seed of 3x-1")
        if (q, c) == (5, 1):
            check(per_late == 0 and non_late == seeds - per, "5x+1: periodic seeds pass, the rest fail late")
    print()
    elapsed = time.time() - t0
    print(f"total_errors={errors} elapsed={elapsed:.3f}s")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
