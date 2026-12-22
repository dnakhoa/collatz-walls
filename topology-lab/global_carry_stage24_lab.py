#!/usr/bin/env python3
"""
Stage 24 lab: second round on the Global Carry.

    python3 topology-lab/global_carry_stage24_lab.py

Experiments (every claim in GLOBAL_CARRY_STAGE24.md that can be checked by
machine is asserted here):

  1. Core certificate: the incremental program core_incr_cert.c agrees with
     the Stage 23 histogram cell for cell at weights <= 10, satisfies the
     identity |Core(w+1)| = sum over Core(w) of (sigma_c - bits), agrees with
     a brute-force enumeration of the ballot sets S_K (K <= 22), and its
     witnesses are re-traced in Python.
  2. Prefix lemma: for orbit points x_i != x_j the common prefix of their
     parity sequences has length exactly v_2(x_i - x_j). Checked for positive
     and negative integers and for rationals with denominators 5 and 7.
  3. Complexity >= hitting time, on an orbit that actually grows (5x+1 from 7).
  4. Sparse returns: the counting inequality behind Theorem E.
  5. Integers against Haar measure near the bit length: z-scores of
     N(B, B+j) for all B <= 36, from survival_hist_36.txt.
  6. Coefficient stopping time: the threshold n*(t) above which
     sigma = sigma_c is forced, for t <= 30000 and at the convergents of
     log2(3), and the Rhin-type lower bound on t log 2 - a log 3.

Runs in well under a minute.
"""
import math
import os
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
LOG2_3 = math.log2(3.0)
THETA = math.log(2.0) / math.log(3.0)


def H2(p):
    return -p * math.log2(p) - (1 - p) * math.log2(1 - p)


ETA = 1.0 - H2(THETA)

EXACT = {1: 1, 2: 1, 3: 2, 4: 5, 5: 103, 6: 1786, 7: 31207, 8: 585311, 9: 11713071,
         10: 246588062, 11: 5416545520}
SIGMA = {1: 2, 2: 4, 3: 7, 4: 59, 5: 137, 6: 214, 7: 365, 8: 552, 9: 634, 10: 818}


def T(x):
    return x // 2 if x % 2 == 0 else (3 * x + 1) // 2


def sigma_c(x0, limit=100000):
    """Least t >= 1 with 3^a < 2^t; also returns T^t(x0)."""
    x, p3, p2 = x0, 1, 1
    for t in range(1, limit + 1):
        if x & 1:
            x = (3 * x + 1) >> 1
            p3 *= 3
        else:
            x >>= 1
        p2 <<= 1
        if p3 < p2:
            return t, x
    raise RuntimeError("no coefficient stopping time below limit")


def banner(s):
    print("\n" + "=" * 78)
    print(s)
    print("=" * 78)


# ---------------------------------------------------------------------------
# Experiment 1: the Core certificate
# ---------------------------------------------------------------------------
def ballot_by_weight(kmax):
    """by[K][w] = number of r in S_K with Hamming weight w (r as integer < 2^K)."""
    # state: residue r, x = T^K(r), a = odd steps, weight
    level = [(1, 2, 1)]            # K = 1: r = 1, T(1) = 2, a = 1
    by = {1: {1: 1}}
    p3 = {0: 1}
    for K in range(1, kmax):
        nxt = []
        for r, x, a in level:
            if a not in p3:
                p3[a] = 3 ** a
            for top in (0, 1):
                y = x + top * p3[a]
                r2 = r + (top << K)
                if y & 1:
                    y2, a2 = (3 * y + 1) >> 1, a + 1
                else:
                    y2, a2 = y >> 1, a
                if 3 ** a2 > 1 << (K + 1):
                    nxt.append((r2, y2, a2))
        level = nxt
        d = {}
        for r, _, _ in level:
            w = bin(r).count("1")
            d[w] = d.get(w, 0) + 1
        by[K + 1] = d
    return by


def exp1():
    banner("Experiment 1: independent Core certificate (core_incr_cert.c)")
    path = os.path.join(HERE, "core11_cert.txt")
    if not os.path.exists(path):
        print("  core11_cert.txt not found - skipped")
        return
    hist, stat = {}, {}
    for line in open(path):
        p = line.split()
        if not p:
            continue
        if p[0] == "H":
            hist[(int(p[1]), int(p[2]))] = int(p[3])
        elif p[0] == "S":
            w = int(p[1])
            stat[w] = dict(count=int(p[2]), maxsig=int(p[3]), sigsum=int(p[4]),
                           mism=int(p[5]), wit=[int(b) for b in p[6:]])
    wmax = max(w for w in stat if stat[w]["maxsig"] > 0)
    print(f"  weights certified in this file: 1 .. {wmax}")

    # (a) against the Stage 23 histogram
    old = {}
    for line in open(os.path.join(HERE, "core10_hist.txt")):
        p = line.split()
        if len(p) == 3 and p[0].isdigit():
            old[(int(p[0]), int(p[1]))] = int(p[2])
    new10 = {k: v for k, v in hist.items() if k[0] <= 10}
    bad = [k for k in set(old) | set(new10) if old.get(k) != new10.get(k)]
    print(f"  (a) cells compared with core10_hist.txt: {len(old)}, disagreements: {len(bad)}")
    assert not bad

    # (b) counts, maxima, mismatches
    print("  (b)  w        |Core(w)|   Sigma(w)   mean sigma_c   mismatches")
    for w in range(1, wmax + 2):
        s = stat[w]
        total = sum(v for (ww, _), v in hist.items() if ww == w)
        assert total == s["count"]
        if w in EXACT:
            assert s["count"] == EXACT[w], (w, s["count"])
        if w <= wmax:
            if w in SIGMA:
                assert s["maxsig"] == SIGMA[w], (w, s["maxsig"])
            assert s["mism"] == (1 if w == 1 else 0)      # n = 1 is the trivial cycle
            print(f"      {w:2d} {s['count']:16d}   {s['maxsig']:6d}   "
                  f"{s['sigsum'] / s['count']:12.3f}   {s['mism']:6d}")
        else:
            print(f"      {w:2d} {s['count']:16d}   (count only: children of weight {wmax})")

    # (c) |Core(w+1)| = sum_{R in Core(w)} (sigma_c(R) - bits(R))
    for w in range(1, wmax + 1):
        bits_sum = sum((K + 1) * v for (ww, K), v in hist.items() if ww == w)
        assert stat[w + 1]["count"] == stat[w]["sigsum"] - bits_sum, w
    print(f"  (c) identity |Core(w+1)| = sum(sigma_c - bits) holds for w = 1 .. {wmax}")

    # (d) brute force on the ballot side: #Core(w) with top bit K = #{r in S_K : wt(r) = w-1}
    KMAX = 22
    by = ballot_by_weight(KMAX)
    cells = 0
    for K in range(1, KMAX + 1):
        for w in range(2, wmax + 2):
            assert hist.get((w, K), 0) == by[K].get(w - 1, 0), (w, K)
            cells += 1
    print(f"  (d) brute-force ballot enumeration, K <= {KMAX}: {cells} cells, 0 disagreements")

    # (e) witnesses re-traced
    for w in range(2, wmax + 1):
        R = sum(1 << b for b in stat[w]["wit"])
        t, x = sigma_c(R)
        assert t == stat[w]["maxsig"] and x < R, w
    w = wmax
    print(f"  (e) witnesses re-traced in Python for w = 2 .. {wmax}; "
          f"Sigma({w}) = {stat[w]['maxsig']} at bits {stat[w]['wit']}")
    for w in range(max(2, wmax - 4), wmax + 1):
        print(f"      growth |Core({w+1})| / |Core({w})| = "
              f"{stat[w+1]['count'] / stat[w]['count']:.3f}")
    return stat


# ---------------------------------------------------------------------------
# Experiment 2: prefix lemma
# ---------------------------------------------------------------------------
def orbit_d(p, d, steps):
    """Orbit of the rational p/d (d odd) under T, as numerators."""
    out = [p]
    for _ in range(steps):
        p = p // 2 if p % 2 == 0 else (3 * p + d) // 2
        out.append(p)
    return out


def v2(m):
    return (m & -m).bit_length() - 1


def exp2():
    banner("Experiment 2: prefix lemma  lcp(sigma^i v, sigma^j v) = v_2(x_i - x_j)")
    checks = 0
    HEAD, TAIL = 24, 80
    for d, rng in ((1, range(-600, 601)), (5, range(-300, 301)), (7, range(-300, 301))):
        for p in rng:
            if p == 0 or math.gcd(abs(p), d) != 1:
                continue
            orb = orbit_d(p, d, HEAD + TAIL)
            par = [q & 1 for q in orb]
            for i in range(HEAD):
                for j in range(i + 1, HEAD):
                    if orb[i] == orb[j]:
                        continue
                    lcp = 0
                    while lcp < TAIL and par[i + lcp] == par[j + lcp]:
                        lcp += 1
                    val = v2(orb[i] - orb[j])
                    assert lcp == min(val, TAIL), (p, d, i, j)
                    checks += 1
    print(f"  pairs checked: {checks}, violations: 0")


# ---------------------------------------------------------------------------
# Experiment 3: complexity >= hitting time on a growing orbit
# ---------------------------------------------------------------------------
def exp3():
    banner("Experiment 3: complexity >= hitting time (5x+1 orbit of 7, 4000 steps)")
    x, orb = 7, []
    N = 4000
    for _ in range(N):
        orb.append(x)
        x = x // 2 if x % 2 == 0 else (5 * x + 1) // 2
    assert len(set(orb)) == N
    par = "".join(str(q & 1) for q in orb)
    print("      n    tau_n   distinct n-factors among the first tau_n positions")
    for n in (8, 16, 32, 64, 128, 256, 512):
        tau = next(t for t, q in enumerate(orb) if q > (1 << n))
        if tau + n > N:
            break
        facs = {par[i:i + n] for i in range(tau)}
        assert len(facs) == tau
        print(f"    {n:4d}   {tau:6d}   {len(facs):6d}")
    print("  all factors starting before tau_n are distinct, so p(n) >= tau_n")

    # the linear bound for 3x+1: tau_n > log_{3/2}(2) (n - log2(x+1))
    worst = 0.0
    for x0 in range(1, 20001, 2):
        x, t = x0, 0
        target = 1
        top = x0
        for t in range(1, 400):
            x = T(x)
            if x > top:
                # first time the orbit exceeds each new power of two
                n = x.bit_length() - 1
                bound = (n - math.log2(x0 + 1)) / (LOG2_3 - 1)
                assert t > bound - 1e-9, (x0, t, n)
                worst = max(worst, bound / t)
                top = x
            if x == 1:
                break
    print(f"  3x+1, odd x < 20000: tau_n > log_(3/2)(2) (n - log2(x+1)) always; "
          f"largest bound/tau observed {worst:.4f}")


# ---------------------------------------------------------------------------
# Experiment 4: counting inequality behind Theorem E
# ---------------------------------------------------------------------------
def count_above(L, M):
    """Number of v in {0,1}^L with 3^{a_u} M > 2^u for all 1 <= u <= L."""
    cur = {0: 1}
    for u in range(1, L + 1):
        nxt = {}
        for a, c in cur.items():
            for b in (0, 1):
                a2 = a + b
                if 3 ** a2 * M > 1 << u:
                    nxt[a2] = nxt.get(a2, 0) + c
        cur = nxt
    return sum(cur.values())


def exp4():
    banner("Experiment 4: counting inequality  W(L, M) <= |S_{L+r}| <= 2^((1-eta)(L+r))")
    print(f"  eta = {ETA:.8f}")
    print("      M    r      L        W(L,M)      |S_(L+r)|   2^((1-eta)(L+r))")
    for M in (1, 2, 5, 16, 100):
        r = 0
        while 3 ** r < M * 2 ** r:
            r += 1
        for L in (20, 40, 80):
            W = count_above(L, M)
            S = count_above(L + r, 1)
            cap = 2.0 ** ((1 - ETA) * (L + r))
            assert W <= S <= cap
            print(f"    {M:3d}  {r:3d}   {L:4d}  {W:14.6e} {S:14.6e} {cap:14.6e}")
    # crude exponent in Corollary E2
    lam = math.log(3) / math.log(1.5)
    print(f"  Theorem E: #{{t <= s : rho_t <= M}} <= (4 M^{lam:.4f} (n + s/2))^{1 - ETA:.5f}")
    print(f"  o(s) as long as M <= s^kappa with kappa < eta / ((1-eta) {lam:.4f}) = "
          f"{ETA / ((1 - ETA) * lam):.5f}")


# ---------------------------------------------------------------------------
# Experiment 5: integers against Haar near the bit length
# ---------------------------------------------------------------------------
def ballot_by_a(B):
    """cnt[a] = number of ballot vectors of length B with a ones."""
    cur = {0: 1}
    for u in range(1, B + 1):
        nxt = {}
        for a, c in cur.items():
            for b in (0, 1):
                if 3 ** (a + b) > 1 << u:
                    nxt[a + b] = nxt.get(a + b, 0) + c
        cur = nxt
    return cur


def suffix_count(B, a, j):
    """Number of j-step continuations of a ballot vector (length B, a ones) that stay ballot."""
    cur = {a: 1}
    for u in range(B + 1, B + j + 1):
        nxt = {}
        for aa, c in cur.items():
            for b in (0, 1):
                if 3 ** (aa + b) > 1 << u:
                    nxt[aa + b] = nxt.get(aa + b, 0) + c
        cur = nxt
    return sum(cur.values())


def exp5():
    banner("Experiment 5: N(B, B+j) against Haar, all odd n < 2^B, B <= 36")
    path = os.path.join(HERE, "survival_hist_36.txt")
    if not os.path.exists(path):
        print("  survival_hist_36.txt not found - skipped")
        return
    rows = {}
    for line in open(path):
        p = line.split()
        if len(p) == 3 and p[0].isdigit():
            rows.setdefault(int(p[0]), []).append((int(p[1]), int(p[2])))
    BMAX = max(rows)
    # Model: each v in S_B keeps a fraction delta(v) of its 2^j continuations; the integer
    # n(v) < 2^B realises one of them. If that one were uniform, N(B, B+j) would be a sum of
    # independent Bernoulli(delta) variables: mean = |S_{B+j}| / 2^j, variance = sum delta(1-delta).
    zs, exact_cells, table = [], 0, {}
    for B in range(16, BMAX + 1):
        cnt = ballot_by_a(B)
        for j in range(1, 9):
            Tt = B + j
            N = sum(c for b in range(1, B + 1) for s, c in rows.get(b, []) if s > Tt)
            mean = var = 0.0
            for a, c in cnt.items():
                d = suffix_count(B, a, j) / 2 ** j
                mean += c * d
                var += c * d * (1 - d)
            if var == 0:
                assert N == mean, (B, j)      # nobody can die in this window: exact
                exact_cells += 1
                table[(B, j)] = None
                continue
            z = (N - mean) / math.sqrt(var)
            zs.append(z)
            table[(B, j)] = z
    print("      j      B=24        B=30        B=36     (z = (N - mean) / sd under the coin model)")
    for j in range(1, 9):
        cells = ["   exact  " if table[(B, j)] is None else f"{table[(B, j)]:+9.3f} " for B in (24, 30, 36)]
        print(f"    {j:3d}   {cells[0]}  {cells[1]}  {cells[2]}")
    mean = sum(zs) / len(zs)
    rms = math.sqrt(sum(z * z for z in zs) / len(zs))
    print(f"  {len(zs)} cells with positive variance (B = 16..{BMAX}, j = 1..8): mean z = {mean:+.3f}, "
          f"rms z = {rms:.3f}, max |z| = {max(abs(z) for z in zs):.3f};  {exact_cells} cells exact")
    assert 0.4 < rms < 2.5
    long_z = []
    for B in range(16, BMAX + 1):
        cnt = ballot_by_a(B)
        for j in (16, 32):
            N = sum(c for b in range(1, B + 1) for s, c in rows.get(b, []) if s > B + j)
            m = v = 0.0
            for a, c in cnt.items():
                d = suffix_count(B, a, j) / 2 ** j
                m += c * d
                v += c * d * (1 - d)
            long_z.append((N - m) / math.sqrt(v))
    rms_long = math.sqrt(sum(z * z for z in long_z) / len(long_z))
    print(f"  windows j = 16 and 32: rms z = {rms_long:.3f}, max |z| = {max(abs(z) for z in long_z):.3f}")
    assert rms_long < 3.0
    print("  deviations stay within a small multiple of the coin model's standard deviation and")
    print("  have no consistent sign: no bias to exploit, and no exact identity beyond the cells")
    print("  where nobody can die")


# ---------------------------------------------------------------------------
# Experiment 6: coefficient stopping time threshold
# ---------------------------------------------------------------------------
def exp6():
    banner("Experiment 6: sigma = sigma_c is forced for n >= n*(t)")
    # exhaustive, t <= TMAX, exact integers
    TMAX = 30000
    p3, a = 1, 0
    best = []
    run_max = 0.0
    worst_rhin = float("inf")
    ok_linear = True
    for t in range(1, TMAX + 1):
        p2 = 1 << t
        while p3 * 3 < p2:
            p3 *= 3
            a += 1
        if a == 0:
            continue
        # a = largest exponent with 3^a < 2^t ; n*(t) = (a/2) / (2^t/3^a - 1)
        diff = p2 - p3
        nstar_log2 = math.log2(a / 2) + (p3.bit_length() - diff.bit_length()) \
            + math.log2((p3 >> max(0, p3.bit_length() - 60)) / 2 ** min(60, p3.bit_length())) \
            - math.log2((diff >> max(0, diff.bit_length() - 60)) / 2 ** min(60, diff.bit_length()))
        # Lambda = t log 2 - a log 3 = log(1 + diff/p3)
        lam_log = math.log(diff >> max(0, diff.bit_length() - 60)) + max(0, diff.bit_length() - 60) * math.log(2) \
            - (math.log(p3 >> max(0, p3.bit_length() - 60)) + max(0, p3.bit_length() - 60) * math.log(2))
        lam = math.log1p(math.exp(lam_log)) if lam_log < 30 else lam_log
        rhin = -13.3 * math.log(t)
        worst_rhin = min(worst_rhin, math.log(lam) - rhin)
        if nstar_log2 > run_max:
            run_max = nstar_log2
            best.append((t, a, nstar_log2))
        if t >= 7100 and nstar_log2 >= t / 100:
            ok_linear = False
    print("  record values of n*(t), t <= 30000   (sigma_c(n) = t and n >= n*(t) force sigma(n) = t)")
    print("        t        a    log2 n*(t)")
    for t, a_, v in best:
        print(f"    {t:6d}   {a_:6d}   {v:9.3f}")
    assert run_max < 71
    assert ok_linear
    assert worst_rhin > 0
    print(f"  max over t <= {TMAX}: log2 n*(t) = {run_max:.3f} < 71 (verified range of the conjecture)")
    print(f"  n*(t) < 2^(t/100) for every 7100 <= t <= {TMAX}")
    print(f"  Rhin-type bound  t log 2 - a log 3 >= t^(-13.3)  holds for all t <= {TMAX}"
          f" (smallest log-margin {worst_rhin:.2f})")

    # convergents of log2(3), high precision
    getcontext().prec = 120
    L = Decimal(3).ln() / Decimal(2).ln()
    x = L
    h0, h1, k0, k1 = 0, 1, 1, 0
    print("  convergents t/a of log2(3) with 2^t > 3^a:")
    print("               t              a    log2 n*(t)")
    first_big = None
    for _ in range(40):
        q = int(x)
        h0, h1 = h1, q * h1 + h0
        k0, k1 = k1, q * k1 + k0
        t, a_ = h1, k1
        delta = Decimal(t) - Decimal(a_) * L
        if delta > 0 and a_ > 1:
            lam = delta * Decimal(2).ln()
            nstar = (Decimal(a_) / 2) / (lam.exp() - 1)
            l2 = float(nstar.ln() / Decimal(2).ln())
            if t <= 10 ** 13:
                print(f"    {t:14d} {a_:14d}   {l2:9.3f}")
            if l2 >= 71 and first_big is None:
                first_big = t
        frac = x - q
        if frac == 0 or t > 10 ** 30:
            break
        x = 1 / frac
    print(f"  first convergent with n*(t) >= 2^71: t = {first_big}")
    assert first_big is not None and first_big > 10 ** 6
    print("  with the Rhin-type bound, n*(t) < t^14.3 / 2 for all t, so "
          "sigma_c(n) <= (2n)^(1/14.3) forces sigma(n) = sigma_c(n)")


def main():
    t0 = time.time()
    exp1()
    exp2()
    exp3()
    exp4()
    exp5()
    exp6()
    print(f"\nAll assertions passed in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    sys.exit(main())
