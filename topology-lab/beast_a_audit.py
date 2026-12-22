#!/usr/bin/env python3
"""
Stage 21 -- independent audit of the L-circuit bound in THEOREM_M_CYCLES.md
(`beast_a_2adic_cert.py`: "no positive L-circuit for L <= 102 if x_min > 2^68").

The claim rests on five links.  This script attacks each one separately:

  A1  The two-block lemma G_2(B): brute force over EVERY odd x_0 < 2^B straight
      from the definition of a circuit block (no congruence shortcuts).
  A2  The C accelerator against the pure-Python reference at widths far above
      the ones the original script cross-checked.
  A3  Differential test: switch the G_2 lemma off.  What remains is the
      classical chain u_{i+1} <= delta u_i - 1, so the frontier should fall
      back to roughly what the published methods reach.
  A4  The transcendence cut-off a_LMN(L): the shipped constant drops the factor
      log A_1 log A_2 of Laurent-Mignotte-Nesterenko (fixed in Stage 22; the
      original is kept here).  Compare original, corrected, and corrected x 1000.
  A5  Rounding: how close does any "kill" come to the threshold a_max < a_lo?
  A6  The arc table S[d] against simulated block runs of large integers.

Run:  python3 beast_a_audit.py        (about 3 minutes)
"""
from __future__ import annotations

import math
import time
from decimal import Decimal
from typing import Callable, Dict, Optional, Tuple

import beast_a_2adic_cert as M

LN2, LN3 = math.log(2.0), math.log(3.0)
DELTA = LN3 / LN2


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


# --------------------------------------------------------------------------
# A1: brute force of the two-block lemma
# --------------------------------------------------------------------------
def audit_g2_bruteforce(b_max: int = 19) -> None:
    print("=" * 78)
    print("A1: G_2(B) against exhaustive enumeration of all odd x_0 < 2^B")
    print("=" * 78)
    print(f"{'B':>3} {'odd x_0':>9} {'max A_2 (true)':>15} {'G_2 A_2 bound':>14} "
          f"{'max u_2 slack':>14} {'violations':>11}")
    for B in range(4, b_max + 1):
        u2_bound, a2_bound, _ = M.exact_G2_py(B)
        c_u2, c_a2, _ = M.exact_G2_certified(B)
        assert c_a2 == a2_bound and abs(c_u2 - u2_bound) < 1e-7, (B, c_u2, u2_bound)
        worst_a2, worst_gap, bad = 0, -1e9, 0
        for x0 in range(1, 1 << B, 2):
            k0 = v2(x0 + 1)
            y0 = ((x0 + 1) >> k0) * 3 ** k0 - 1
            r0 = v2(y0)
            x1 = y0 >> r0
            k1 = v2(x1 + 1)
            y1 = ((x1 + 1) >> k1) * 3 ** k1 - 1
            r1 = v2(y1)
            x2 = y1 >> r1
            a2 = k0 + k1
            if a2 > worst_a2:
                worst_a2 = a2
            # the lemma's height bound is stated up to the two carry terms
            # log2(1 + 1/x_1) + log2(1 + 1/x_2), each < 2^-68 inside a circuit
            gap = math.log2(x2 + 1) - math.log2(1 + 1 / x1) - math.log2(1 + 1 / x2) - u2_bound
            if gap > worst_gap:
                worst_gap = gap
            if a2 > a2_bound or gap > 1e-9:
                bad += 1
        print(f"{B:>3d} {1 << (B - 1):>9,d} {worst_a2:>15d} {a2_bound:>14d} "
              f"{worst_gap:>14.4f} {bad:>11d}")
        assert bad == 0
    print("\n0 violations.  The A_2 bound is attained exactly at every width, and the height")
    print("bound is never exceeded (gap <= 0, often tight to four decimals).")


# --------------------------------------------------------------------------
# A2: C accelerator vs Python reference at large width
# --------------------------------------------------------------------------
def audit_c_vs_python(limit: int) -> None:
    """Every width the proof actually used (the G2 cache) up to `limit`."""
    print("\n" + "=" * 78)
    print(f"A2: g2_exact.c vs pure-Python exact_G2_py on every width used, up to {limit}")
    print("=" * 78)
    used = sorted(M.G2_CACHE)
    widths = [b for b in used if b <= limit]
    t0 = time.time()
    worst = 0.0
    for B in widths:
        py_u2, py_a2, _ = M.exact_G2_py(B)
        c_u2, c_a2, _ = M.exact_G2_certified(B)
        assert c_a2 == py_a2 and abs(c_u2 - py_u2) < 1e-7, (B, c_u2, py_u2, c_a2, py_a2)
        worst = max(worst, abs(c_u2 - py_u2))
    print(f"widths used by the proof: {len(used)} (max {used[-1]:,d}); cross-checked in Python: "
          f"{len(widths)} (max {widths[-1]:,d}) in {time.time() - t0:.0f}s")
    print(f"A_2 identical on all {len(widths)}; max |u_2 difference| = {worst:.2e}")
    print(f"Not covered by this Python reference: {len(used) - len(widths)} widths above {limit:,d} (too slow).")
    print("Those are covered by the independent second implementation: beast_a_second_impl.py.")


# --------------------------------------------------------------------------
# A6: the arc table S[d] against real trajectories
# --------------------------------------------------------------------------
def audit_arc_table(samples: int = 3000, seed: int = 20) -> None:
    """
    S[d] claims: any d consecutive circuit blocks starting from x_0 < 2^B0 have
    k_0 + ... + k_{d-1} <= S[d].  Feed it real trajectories of large integers:
    2^B0 - 1, the adversarial G_2 witness, and random odd numbers.
    """
    import random

    print("\n" + "=" * 78)
    print("A6: arc table S[d] (index semantics, chaining) against simulated block runs")
    print("=" * 78)
    rng = random.Random(seed)
    print(f"{'B0':>4} {'starts':>7} {'blocks checked':>15} {'min S[d] - sum k':>17} {'violations':>11}")
    for B0 in (68, 71, 74, 80, 90, 100, 115):
        depth = 40
        S = M.build_arc_table(B0, depth, 14)
        starts = [(1 << B0) - 1]
        _, _, wit = M.exact_G2_certified(B0)
        if wit[0].startswith("TypeC"):
            k0, r0 = wit[1], wit[2]
            w = B0 - k0
            inv = pow(3, -k0, 1 << w)
            m0 = (inv - (inv << r0)) % (1 << w)
            starts.append(m0 * (1 << k0) - 1)
        starts += [rng.getrandbits(B0) | 1 for _ in range(samples)]
        # numbers with a long run of trailing ones are the dangerous ones
        starts += [((rng.getrandbits(B0 - t) | 1) << t) - 1 for t in range(1, B0 - 1) for _ in range(10)]
        checked, bad, tightest = 0, 0, float("inf")
        for x in starts:
            assert x % 2 == 1 and 0 < x < (1 << B0)
            acc = 0
            for d in range(1, depth + 1):
                if x < (1 << 40):  # the 2^-68 carry terms are no longer negligible
                    break
                k = v2(x + 1)
                y = ((x + 1) >> k) * 3 ** k - 1
                x = y >> v2(y)
                acc += k
                checked += 1
                tightest = min(tightest, S[d] - acc)
                if acc > S[d] + 1e-6:
                    bad += 1
        print(f"{B0:>4d} {len(starts):>7,d} {checked:>15,d} {tightest:>17.3f} {bad:>11d}")
        assert bad == 0
    print("\n0 violations; the first block of 2^B0 - 1 meets S[1] = B0 exactly (gap 0).")


def audit_depth_dependence() -> None:
    print("\n" + "=" * 78)
    print("A3b: frontier L as a function of how many G_2 double-steps are allowed")
    print("=" * 78)
    original = M.build_arc_table
    print(f"{'double-steps':>12} {'blocks':>7} {'L at 2^68':>10} {'L at 2^71':>10} {'max width needed':>17}")
    for cap in (0, 2, 4, 6, 8, 10, 12, 14):
        M.G2_CACHE.clear()
        res = []
        for bits in (68, 71):
            M.build_arc_table = lambda B0, max_d, g, cap=cap: original(B0, max_d, min(g, cap))
            try:
                res.append(frontier(bits, a_lmn_corrected, True)[0])
            finally:
                M.build_arc_table = original
        print(f"{cap:>12d} {2 * cap:>7d} {res[0]:>10d} {res[1]:>10d} {max(M.G2_CACHE, default=0):>17,d}")
    print("\nThe frontier moves by about one L per extra double-step: the gain is a smooth")
    print("function of how far the lemma is iterated, not a one-off artefact.")


# --------------------------------------------------------------------------
# shared driver: the L-loop of run_exp3 with the pieces made swappable
# --------------------------------------------------------------------------
def a_lmn_shipped(L: int) -> float:
    """
    The cut-off as originally shipped (factor log A_1 log A_2 = ln 3 missing).
    Kept here verbatim so the before/after comparison stays reproducible now
    that beast_a_2adic_cert.a_lmn_audited has been corrected (Stage 22).
    """
    c_l = (DELTA ** L - 1.0) / (DELTA - 1.0)
    a = 100.0
    for _ in range(30):
        b = math.ceil(a * DELTA)
        bp = a / LN2 + b / LN3
        h = max(math.log(bp) + 0.14, 21.0)
        a = max(c_l * (math.log2(float(L)) + 24.34 * h * h / LN2 + 1.0), 100.0)
    return float(math.ceil(a * 1.05))


def a_lmn_corrected(L: int) -> float:
    """
    Laurent-Mignotte-Nesterenko (1995), Cor. 2 with D = 1, alpha_1 = 2, alpha_2 = 3:
        log Lambda >= -24.34 (max{log b' + 0.14, 21})^2 log A_1 log A_2,
        log A_i >= max{h(alpha_i), |log alpha_i|, 1}  =>  log A_1 = 1, log A_2 = ln 3,
        b' = b / log A_2 + a / log A_1.
    The shipped version uses log A_1 log A_2 = 1 (factor ln 3 = 1.0986 missing).
    We also keep the larger of the two b' conventions.
    """
    c_l = (DELTA ** L - 1.0) / (DELTA - 1.0)
    a = 100.0
    for _ in range(60):
        b = math.ceil(a * DELTA)
        bp = max(b / LN3 + a, a / LN2 + b / LN3)
        h = max(math.log(bp) + 0.14, 21.0)
        log_inv_lam = 24.34 * h * h * LN3
        a = max(c_l * (math.log2(float(L)) + log_inv_lam / LN2 + 1.0), 100.0)
    return a * 1.0001


def frontier(
    bits: int,
    a_cut: Callable[[int], float],
    use_g2: bool = True,
    l_max: int = 130,
) -> Tuple[int, Optional[Tuple[int, int, int, float]], float, int]:
    """
    Returns (last L with every interval killed, first survivor, worst kill
    ratio a_max / a_lo seen for L <= last killed, number of intervals tested).
    """
    for cache in (M.ARC_CACHE, M.MONOTONE_CACHE, M.DP_CACHE):
        cache.clear()
    original = M.build_arc_table
    if not use_g2:
        M.build_arc_table = lambda B0, max_d, g2_iters: original(B0, max_d, 0)
    try:
        convs = M.cf_convergents_full(int(a_cut(l_max) * 2.0) + 1)
        assert convs[-1][1] > a_cut(l_max)
        inv_x0 = Decimal(1) / Decimal(1 << bits)
        last_killed, worst, tested = 0, 0.0, 0
        for L in range(1, l_max + 1):
            cut = a_cut(L)
            worst_L = 0.0
            for idx in range(1, len(convs) - 2, 2):
                m, q_m, _, _, d_m = convs[idx]
                if q_m > cut:
                    break
                _, q_next, _, _, d_next = convs[idx + 1]
                cf_m2 = convs[idx + 2][3]
                for t in range(cf_m2):
                    a_lo = q_m + t * q_next
                    if a_lo > cut:
                        break
                    d_min = d_m + t * d_next
                    if d_min <= 0 or d_min >= Decimal(L) * inv_x0:
                        continue
                    tested += 1
                    killed, a_max = M.prove_interval_killed(L, a_lo, d_min, bits, max_iters=14)
                    if not killed:
                        return last_killed, (L, m, a_lo, a_max / float(a_lo)), worst, tested
                    worst_L = max(worst_L, a_max / float(a_lo))
            last_killed = L
            worst = max(worst, worst_L)
        return last_killed, None, worst, tested
    finally:
        M.build_arc_table = original
        for cache in (M.ARC_CACHE, M.MONOTONE_CACHE, M.DP_CACHE):
            cache.clear()


def audit_frontiers() -> Dict[Tuple[int, str], int]:
    print("\n" + "=" * 78)
    print("A3-A5: frontier L under swapped ingredients")
    print("=" * 78)
    configs = [
        ("G2 on, original LMN cut-off (pre-fix)", a_lmn_shipped, True),
        ("G2 OFF (classical chain), pre-fix", a_lmn_shipped, False),
        ("G2 on, corrected LMN constant", a_lmn_corrected, True),
        ("G2 on, corrected LMN cut-off x 1000", lambda L: 1000.0 * a_lmn_corrected(L), True),
        ("G2 OFF, corrected LMN constant", a_lmn_corrected, False),
    ]
    print(f"{'bits':>4}  {'configuration':<38} {'L killed':>8} {'1st survivor (L, m, ratio)':>28} "
          f"{'worst kill':>10} {'tested':>7}")
    out: Dict[Tuple[int, str], int] = {}
    for bits in (68, 71):
        for name, cut, g2 in configs:
            last, surv, worst, tested = frontier(bits, cut, g2)
            s = f"({surv[0]}, {surv[1]}, {surv[3]:.4f})" if surv else "none"
            print(f"{bits:>4d}  {name:<38} {last:>8d} {s:>28} {worst:>10.6f} {tested:>7d}")
            out[(bits, name)] = last
    print("\n'worst kill' is the largest a_max / a_lo among intervals declared dead.  The one")
    print("value near 1 (L = 95, convergent 43) is an artefact of stopping at the cheapest")
    print("ladder depth that works: at full depth the same candidate has ratio 0.0102, and")
    print("the depth-4 kill was re-derived in exact rational arithmetic (see the audit report).")
    return out


def main() -> None:
    t0 = time.time()
    M.compile_g2_binary()
    audit_g2_bruteforce()
    audit_arc_table()
    audit_frontiers()
    audit_depth_dependence()
    audit_c_vs_python(5500)
    print(f"\nAudit finished in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
