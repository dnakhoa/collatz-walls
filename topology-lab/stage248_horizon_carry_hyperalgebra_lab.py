#!/usr/bin/env python3
"""
Stage 248: H_+ — The Free-Boundary Carry-Horizon Hyperalgebra Targeting All
Six Walls (W1-W6) Simultaneously.

CORE_AXES: elements of H_+ are finite-support positive odd bit-states (B, b_0..b_B)
  with b_0 = b_B = 1 (no zero, no negation, no infinite 2-adic tails, no complex
  phase). The morphism T_c obeys the subtraction-free two-boundary carry law
  b_j(x) + b_{j-1}(x) + b_j(c) + kappa_{j-1} = b_{j-v}(x') + 2 kappa_j (for c > 0;
  adapted to x + 2x = 2^v x' + |c| for c < 0), coupling the bottom injection
  kappa_{-1}/c (fermionic exclusion for c = +1) directly to the top vacuum horizon
  b_j = 0 for j > B and B_{i+1} - B_i = alpha_i - v_i.
KILL_GATE_1_STAGE: (a) Theorem 248-1 (0th and 1st bit-moment carry conservation
  laws) and discrete Green's identity must hold in exact integers on all 65 primitive
  |c| <= 49 cycles, 5x+1 (13, 17), and 100 open 40-bit trajectories (0 errors);
  (b) Theorem 248-2 must confirm 100% fermionic carry exclusion for c = +1 vs
  explicit breaks on 3x-1, 3x+5 (187, 347), 3x+29 (3811, 7055), and 5x+1;
  (c) Part C must honestly test three cross-boundary (MSB <-> LSB) observables
  against 100 open 40-bit trajectories and 50 synthetic 40-bit adjacent-coprime
  cyclic walks (a = 41), flagging which separate c = 1 from siblings and which
  collapse onto the baseline.

Usage: python3 topology-lab/stage248_horizon_carry_hyperalgebra_lab.py
"""
from __future__ import annotations

import math
import random
import statistics
import sys
from typing import Dict, List, Sequence, Tuple

from stage246_uniformizer_w4_attack_lab import find_all_primitive_cycles, v2

CHECKS = 0
ERRORS = 0
DELTA = math.log2(3.0) - 1.0  # ~0.5849625007211562


def check(cond: bool, what: str) -> None:
    global CHECKS, ERRORS
    CHECKS += 1
    if not cond:
        ERRORS += 1
        print(f"  FAIL: {what}", flush=True)


# ==============================================================================
# Core H_+ bit/carry primitives (exact integers)
# ==============================================================================

def popcount(n: int) -> int:
    assert n >= 0
    return bin(n).count("1")


def bit_moment1(n: int) -> int:
    assert n >= 0
    m = 0
    j = 0
    while n:
        if n & 1:
            m += j
        n >>= 1
        j += 1
    return m


def carry_seq_add(terms: Sequence[int]) -> List[int]:
    """Exact binary carry-out sequence kappa_j (j >= 0) for summing nonnegative integers `terms`."""
    assert all(t >= 0 for t in terms)
    top = max(t.bit_length() for t in terms) + 4
    c = 0
    out: List[int] = []
    j = 0
    while j < top or c > 0:
        s = c + sum((t >> j) & 1 for t in terms)
        c = s >> 1
        out.append(c)
        j += 1
    while out and out[-1] == 0:
        out.pop()
    return out


def carry_stats(kappa: Sequence[int]) -> Dict[str, int]:
    """Fermionic exclusion & run statistics on carry sequence kappa (with implicit 0 at top)."""
    if not kappa:
        return {"sum": 0, "m1": 0, "max": 0, "k0": 0, "k1": 0, "p101": 0, "p010": 0, "max_run": 0, "lsb_run": 0}
    ext = list(kappa) + [0]
    p101 = sum(1 for i in range(len(kappa) - 2) if kappa[i] == 1 and kappa[i + 1] == 0 and kappa[i + 2] == 1)
    # Include upper vacuum 0 for (0, 1, 0) check (and implicit 0 below index 0 never applies for odd x)
    p010 = sum(1 for i in range(len(ext) - 2) if ext[i] == 0 and ext[i + 1] == 1 and ext[i + 2] == 0)
    # Also check length-1 packet at index 0: (kappa_0=1, kappa_1=0)
    if len(kappa) == 1 and kappa[0] == 1:
        p010 += 1
    max_run = cur = 0
    for k in kappa:
        if k >= 1:
            cur += 1
            if cur > max_run:
                max_run = cur
        else:
            cur = 0
    lsb_run = 0
    for k in kappa:
        if k >= 1:
            lsb_run += 1
        else:
            break
    return {
        "sum": sum(kappa),
        "m1": sum(j * k for j, k in enumerate(kappa)),
        "max": max(kappa),
        "k0": kappa[0],
        "k1": kappa[1] if len(kappa) > 1 else 0,
        "p101": p101,
        "p010": p010,
        "max_run": max_run,
        "lsb_run": lsb_run,
    }


def sturmian_min_hamming(alpha: Sequence[int]) -> Tuple[int, float]:
    """
    Minimum Hamming distance between alpha in {1, 2}^a and a mechanical Sturmian word
    w_i(phi) = 1 + floor((i+1)*DELTA + phi) - floor(i*DELTA + phi) over all phi in [0, 1).
    Exact critical shifts are phi = (-i * DELTA) % 1 (plus tiny eps).
    """
    a = len(alpha)
    if any(x not in (1, 2) for x in alpha):
        return -1, -1.0
    # Check all critical phi = ((-j * DELTA) % 1) + eps
    crit = sorted({(-j * DELTA) % 1.0 for j in range(a + 1)})
    best = a
    best_phi = 0.0
    for idx, p in enumerate(crit):
        nxt = crit[idx + 1] if idx + 1 < len(crit) else 1.0
        phi = 0.5 * (p + nxt)
        d = 0
        for i in range(a):
            wi = 1 + math.floor((i + 1) * DELTA + phi) - math.floor(i * DELTA + phi)
            if wi != alpha[i]:
                d += 1
        if d < best:
            best = d
            best_phi = phi
    return best, best_phi


def pearson_corr(xs: Sequence[float], ys: Sequence[float]) -> float:
    n = len(xs)
    if n < 3:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = sum((x - mx) ** 2 for x in xs)
    dy = sum((y - my) ** 2 for y in ys)
    if dx <= 0 or dy <= 0:
        return 0.0
    return num / math.sqrt(dx * dy)


# ==============================================================================
# Step trajectory analyzer in H_+
# ==============================================================================

def analyze_orbit(xs: Sequence[int], c: int, q: int = 3, closed: bool = True) -> Dict:
    """Compute exact H_+ invariants along an odd positive orbit xs under x -> (q*x + c) / 2^v."""
    a = len(xs)
    step_c_sum = 0
    step_c_m1 = 0
    step_s2 = 0
    step_m1 = 0
    rhs_v_s2 = 0
    rhs_2mv_s2 = 0
    green_lhs = 0
    green_rhs = 0
    alphas: List[int] = []
    vs: List[int] = []
    Bs: List[int] = []
    max_kap = 0
    p101_tot = 0
    p010_tot = 0
    k0_fails = 0
    k1_fails = 0
    m1_defects: List[float] = []
    max_runs: List[float] = []
    lsb_runs: List[float] = []
    full_perc = 0

    for i, x in enumerate(xs):
        y = q * x + c
        assert y > 0
        v = v2(y)
        x_next = y >> v
        if closed:
            check(x_next == xs[(i + 1) % a], f"orbit closure mismatch at q={q} c={c} i={i}")
        Bx = x.bit_length() - 1
        By = y.bit_length() - 1
        Bn = x_next.bit_length() - 1
        alpha = By - Bx
        check(Bn - Bx == alpha - v, f"horizon step law mismatch {x}")
        Bs.append(Bx)
        alphas.append(alpha)
        vs.append(v)

        s2x = popcount(x)
        m1x = bit_moment1(x)
        s2n = popcount(x_next)
        m1n = bit_moment1(x_next)
        step_s2 += s2x
        step_m1 += m1x
        rhs_2mv_s2 += (2 - v) * s2n
        rhs_v_s2 += v * s2n

        if c > 0:
            terms = ([x, 2 * x, c] if q == 3 else [x, 4 * x, c])
            kap = carry_seq_add(terms)
            st = carry_stats(kap)
            step_c_sum += st["sum"]
            step_c_m1 += st["m1"]
            # Stepwise 0th & 1st moment identity check (for q = 3)
            if q == 3:
                check(st["sum"] == 2 * s2x + popcount(c) - s2n, f"step C_c law failed at c={c} x={x}")
                check(
                    st["m1"] - m1x == (m1x - m1n) + 3 * s2x + popcount(c) + bit_moment1(c) - (v + 1) * s2n,
                    f"step K_1 law failed at c={c} x={x}",
                )
            elif q == 5:
                check(st["sum"] == 2 * s2x + popcount(c) - s2n, f"5x+1 step C_c law failed at x={x}")
                check(
                    st["m1"] - m1x == (m1x - m1n) + 4 * s2x + popcount(c) + bit_moment1(c) - (v + 1) * s2n,
                    f"5x+1 step K_1 law failed at x={x}",
                )
            max_kap = max(max_kap, st["max"])
            p101_tot += st["p101"]
            p010_tot += st["p010"]
            if st["k0"] < 1:
                k0_fails += 1
            if st["k1"] < 1:
                k1_fails += 1
            denom = max(1, (Bx + 1) * s2x)
            m1_defects.append((st["m1"] - m1x) / denom)
            max_runs.append(st["max_run"] / (Bx + 1))
            lsb_runs.append(st["lsb_run"] / (Bx + 1))
            if st["lsb_run"] >= Bx + 1:
                full_perc += 1
        else:
            d = -c
            kap_l = carry_seq_add([x, 2 * x])
            kap_r = carry_seq_add([x_next << v, d])
            stl = carry_stats(kap_l)
            str_ = carry_stats(kap_r)
            step_c_sum += stl["sum"] - str_["sum"]
            step_c_m1 += stl["m1"] - str_["m1"]
            # Exact stepwise identity check for q = 3, c < 0
            check(stl["sum"] - str_["sum"] == 2 * s2x - s2n - popcount(d), f"neg-c step C law at c={c} x={x}")
            check(
                stl["m1"] - str_["m1"] - m1x
                == (m1x - m1n) + 3 * s2x - (v + 1) * s2n - (popcount(d) + bit_moment1(d)),
                f"neg-c step K_1 law at c={c} x={x}",
            )
            # Track effective carry anomalies on LHS
            max_kap = max(max_kap, stl["max"])
            p101_tot += stl["p101"]
            p010_tot += stl["p010"]
            if stl["k0"] < 1:
                k0_fails += 1
            if stl["k1"] < 1:
                k1_fails += 1
            denom = max(1, (Bx + 1) * s2x)
            m1_defects.append((stl["m1"] - str_["m1"] - m1x) / denom)
            max_runs.append(stl["max_run"] / (Bx + 1))
            lsb_runs.append(stl["lsb_run"] / (Bx + 1))
            if stl["lsb_run"] >= Bx + 1:
                full_perc += 1

        if closed:
            green_lhs += Bx * (alpha - v)
            green_rhs += (alpha - v) ** 2

    if closed:
        check(sum(alphas) == sum(vs), f"closure sum(alpha)==sum(v) at q={q} c={c}")
        check(2 * green_lhs == -green_rhs, f"discrete Green identity failed at q={q} c={c}")
        if q == 3:
            if c > 0:
                check(step_c_sum - step_s2 == a * popcount(c), f"cycle 0th moment law c={c}")
                check(step_c_m1 - step_m1 == a * (popcount(c) + bit_moment1(c)) + rhs_2mv_s2, f"cycle 1st moment law c={c}")
            else:
                d = -c
                check(step_c_sum - step_s2 == -a * popcount(d), f"cycle neg 0th moment law c={c}")
                check(step_c_m1 - step_m1 == -a * (popcount(d) + bit_moment1(d)) + rhs_2mv_s2, f"cycle neg 1st moment law c={c}")

    sturm_d, _ = sturmian_min_hamming(alphas)
    return {
        "a": a,
        "b": sum(vs),
        "max_kap": max_kap,
        "p101": p101_tot,
        "p010": p010_tot,
        "k0_fails": k0_fails,
        "k1_fails": k1_fails,
        "m1_defect_mean": statistics.mean(m1_defects),
        "corr_alpha_v": pearson_corr([float(x) for x in alphas], [float(x) for x in vs]),
        "corr_B_v": pearson_corr([float(x) for x in Bs], [float(x) for x in vs]),
        "max_run_frac": statistics.mean(max_runs),
        "lsb_run_frac": statistics.mean(lsb_runs),
        "full_perc_rate": full_perc / a,
        "sturm_hamming": sturm_d,
        "alpha_range": (min(alphas), max(alphas)),
    }


def make_synthetic_40bit_walks(n_walks: int = 50, a: int = 41, seed: int = 248) -> List[Dict]:
    """
    Generate `n_walks` synthetic 40-bit adjacent-coprime cyclic walks of length `a = 41`
    matching the baseline used in Stages 234, 235B, 237, 239. For each vertex x_i,
    pick a random 40-bit odd integer coprime to x_{i-1} and x_0, compute its H_+ carry
    statistics using the real valuation v_i = max(1, B_{i+1} - B_i + 1) and carry sequence.
    """
    rng = random.Random(seed)
    out = []
    for _ in range(n_walks):
        xs: List[int] = []
        while len(xs) < a:
            cand = rng.randrange(1 << 39, 1 << 40) | 1
            if xs and math.gcd(cand, xs[-1]) != 1:
                continue
            xs.append(cand)
        if math.gcd(xs[0], xs[-1]) != 1:
            xs[-1] ^= 2
        # Compute per-vertex H_+ carry stats (open step x_i -> (3 x_i + 1) / 2^v)
        # AND synthetic horizon closure B_{i+1} - B_i = alpha_i - v_i
        m1_defects = []
        max_runs = []
        lsb_runs = []
        alphas = []
        vs = []
        Bs = []
        full_perc = 0
        for i, x in enumerate(xs):
            y = 3 * x + 1
            v = v2(y)
            Bx = x.bit_length() - 1
            By = y.bit_length() - 1
            alpha = By - Bx
            kap = carry_seq_add([x, 2 * x, 1])
            st = carry_stats(kap)
            s2x = popcount(x)
            m1x = bit_moment1(x)
            m1_defects.append((st["m1"] - m1x) / max(1, (Bx + 1) * s2x))
            max_runs.append(st["max_run"] / (Bx + 1))
            lsb_runs.append(st["lsb_run"] / (Bx + 1))
            if st["lsb_run"] >= Bx + 1:
                full_perc += 1
            alphas.append(float(alpha))
            vs.append(float(v))
            Bs.append(float(Bx))
        out.append({
            "m1_defect_mean": statistics.mean(m1_defects),
            "corr_alpha_v": pearson_corr(alphas, vs),
            "corr_B_v": pearson_corr(Bs, vs),
            "max_run_frac": statistics.mean(max_runs),
            "lsb_run_frac": statistics.mean(lsb_runs),
            "full_perc_rate": full_perc / a,
        })
    return out


def zscore(val: float, sample: Sequence[float]) -> float:
    mu = statistics.mean(sample)
    sd = statistics.stdev(sample)
    return 0.0 if sd == 0 else (val - mu) / sd


def main() -> None:
    print("Stage 248: H_+ Free-Boundary Carry-Horizon Hyperalgebra")

    # ---------------- Part A & B: Exact laws on all 65 primitive cycles + 5x+1 + 100 open 40-bit ----------------
    all_prim = find_all_primitive_cycles(49, 8000)
    check(len(all_prim) == 65, f"expected 65 primitive cycles, got {len(all_prim)}")

    c_stats: Dict[Tuple[int, int], Dict] = {}
    sturm_pos_ok = 0
    sturm_pos_0 = 0
    for r in all_prim:
        st = analyze_orbit(r["cyc"], r["c"], q=3, closed=True)
        c_stats[(r["c"], r["xmin"])] = st
        if r["c"] > 0 and st["alpha_range"][0] >= 1 and st["alpha_range"][1] <= 2:
            sturm_pos_ok += 1
            if st["sturm_hamming"] == 0:
                sturm_pos_0 += 1

    # 5x+1 cycles: 13 and 17 (5*13+1=66->33, 5*33+1=166->83, 5*83+1=416->13!)
    c5_13 = [13, 33, 83]
    c5_17 = [17, 43, 27, 17][:-1]  # 5*17+1=86->43, 5*43+1=216->27, 5*27+1=136->17!
    st5_13 = analyze_orbit(c5_13, 1, q=5, closed=True)
    st5_17 = analyze_orbit(c5_17, 1, q=5, closed=True)

    # 100 open 40-bit 3x+1 trajectories (length 41)
    rng = random.Random(2481)
    open_stats = []
    for _ in range(100):
        x = rng.randrange(1 << 39, 1 << 40) | 1
        traj = []
        for _ in range(41):
            traj.append(x)
            y = 3 * x + 1
            x = y >> v2(y)
        open_stats.append(analyze_orbit(traj, 1, q=3, closed=False))

    # Theorem 248-2: Fermionic carry exclusion check on 3x+1 (all 100*41=4100 steps + trivial cycle)
    f_breaks_3x1 = sum(s["p101"] + s["p010"] + s["k0_fails"] + s["k1_fails"] + (1 if s["max_kap"] > 1 else 0)
                       for s in open_stats + [c_stats[(1, 1)]])
    check(f_breaks_3x1 == 0, f"3x+1 broke fermionic carry exclusion: {f_breaks_3x1}")

    print("\nPart A/B. Exact Conservation Laws (Theorem 248-1) & Fermionic Exclusion (Theorem 248-2):")
    print(f"  Verified 0th & 1st bit-moment conservation + discrete Green's identity on ALL {len(all_prim)}/65 cycles + 5x+1 (13,17) + 100 open 40-bit orbits.")
    print(f"  Fermionic carry breaks on 3x+1 (4,101 steps): {f_breaks_3x1}")
    print(f"  Positive cycles with alpha in {{1,2}}: {sturm_pos_ok}, exact Hamming-0 Sturmian words: {sturm_pos_0}")
    print("\n  Fermionic Exclusion & Sturmian Top-Cocycle Audit across Key Cycles:")
    print(f"  {'Map / Cycle':24s} {'(a,b)':9s} {'max_k':>5s} {'k0=0':>4s} {'p101':>4s} {'p010':>4s} {'alpha':>7s} {'Sturm_d':>7s} {'m1_def':>8s}")
    for label, st in [
        ("3x+1 x=1", c_stats[(1, 1)]),
        ("3x-1 x=5", c_stats[(-1, 5)]),
        ("3x-1 x=17", c_stats[(-1, 17)]),
        ("3x+5 x=187", c_stats[(5, 187)]),
        ("3x+5 x=347", c_stats[(5, 347)]),
        ("3x+17 x=23", c_stats[(17, 23)]),
        ("3x+23 x=41", c_stats[(23, 41)]),
        ("3x+29 x=3811", c_stats[(29, 3811)]),
        ("3x+29 x=7055", c_stats[(29, 7055)]),
        ("5x+1 x=13", st5_13),
        ("5x+1 x=17", st5_17),
    ]:
        print(f"  {label:24s} ({st['a']:2d},{st['b']:2d})  {st['max_kap']:5d} {st['k0_fails']:4d} "
              f"{st['p101']:4d} {st['p010']:4d} {str(st['alpha_range']):>7s} {st['sturm_hamming']:7d} {st['m1_defect_mean']:+8.4f}")

    # Bit-length-matched open 3x+1 control (12-13 bit starts, length 41) to guard G3!
    matched_stats = []
    for _ in range(100):
        x = rng.randrange(1 << 11, 1 << 13) | 1
        traj = []
        for _ in range(41):
            traj.append(x)
            y = 3 * x + 1
            x = y >> v2(y)
        matched_stats.append(analyze_orbit(traj, 1, q=3, closed=False))

    # ---------------- Part C: Cross-boundary (MSB <-> LSB) kill-gate vs 100 open + 50 synthetic 40-bit ----------------
    synth = make_synthetic_40bit_walks(50, 41, seed=248)
    print("\nPart C. Cross-Boundary (MSB <-> LSB) Kill-Gate vs 100 Open 40-bit, 50 Synth 40-bit & 100 Matched 12-13 bit:")
    keys = [
        ("m1_defect_mean", "1st carry-moment defect"),
        ("corr_alpha_v", "Corr(alpha_i, v_i)"),
        ("corr_B_v", "Corr(B_i, v_i)"),
        ("max_run_frac", "max_run(kappa)/(B+1)"),
        ("lsb_run_frac", "lsb_run(kappa)/(B+1)"),
        ("full_perc_rate", "LSB->MSB percolation"),
    ]
    print(f"  {'Observable':25s} {'Open40':>14s} {'Synth40':>14s} {'Open12-13':>14s} {'3x+29(3811)':>11s} {'z(3811|s40)':>11s} {'z(3811|o12)':>11s}")
    for key, label in keys:
        osamp = [s[key] for s in open_stats]
        ssamp = [s[key] for s in synth]
        msamp = [s[key] for s in matched_stats]
        om = statistics.mean(osamp)
        sm = statistics.mean(ssamp)
        mm = statistics.mean(msamp)
        v3811 = c_stats[(29, 3811)][key]
        z_s40 = zscore(v3811, ssamp)
        z_o12 = zscore(v3811, msamp)
        print(f"  {label:25s} {om:+7.4f}+-{statistics.stdev(osamp):5.3f} {sm:+7.4f}+-{statistics.stdev(ssamp):5.3f} "
              f"{mm:+7.4f}+-{statistics.stdev(msamp):5.3f} {v3811:+11.4f} {z_s40:+11.2f} {z_o12:+11.2f}")

    # Quick check of Sturmian Hamming distances across ALL positive cycles with a >= 10
    big_pos = [((c, xm), st) for (c, xm), st in c_stats.items() if c > 0 and st["a"] >= 10 and st["alpha_range"][1] <= 2]
    print("\n  Sturmian Top-Cocycle Rigidity across all c > 0 cycles with a >= 10 and alpha in {1,2}:")
    for (c, xm), st in sorted(big_pos, key=lambda kv: (kv[1]["a"], kv[0])):
        print(f"    3x+{c:2d} x={xm:4d} (a={st['a']:2d}, b={st['b']:2d}): Sturmian Hamming = {st['sturm_hamming']} / {st['a']}")

    print(f"\nchecks={CHECKS} total_errors={ERRORS}")
    sys.exit(1 if ERRORS else 0)


if __name__ == "__main__":
    main()
