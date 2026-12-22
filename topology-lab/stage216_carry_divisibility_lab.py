#!/usr/bin/env python3
"""Stage 216: Global Arithmetic & Carry-Divisibility Audit of (2^b - 3^a) | c * W(v) (Walls W3/W4).

Targets the exact W3/W4 core identified in the synthesis:
1. Cycle Denominator Anatomy across all odd coprime-to-3 |c| <= 49: decomposes every known
   primitive cycle (x_min <= 4000) into (a, b, D = 2^b - 3^a, g = gcd(|c|, |D|), D_red = |D|/g)
   and measures how often real cycles rely on |D_red| == 1 vs small factors vs true large accidents.
2. Exact Composition Spectrum of W(v) mod D for near-critical shapes (5,3), (8,5), (10,6), (13,8),
   (16,10), (18,11), (20,12): verifies exact packing/positivity window counts W(v) in [W_min, W_max],
   checks 0 mod D hits vs neighboring shifts r mod D, and tests parity-rotation positivity.
3. Wall W4 Carry-Dispersion & Plancherel Fourier Audit: measures exact residue dispersion
   chi^2 / (D - 1) and L^1 Fourier norm of W(v) mod D, testing whether carries induce anti-clustering,
   Poisson randomness, or over-dispersion.

Compatible with Python 3.9.6 standard library only.
"""

import collections
import cmath
import itertools
import math
import time
from typing import Dict, List, Tuple


def syracuse_step(x: int, c: int) -> Tuple[int, int]:
    val = 3 * x + c
    k = (val & -val).bit_length() - 1
    return (val >> k, k)


# ---------------------------------------------------------------------------
# Experiment 1: gcd(c, D) & Reduced Denominator Anatomy Across |c| <= 49
# ---------------------------------------------------------------------------

def run_exp1() -> int:
    print("=== Experiment 1: Reduced Denominator D_red = |2^b - 3^a| / gcd(|c|, |D|) Across |c| <= 49 ===")
    errors = 0
    total_cycles = 0
    dred_eq_1 = 0
    dred_le_100 = 0
    dred_gt_100 = 0
    notable_large = []  # type: List[Tuple[int, int, int, int, int, int, int]]
    c_summary = {}  # type: Dict[int, List[Tuple[int, int, int, int, int]]]

    for c in range(-49, 50, 2):
        if c % 3 == 0:
            continue
        seen = set()
        cycs = []
        for x0 in range(1, 4000, 2):
            if math.gcd(x0, abs(c)) != 1:
                continue
            if x0 in seen:
                continue
            path = []
            pos = {}
            x = x0
            for _ in range(250):
                if x <= 0 or x > 2000000:
                    break
                if x in pos:
                    c0 = pos[x]
                    cyc_nodes = path[c0:]
                    cyc_min = min(cyc_nodes)
                    if cyc_min in seen:
                        break
                    for u in cyc_nodes:
                        seen.add(u)
                    # Compute exact (a, b, W_val)
                    a = len(cyc_nodes)
                    ks = []
                    cur = cyc_min
                    for _ in range(a):
                        nxt, k = syracuse_step(cur, c)
                        ks.append(k)
                        cur = nxt
                    b = sum(ks)
                    D = (1 << b) - (3 ** a)
                    g = math.gcd(abs(c), abs(D))
                    d_red = abs(D) // g
                    # Verify W(v) identity
                    t = 0
                    w_val = 0
                    for i, ki in enumerate(ks):
                        w_val += (3 ** (a - 1 - i)) * (1 << t)
                        t += ki
                    if c * w_val != D * cyc_min:
                        errors += 1
                    total_cycles += 1
                    if d_red == 1:
                        dred_eq_1 += 1
                    elif d_red <= 100:
                        dred_le_100 += 1
                    else:
                        dred_gt_100 += 1
                        notable_large.append((c, cyc_min, a, b, abs(D), g, d_red))
                    cycs.append((cyc_min, a, b, abs(D), d_red))
                    break
                pos[x] = len(path)
                path.append(x)
                x, _ = syracuse_step(x, c)
        c_summary[c] = cycs

    print(
        "  Primitive cycles found (|c|<=49, 3!|c, x_min<4000, gcd(x_0,|c|)=1): total=%d | "
        "D_red=1: %d (%.1f%%) | 2<=D_red<=100: %d | D_red>100: %d"
        % (
            total_cycles,
            dred_eq_1,
            100.0 * dred_eq_1 / max(1, total_cycles),
            dred_le_100,
            dred_gt_100,
        )
    )
    for c_key in (1, -1, 5, -5, 13):
        items = c_summary.get(c_key, [])
        desc = ", ".join("min=%d(a=%d,b=%d,|D|=%d,D_red=%d)" % it for it in items)
        print("  c=%+3d (%d cycles): %s" % (c_key, len(items), desc))
    notable_large.sort(key=lambda row: -row[6])
    print("  Top 6 largest D_red accidental cycle congruences:")
    for row in notable_large[:6]:
        print("    c=%+3d, min=%4d, (a=%2d,b=%2d) | |D|=%d, gcd=%d => D_red=%d" % row)
    return errors


# ---------------------------------------------------------------------------
# Experiment 2 & 3: Composition Spectrum W(v) mod D & Wall W4 Dispersion
# ---------------------------------------------------------------------------

def compositions_W_and_packing(b: int, a: int) -> Tuple[int, int, int, int, int, int, Dict[int, int], float]:
    """Enumerate all primitive/all compositions of b into a positive integers k_i >= 1.

    Returns (D, num_comps, num_pack1, w_min, w_max, zero_hits, hist_mod_D, disp_chi2).
    """
    D = (1 << b) - (3 ** a)
    pow3 = [3 ** (a - 1 - i) for i in range(a)]
    hist = {}  # type: Dict[int, int]
    num_comps = 0
    num_pack1 = 0
    w_min = -1
    w_max = -1

    # Enumerate compositions via bit positions of a-1 splits among b-1 gaps:
    # t_0 = 0 < t_1 < ... < t_{a-1} <= b - 1!
    for comb in itertools.combinations(range(1, b), a - 1):
        ts = (0,) + comb
        w_val = 0
        for i in range(a):
            w_val += pow3[i] << ts[i]
        num_comps += 1
        if w_min == -1 or w_val < w_min:
            w_min = w_val
        if w_val > w_max:
            w_max = w_val
        r = w_val % D
        hist[r] = hist.get(r, 0) + 1
        # Check packing condition at threshold D (x_0 = W(v)/D >= 1 => all rotations have W >= D)
        # Compute W(sigma^i v) via cyclic recurrence: W_{next} = (3 * W_cur + D) >> k_i ?? Wait:
        # 2^{k_i} * W(sigma^{i+1} v) = 3 * W(sigma^i v) + D!! Wait check exact identity!
        # Let's check quickly: 2^{k_0} W(sigma v) = 3 W(v) + D => TRUE! Because W(v)/D -> (3(W/D)+1)/2^{k_0}!
        # WAIT A SECOND! If x_0 = W/D satisfies 3*x_0 + 1 = 2^{k_0} x_1, then multiplying by D gives 3*W_0 + D = 2^{k_0} W_1!
        w_cur = w_val
        ok_pack = True
        for i in range(a):
            if w_cur < D:
                ok_pack = False
                break
            ki = (ts[i + 1] - ts[i]) if (i + 1 < a) else (b - ts[a - 1])
            w_cur = (3 * w_cur + D) >> ki
        if ok_pack:
            num_pack1 += 1

    zero_hits = hist.get(0, 0)
    # Exact L^2 Poisson dispersion chi^2 / (D - 1) across all D residues 0..D-1
    mean_bin = num_comps / float(D)
    sq_sum = 0.0
    for cnt in hist.values():
        sq_sum += (cnt - mean_bin) ** 2
    zero_bins = D - len(hist)
    sq_sum += zero_bins * (mean_bin ** 2)
    disp_chi2 = sq_sum / (float(D - 1) * mean_bin) if D > 1 else 0.0
    return (D, num_comps, num_pack1, w_min, w_max, zero_hits, hist, disp_chi2)


def run_exp2_and_exp3() -> int:
    print("\n=== Experiment 2 & 3: Exact Spectrum W(v) mod D & Wall W4 Carry Dispersion ===")
    errors = 0
    shapes = [(5, 3), (8, 5), (10, 6), (13, 8), (16, 10), (18, 11), (20, 12)]

    for b, a in shapes:
        D, num_comps, num_pack1, w_min, w_max, zero_hits, hist, disp_chi2 = compositions_W_and_packing(b, a)
        if zero_hits != 0:
            errors += 1
        # Compare 0 mod D against small nearby residues r in {-7,-5,-3,-2,-1,+1,+2,+3,+5,+7}
        near_hits = [hist.get(r % D, 0) for r in (-7, -5, -3, -2, -1, 1, 2, 3, 5, 7)]
        mean_near = sum(near_hits) / float(len(near_hits))
        exp_uniform = num_comps / float(D)
        # Number of distinct odd integers x_0 in [ceil(w_min/D), floor(w_max/D)] with 3\nmid x_0
        q_lo = (w_min + D - 1) // D
        q_hi = w_max // D
        valid_q_targets = sum(1 for q0 in range(q_lo, q_hi + 1) if (q0 & 1) == 1 and (q0 % 3) != 0)
        print(
            "  (b=%2d,a=%2d) D=%6d | N=%5d (pack=%5d) | E[N/D]=%6.3f | hit(0)=%d | "
            "mean(near)=%6.2f | disp_chi2=%.3f | valid_targets=%d"
            % (b, a, D, num_comps, num_pack1, exp_uniform, zero_hits, mean_near, disp_chi2, valid_q_targets)
        )
        # Exact L^1 Fourier norm on moderate D <= 1700
        if D <= 1700:
            l1_sum = 0.0
            for xi in range(1, D):
                ang_base = 2.0 * math.pi * xi / float(D)
                s_re = 0.0
                s_im = 0.0
                for r, cnt in hist.items():
                    theta = ang_base * r
                    s_re += cnt * math.cos(theta)
                    s_im += cnt * math.sin(theta)
                l1_sum += math.hypot(s_re, s_im)
            l1_norm = l1_sum / float(D)
            sqrt_n = math.sqrt(num_comps)
            print(
                "    L^1 Fourier discrepancy error (D=%d): (1/D)*sum|hat(f)| = %.2f vs sqrt(N) = %.2f (ratio=%.2f)"
                % (D, l1_norm, sqrt_n, l1_norm / sqrt_n)
            )

    return errors


def main() -> int:
    t0 = time.perf_counter()
    e1 = run_exp1()
    e23 = run_exp2_and_exp3()
    elapsed = time.perf_counter() - t0
    total_errors = e1 + e23
    print("\nSummary: elapsed=%.3fs | total_errors=%d" % (elapsed, total_errors))
    return 0 if total_errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
