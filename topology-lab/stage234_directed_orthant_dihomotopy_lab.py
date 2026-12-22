#!/usr/bin/env python3
"""
CORE_AXES: Directed algebraic topology (d-space / dihomotopy) on the subtraction-free positive prime orthant P_{>=5}; Archimedean-divisibility metric; strict 1-stage kill gate against Wall W3.
KILL_GATE_1_STAGE: Stage 234 — if synthetic 40-bit adjacent-coprime cyclic surrogates reproduce the chord/2-simplex/Betti statistics of 40-bit open 3x+1 orbits, the small-cycle b_1=0 separation is a small-scale artifact collapsing to Wall W3 at large x.

Stage 234 Experiments:
1. Exact metric identity d_P(u,v) = log(u)+log(v)-2*log(gcd(u,v)), triangle inequality, and 100% Collatz step orthogonality.
2. Directed 2-simplex curvature & prime-flag homology across 62 primitive 3x+c cycles, 3 5x+1 cycles, and 100 40-bit open orbits (a=41).
3. 1-Stage Kill Gate: 50 synthetic 40-bit adjacent-coprime cyclic surrogates (a=41) testing scale invariance vs Wall W3.
"""

from __future__ import annotations

import math
import time
from typing import Dict, List, Tuple


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def strip23(n: int) -> int:
    """Project positive integer onto P_{>=5} by dividing out all factors of 2 and 3."""
    n >>= v2(n)
    while n % 3 == 0:
        n //= 3
    return n


def factor_ge5(n: int) -> Dict[int, int]:
    """Prime factorization on P_{>=5} for metric verification."""
    u = strip23(n)
    fac: Dict[int, int] = {}
    d = 5
    while d * d <= u:
        while u % d == 0:
            fac[d] = fac.get(d, 0) + 1
            u //= d
        d += 2 if d % 6 == 5 else 4
    if u > 1:
        fac[u] = fac.get(u, 0) + 1
    return fac


def d_P_exact(u: int, v: int) -> float:
    """d_P(u, v) = log(lcm(u,v) / gcd(u,v)) on P_{>=5}."""
    g = math.gcd(u, v)
    return math.log(u) + math.log(v) - 2.0 * math.log(g)


def scan_primitive_cycles(mult: int, c_values: List[int]) -> List[List[int]]:
    """Scan primitive canonical cycles, returning lists of P_{>=5}-stripped states."""
    seen: Dict[Tuple[int, int, int], List[int]] = {}
    for c in c_values:
        ac = abs(c)
        for x0 in range(1, 4000, 2):
            if math.gcd(x0, ac) != 1:
                continue
            x = x0
            trail: Dict[int, int] = {}
            xs: List[int] = []
            ks: List[int] = []
            for step in range(250):
                if x in trail:
                    st = trail[x]
                    cyc_xs = xs[st:]
                    cyc_ks = tuple(ks[st:])
                    x_min = min(cyc_xs)
                    rot = cyc_xs.index(x_min)
                    cyc_xs = cyc_xs[rot:] + cyc_xs[:rot]
                    cyc_ks = cyc_ks[rot:] + cyc_ks[:rot]
                    a = len(cyc_ks)
                    prim = True
                    for d in range(1, a // 2 + 1):
                        if a % d == 0 and cyc_ks == cyc_ks[:d] * (a // d):
                            prim = False
                            break
                    key = (mult, c, x_min)
                    if prim and key not in seen:
                        seen[key] = [strip23(val) for val in cyc_xs]
                    break
                trail[x] = step
                xs.append(x)
                y = mult * x + c
                if y == 0:
                    break
                k = v2(y)
                ks.append(k)
                x = y >> k
                if x <= 0 or x > 2_000_000:
                    break
    return [seen[k] for k in sorted(seen.keys())]


def analyze_trajectory(us: List[int], closed: bool) -> Dict[str, float]:
    """Compute d-space chord/2-simplex/Betti/geodesic invariants on P_{>=5}."""
    a = len(us)
    # Union-Find for prime-chord components
    parent = list(range(a))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i: int, j: int) -> None:
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj

    e_chord = 0
    f_tri = 0
    chord_log_sum = 0.0
    max_pair_d = 0.0

    for i in range(a):
        ui = us[i]
        for j in range(i + 1, a):
            uj = us[j]
            g = math.gcd(ui, uj)
            d_ij = math.log(ui) + math.log(uj) - 2.0 * math.log(g)
            if d_ij > max_pair_d:
                max_pair_d = d_ij
            if g > 1:
                # Non-adjacent chord check (or any pair since adjacent have gcd=1)
                e_chord += 1
                union(i, j)
                chord_log_sum += 2.0 * math.log(g)
                # Count directed 2-simplices i < j < l with triple prime return
                for l in range(j + 1, a):
                    if math.gcd(g, us[l]) > 1:
                        f_tri += 1

    comps = len({find(i) for i in range(a)})
    b1 = e_chord - a + comps
    sum_log = sum(math.log(u) for u in us)
    theta = chord_log_sum / sum_log if sum_log > 0.0 else 0.0

    step_end = a if closed else max(a - 1, 0)
    path_len = 0.0
    for i in range(step_end):
        path_len += d_P_exact(us[i], us[(i + 1) % a])
    r_geo = path_len / max_pair_d if max_pair_d > 0.0 else 1.0

    return {
        "a": float(a),
        "e_chord": float(e_chord),
        "f_tri": float(f_tri),
        "b1": float(b1),
        "theta": theta,
        "r_geo": r_geo,
    }


def summarize_metrics(rows: List[Dict[str, float]]) -> Dict[str, float]:
    n = float(len(rows))
    return {
        "count": n,
        "mean_e": sum(r["e_chord"] for r in rows) / n,
        "mean_f": sum(r["f_tri"] for r in rows) / n,
        "mean_b1": sum(r["b1"] for r in rows) / n,
        "zero_b1": float(sum(1 for r in rows if r["b1"] == 0.0)),
        "mean_theta": sum(r["theta"] for r in rows) / n,
        "mean_r_geo": sum(r["r_geo"] for r in rows) / n,
    }


def run_experiment_1() -> int:
    print("=== EXPERIMENT 1: Exact Metric Identity & Local Orthogonality in (P_{>=5}, d_P) ===")
    errors = 0
    state = 123456789
    triples_ok = 0
    for _ in range(5000):
        vals = []
        for _ in range(3):
            state = (state * 1664525 + 1013904223) & 0xFFFFFFFF
            vals.append(strip23(1 + (state % 5000)))
        u, v, w = vals
        # Verify explicit prime sum equals lcm/gcd identity on (u, v)
        fu, fv = factor_ge5(u), factor_ge5(v)
        primes = set(fu.keys()) | set(fv.keys())
        prime_sum = sum(abs(fu.get(p, 0) - fv.get(p, 0)) * math.log(p) for p in primes)
        duv = d_P_exact(u, v)
        if abs(prime_sum - duv) > 1e-11:
            errors += 1
        dvw = d_P_exact(v, w)
        duw = d_P_exact(u, w)
        if duw > duv + dvw + 1e-11:
            errors += 1
        triples_ok += 1

    # Verify 100% Collatz step orthogonality for odd x in [1..5001]
    step_checks = 0
    for x in range(1, 5002, 2):
        y = (3 * x + 1) >> v2(3 * x + 1)
        ux, uy = strip23(x), strip23(y)
        if math.gcd(ux, uy) != 1:
            errors += 1
        step_checks += 1

    print(f"Verified metric identity + triangle inequality: {triples_ok}/5000 (errors={errors})")
    print(f"Verified Collatz odd-step orthogonality d_P(u_x, u_Tx) = log(u_x)+log(u_Tx): {step_checks}/{step_checks}")
    return errors


def run_experiment_2() -> Tuple[int, Dict[str, float], Dict[str, float]]:
    print("\n=== EXPERIMENT 2: Directed 2-Simplex Curvature & Prime-Flag Homology ===")
    c3 = [c for c in range(-49, 50, 2) if c % 3 != 0]
    cyc_3 = scan_primitive_cycles(3, c3)
    cyc_5 = scan_primitive_cycles(5, [1])

    errors = 0
    if len(cyc_3) != 62 or len(cyc_5) != 3:
        print(f"ERROR: unexpected cycle counts 3x+c={len(cyc_3)}, 5x+1={len(cyc_5)}")
        errors += 1

    rows_3 = [analyze_trajectory(us, closed=True) for us in cyc_3]
    rows_5 = [analyze_trajectory(us, closed=True) for us in cyc_5]

    # 100 open 40-bit 3x+1 trajectories of length a = 41
    rows_open: List[Dict[str, float]] = []
    state = 987654321
    for _ in range(100):
        state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        x = ((1 << 39) + (state % (1 << 39))) | 1
        us: List[int] = []
        for _ in range(41):
            us.append(strip23(x))
            y = 3 * x + 1
            x = y >> v2(y)
        rows_open.append(analyze_trajectory(us, closed=False))

    s3 = summarize_metrics(rows_3)
    s5 = summarize_metrics(rows_5)
    s_open = summarize_metrics(rows_open)

    for label, s in [
        ("62 primitive 3x+c cycles", s3),
        ("3 primitive 5x+1 cycles ", s5),
        ("100 open 40-bit 3x+1 (a=41)", s_open),
    ]:
        print(
            f"  {label:28s} | b1==0: {int(s['zero_b1']):3d}/{int(s['count']):3d} "
            f"| mean_b1={s['mean_b1']:5.2f} | mean_E={s['mean_e']:5.2f} | mean_F2={s['mean_f']:5.2f} "
            f"| Theta={s['mean_theta']:5.3f} | R_geo={s['mean_r_geo']:5.2f}"
        )
    return errors, s3, s_open


def run_experiment_3(s3: Dict[str, float], s_open: Dict[str, float]) -> int:
    print("\n=== EXPERIMENT 3: 1-Stage Kill Gate on 50 Synthetic 40-Bit Adjacent-Coprime Cycles (a=41) ===")
    rows_syn: List[Dict[str, float]] = []
    state = 2718281828
    a = 41

    for _ in range(50):
        us: List[int] = []
        for i in range(a):
            while True:
                state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                cand = strip23(((1 << 39) + (state % (1 << 39))) | 1)
                if cand < (1 << 35):
                    continue
                if i > 0 and math.gcd(us[i - 1], cand) != 1:
                    continue
                if i == a - 1 and math.gcd(us[0], cand) != 1:
                    continue
                us.append(cand)
                break
        rows_syn.append(analyze_trajectory(us, closed=True))

    s_syn = summarize_metrics(rows_syn)
    print(
        f"  50 synthetic 40-bit cycles (a=41) | b1==0: {int(s_syn['zero_b1']):3d}/ 50 "
        f"| mean_b1={s_syn['mean_b1']:5.2f} | mean_E={s_syn['mean_e']:5.2f} | mean_F2={s_syn['mean_f']:5.2f} "
        f"| Theta={s_syn['mean_theta']:5.3f} | R_geo={s_syn['mean_r_geo']:5.2f}"
    )

    if s_syn["mean_b1"] >= 1.0 and abs(s_syn["mean_b1"] - s_open["mean_b1"]) < 0.75 * max(s_open["mean_b1"], 1.0):
        print(
            "KILL_GATE_VERDICT: SMALL_SCALE_ARTIFACT — synthetic 40-bit adjacent-coprime cycles "
            "automatically generate large-b1 / 2-simplex chords like open 40-bit 3x+1 orbits; "
            "the b1=0 cycle signal on 62 small loops is purely a small-integer artifact collapsing to Wall W3!"
        )
    else:
        print("KILL_GATE_VERDICT: SCALE_INVARIANT_SEPARATION — synthetic 40-bit cycles still differ cleanly from open 3x+1 orbits!")
    return 0


def main() -> int:
    t0 = time.perf_counter()
    e1 = run_experiment_1()
    e2, s3, s_open = run_experiment_2()
    e3 = run_experiment_3(s3, s_open)
    total_errors = e1 + e2 + e3
    elapsed = time.perf_counter() - t0
    print(f"\nSUMMARY: total_errors={total_errors}, elapsed={elapsed:.3f}s")
    return 0 if total_errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
