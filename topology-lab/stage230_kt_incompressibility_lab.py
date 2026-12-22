#!/usr/bin/env python3
"""
CORE_AXES: Time-bounded Kolmogorov (Levin-Kt) incompressibility of modular Collatz parity words; poly(a)-time inversion of Wall W3; non-classical Axiom Kt-W3.
KILL_GATE_1_STAGE: Stage 230 — if any primitive near-critical low-Kt parity composition satisfies W(v) = 0 (mod 2^b - 3^a) for a >= 12, or if empirical cycles violate L_desc = O(log a), Axiom Kt-W3 is refuted.

Stage 230 Computational Stress Test:
1. Compression-vs-modulus gap across all 62 primitive 3x+c (|c| <= 49, 3 nmid c) cycles
   and the 3 known 5x+1 cycles.
2. Adversarial search across 10 near-critical shapes (b = ceil(a * log2(3)) for a up to 66,
   so (b, a) = (105, 66)) testing 50,000+ low-Kt primitive parity compositions across
   4 generator families (Sturmian+defects, 2/3-block, morphic, short-seed PRNG).
3. Exact crossover thresholds a*(C_0) and Stage 213 Barina/G_3 (a_min = 2.056e20) margins.
"""

from __future__ import annotations

import math
import time
from typing import Dict, List, Optional, Tuple


def v2(n: int) -> int:
    """2-adic valuation of nonzero integer n."""
    return (n & -n).bit_length() - 1


def W_eval(v: Tuple[int, ...], mult: int = 3) -> int:
    """Exact evaluation W_m(v) = sum_{i=0}^{a-1} m^{a-1-i} * 2^{s_i}."""
    w = 0
    s = 0
    for k in v:
        w = w * mult + (1 << s)
        s += k
    return w


def is_primitive(v: Tuple[int, ...]) -> bool:
    """Return True iff tuple v has no proper divisor period d | len(v)."""
    a = len(v)
    if a <= 1:
        return True
    for d in range(1, a // 2 + 1):
        if a % d == 0 and v == v[:d] * (a // d):
            return False
    return True


def scan_primitive_cycles(mult: int, c_values: List[int], x_limit: int = 4000, max_steps: int = 250) -> List[Dict[str, object]]:
    """Scan accelerated mx+c dynamics for distinct canonical primitive cycles."""
    seen: Dict[Tuple[int, int, int], Dict[str, object]] = {}
    for c in c_values:
        ac = abs(c)
        for x0 in range(1, x_limit, 2):
            if math.gcd(x0, ac) != 1:
                continue
            x = x0
            trail: Dict[int, int] = {}
            xs: List[int] = []
            ks: List[int] = []
            for step in range(max_steps):
                if x in trail:
                    start = trail[x]
                    cyc_xs = xs[start:]
                    cyc_ks = tuple(ks[start:])
                    x_min = min(cyc_xs)
                    rot = cyc_xs.index(x_min)
                    cyc_xs = cyc_xs[rot:] + cyc_xs[:rot]
                    cyc_ks = cyc_ks[rot:] + cyc_ks[:rot]
                    key = (mult, c, x_min)
                    if key not in seen and is_primitive(cyc_ks):
                        a = len(cyc_ks)
                        b = sum(cyc_ks)
                        D = (1 << b) - (mult ** a)
                        W = W_eval(cyc_ks, mult=mult)
                        seen[key] = {
                            "mult": mult,
                            "c": c,
                            "x_min": x_min,
                            "a": a,
                            "b": b,
                            "D": D,
                            "W": W,
                            "v": cyc_ks,
                        }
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
    return sorted(seen.values(), key=lambda r: (int(r["mult"]), int(r["c"]), int(r["x_min"])))


def make_sturmian_candidates(a: int, b: int) -> List[Tuple[int, ...]]:
    """Generate primitive Sturmian and bounded-defect compositions of sum b, length a."""
    base = [((i + 1) * b) // a - (i * b) // a for i in range(a)]
    raw_list: List[List[int]] = [base]
    # Single-pair shifts (+1, -1)
    for i in range(a):
        for j in range(a):
            if i != j and base[j] >= 2:
                cand = base[:]
                cand[i] += 1
                cand[j] -= 1
                raw_list.append(cand)
    # Double-pair bounded defects if needed
    for i in range(min(a, 16)):
        j = (i + a // 3) % a
        if i != j and base[j] >= 3:
            cand = base[:]
            cand[i] += 2
            cand[j] -= 2
            raw_list.append(cand)
    out: List[Tuple[int, ...]] = []
    seen = set()
    for arr in raw_list:
        t = tuple(arr)
        if t not in seen and sum(t) == b and min(t) >= 1 and is_primitive(t):
            seen.add(t)
            out.append(t)
    return out


def make_block_candidates(a: int, b: int) -> List[Tuple[int, ...]]:
    """Generate 2-block and 3-block piecewise-constant primitive compositions."""
    out: List[Tuple[int, ...]] = []
    seen = set()
    q, r = divmod(b, a)
    v_prefix = tuple([q + 1] * r + [q] * (a - r))
    if sum(v_prefix) == b and min(v_prefix) >= 1 and is_primitive(v_prefix):
        seen.add(v_prefix)
        out.append(v_prefix)
    # General 2-block and 3-block sweeps with small values (1, 2, 3, 4)
    for val1 in (1, 2, 3):
        for n1 in range(1, a):
            rem = b - val1 * n1
            n2 = a - n1
            if rem < n2:
                continue
            q2, r2 = divmod(rem, n2)
            # 2-block when r2 == 0, else 3-block
            if r2 == 0:
                cand = [val1] * n1 + [q2] * n2
                for rot in (0, n1 // 2, a // 3):
                    t = tuple(cand[rot:] + cand[:rot])
                    if t not in seen and is_primitive(t):
                        seen.add(t)
                        out.append(t)
            else:
                cand = [val1] * n1 + [q2 + 1] * r2 + [q2] * (n2 - r2)
                for perm in (
                    cand,
                    [q2 + 1] * r2 + [val1] * n1 + [q2] * (n2 - r2),
                    [q2] * (n2 - r2) + [val1] * n1 + [q2 + 1] * r2,
                ):
                    t = tuple(perm)
                    if sum(t) == b and min(t) >= 1 and t not in seen and is_primitive(t):
                        seen.add(t)
                        out.append(t)
    return out


def make_morphic_candidates(a: int, b: int) -> List[Tuple[int, ...]]:
    """Generate Thue-Morse and Fibonacci-word derived compositions adjusted to sum b."""
    # Thue-Morse bits
    tm = [bin(i).count("1") & 1 for i in range(a * 2)]
    # Fibonacci word via Sturmian irrational slope phi^-2
    phi_inv2 = (3.0 - math.sqrt(5.0)) / 2.0
    fib = [int(math.floor((i + 1) * phi_inv2) - math.floor(i * phi_inv2)) for i in range(a * 2)]

    out: List[Tuple[int, ...]] = []
    seen = set()
    for bits in (tm, fib):
        for off in range(a):
            sl = bits[off : off + a]
            # Base 1 or 2, then distribute remaining (b - sum) deterministically
            arr = [1 + bit for bit in sl]
            diff = b - sum(arr)
            if diff >= 0:
                q, r = divmod(diff, a)
                arr = [x + q + (1 if i < r else 0) for i, x in enumerate(arr)]
            else:
                # Reduce 2s down to 1s starting from index 0
                need = -diff
                for i in range(a):
                    if need == 0:
                        break
                    if arr[i] > 1:
                        arr[i] -= 1
                        need -= 1
            t = tuple(arr)
            if sum(t) == b and min(t) >= 1 and t not in seen and is_primitive(t):
                seen.add(t)
                out.append(t)
    return out


def make_prng_candidates(a: int, b: int, count: int) -> List[Tuple[int, ...]]:
    """Generate `count` deterministic 32-bit LCG PRNG primitive compositions."""
    out: List[Tuple[int, ...]] = []
    # Need a-1 distinct cut points in {1, ..., b-1}
    m = b - 1
    need = a - 1
    for seed in range(1, count + 500):
        if len(out) >= count:
            break
        state = (seed * 1664525 + 1013904223) & 0xFFFFFFFF
        cuts = set()
        while len(cuts) < need:
            state = (state * 1664525 + 1013904223) & 0xFFFFFFFF
            cuts.add(1 + ((state >> 8) % m))
        pts = sorted(cuts)
        vec = [pts[0]] + [pts[i] - pts[i - 1] for i in range(1, need)] + [b - pts[-1]]
        t = tuple(vec)
        if is_primitive(t):
            out.append(t)
    return out


def run_experiment_1() -> int:
    print("=== EXPERIMENT 1: Empirical Primitive Cycles (3x+c |c|<=49 + 5x+1) ===")
    c3 = [c for c in range(-49, 50, 2) if c % 3 != 0]
    cycles_3 = scan_primitive_cycles(3, c3)
    cycles_5 = scan_primitive_cycles(5, [1])

    errors = 0
    if len(cycles_3) != 62:
        print(f"ERROR: expected 62 primitive 3x+c cycles, found {len(cycles_3)}")
        errors += 1
    if len(cycles_5) != 3:
        print(f"ERROR: expected 3 primitive 5x+1 cycles, found {len(cycles_5)}")
        errors += 1

    max_a_3 = max(int(r["a"]) for r in cycles_3)
    if max_a_3 >= 57:
        print(f"ERROR: found 3x+c cycle with a={max_a_3} >= 57")
        errors += 1

    max_gap_over_log_a = 0.0
    max_gap_row: Optional[Dict[str, object]] = None
    all_rows = cycles_3 + cycles_5
    for r in all_rows:
        mult = int(r["mult"])
        c = int(r["c"])
        x_min = int(r["x_min"])
        a = int(r["a"])
        b = int(r["b"])
        D = int(r["D"])
        W = int(r["W"])

        if x_min * D != c * W:
            print(f"ERROR: identity failed for m={mult}, c={c}, x_min={x_min}")
            errors += 1
        g = math.gcd(abs(D), abs(c))
        D_red = abs(D) // g
        c_red = abs(c) // g
        if W % D_red != 0:
            print(f"ERROR: W % D_red != 0 for m={mult}, c={c}, x_min={x_min}")
            errors += 1
        if x_min != c_red * (W // D_red):
            print(f"ERROR: x_min mismatch for m={mult}, c={c}, x_min={x_min}")
            errors += 1

        L_desc = math.log2(x_min) + math.log2(abs(c)) + math.log2(a) + (math.log2(mult) if mult != 3 else 0.0)
        M_bits = math.log2(D_red) if D_red >= 2 else 0.0
        gap = M_bits - L_desc
        r["L_desc"] = L_desc
        r["M_bits"] = M_bits
        r["D_red"] = D_red
        r["gap"] = gap
        if a >= 2:
            ratio = gap / math.log2(a)
            if ratio > max_gap_over_log_a:
                max_gap_over_log_a = ratio
                max_gap_row = r

    # Report top 8 largest-a 3x+c cycles plus all 5x+1 cycles
    top_3 = sorted(cycles_3, key=lambda r: (-int(r["a"]), -float(r["M_bits"])))[:8]
    print(f"Verified primitive cycles: 3x+c={len(cycles_3)} (max_a={max_a_3} < 57), 5x+1={len(cycles_5)}")
    print(f"Max (M_bits - L_desc) / log2(a) for a>=2: {max_gap_over_log_a:.3f} (at m={max_gap_row['mult']}, c={max_gap_row['c']}, a={max_gap_row['a']})")
    print("Representative extreme cycles:")
    for r in top_3 + cycles_5:
        print(
            f"  m={r['mult']} c={int(r['c']):+3d} x_min={int(r['x_min']):5d} a={int(r['a']):2d} b={int(r['b']):2d} "
            f"log2(D_red)={float(r['M_bits']):6.2f} L_desc={float(r['L_desc']):5.2f} gap={float(r['gap']):+6.2f}"
        )
    return errors


def run_experiment_2() -> Tuple[int, int]:
    print("\n=== EXPERIMENT 2: Adversarial Low-Kt Near-Critical Modular Search ===")
    a_values = [12, 17, 22, 27, 32, 37, 41, 48, 53, 66]
    total_tested = 0
    total_hits = 0
    errors = 0

    for a in a_values:
        b = math.ceil(a * math.log2(3))
        D = (1 << b) - (3 ** a)
        if D <= 0:
            print(f"ERROR: non-positive D at (b={b}, a={a})")
            errors += 1
            continue
        logD = math.log2(D)

        sturm = make_sturmian_candidates(a, b)
        block = make_block_candidates(a, b)
        morph = make_morphic_candidates(a, b)
        prng = make_prng_candidates(a, b, 5000)

        groups = [("sturm", sturm), ("block", block), ("morph", morph), ("prng", prng)]
        shape_count = 0
        shape_hits = 0
        max_gcd_bits = 0
        for _, cands in groups:
            for v in cands:
                shape_count += 1
                w = W_eval(v, mult=3)
                rem = w % D
                if rem == 0:
                    shape_hits += 1
                else:
                    gb = math.gcd(w, D).bit_length()
                    if gb > max_gcd_bits:
                        max_gcd_bits = gb

        total_tested += shape_count
        total_hits += shape_hits
        if shape_hits > 0:
            print(f"KILL GATE TRIGGERED: found {shape_hits} modular zeros at (b={b}, a={a})!")
            errors += 1
        print(
            f"  (b={b:3d}, a={a:2d}) log2(D)={logD:6.2f} | tested={shape_count:4d} "
            f"[sturm={len(sturm):3d}, block={len(block):3d}, morph={len(morph):2d}, prng={len(prng):4d}] "
            f"| hits={shape_hits} | max_gcd_bits={max_gcd_bits:2d}"
        )

    print(f"Total primitive low-Kt tests across 10 near-critical shapes: {total_tested} | modular hits: {total_hits}")
    if total_tested < 50000:
        print(f"ERROR: expected >= 50,000 tests, got {total_tested}")
        errors += 1
    return errors, total_tested


def run_experiment_3() -> int:
    print("\n=== EXPERIMENT 3: Asymptotic Crossover & Stage 213 G_3 / Barina Contradiction Margins ===")
    slope = math.log2(3)  # ~1.5849625
    kappa_eff = 15.3      # kappa + 1 with kappa = 14.3
    c0_list = [0, 10, 50, 100, 1000]
    print("Crossover a*(C_0) = min { a >= 2 : log2(3)*a > 15.3*log2(a) + C_0 }:")
    for c0 in c0_list:
        a = 2
        while slope * a <= kappa_eff * math.log2(a) + c0:
            a += 1
        print(f"  C_0={c0:4d} -> a* = {a:4d} (LHS={slope*a:8.2f} bits > RHS={kappa_eff*math.log2(a)+c0:8.2f} bits)")

    # Certified 2^71 + G_3 cycle length lower bound from Stage 213 / beast_a_g3_cert
    a_min = 205_632_218_873_398_596_256
    log_a = math.log2(a_min)
    upper_bits = kappa_eff * log_a + 20.0
    weak_polylog = log_a ** 2
    sublinear_poly = a_min ** 0.2
    linear_full = slope * a_min
    print(f"Barina / Stage 213 certified minimum odd length: a_min = {a_min:,} (log2(a_min) = {log_a:.3f})")
    print(f"  Upper bound L_comp = 15.3*log2(a_min) + 20      = {upper_bits:,.2f} bits")
    print(f"  Polylog Kt lower bound (log2 a_min)^2           = {weak_polylog:,.2f} bits (margin {weak_polylog / upper_bits:.2f}x)")
    print(f"  Sublinear Kt lower bound (a_min)^0.2            = {sublinear_poly:,.2f} bits (margin {sublinear_poly / upper_bits:.2f}x)")
    print(f"  Full linear Axiom Kt-W3 (log2(3)*a_min)         = {linear_full:.3e} bits (margin {linear_full / upper_bits:.3e}x)")
    return 0


def main() -> int:
    t0 = time.perf_counter()
    e1 = run_experiment_1()
    e2, _ = run_experiment_2()
    e3 = run_experiment_3()
    total_errors = e1 + e2 + e3
    elapsed = time.perf_counter() - t0
    print(f"\nSUMMARY: total_errors={total_errors}, elapsed={elapsed:.3f}s")
    return 0 if total_errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
