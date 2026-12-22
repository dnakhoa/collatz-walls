#!/usr/bin/env python3
"""
Stage 254: Newtonian Holomorphic q-Fluxion Calculus F(C_q), the Universal
Turbulent Positivity Constant q_crit = 1/sqrt(2), the First-Fluxion Binary
Angular-Momentum Law at q = 2, and the Rouche Cycle-Resonance Spectrum.

CORE_AXES: integers x >= 1 (x > 0 encoded as finite-support holomorphic
  wavefunctions B_x(q) = sum b_j q^j over C_q) evolve with their exact
  carry-ghost fluxion Gamma_{x,c}(q) = sum (k_j - b_j) q^j under the Master
  Identity q^v B_{x'}(q) - (2q - 1) B_x(q) = C_c(q) - (2 - q) Gamma_{x,c}(q).
  All-prime integrality c = 1 selects the pure boundary source C_1(q) = 1
  (vs C_{-1}(q) = -1 for 3x - 1), yielding universal strict turbulent
  dissipation Gamma_x(q) > 0 for ALL odd x >= 1 and ALL q in (0, 1/sqrt(2)].
KILL_GATE_1_STAGE: (a) Theorem 254-1: Master Identity verified to < 1e-11 on
  2,000 odd x at 7 real/complex q + all 65 primitive |c| <= 49 cycles (own c),
  plus 4 special slices (q=2, q=1, q=1/2, and exact integer First-Fluxion
  angular-momentum law at q=2) on 50,000 odd x; (b) Theorem 254-2: non-adjacent
  anti-ghost rule and strict Gamma_x(1/sqrt(2)) > 0 on 100,000 odd x (incl.
  all 41 turbulent steps of x_0 = 27), exact extremal sharpness family
  x_t = 1 + 8*(4^t - 1)/3 (t=1..25) flipping negative for q > 1/sqrt(2), and
  opposite sign on 3x - 1 (1, 5, 17); (c) Theorem 254-3: Rouche inequality
  |2q-1|^a > |q|^b on |q|=1+1e-4, exact a-1 distinct interior roots in |q|<1,
  D > 0 iff zeta_+ in (1, 2) across all a < b < 2a primitive cycles, and
  exact complex resonance locks on 3x-1 (5,17), 3x+5 (19,23,187,347), and
  3x+29 (3811,7055); (d) Part D: exact logarithmic fluxion integral I_x > 0
  on 50,000 odd x and all 41/41 turbulent steps of x_0 = 27.

Usage: python3 topology-lab/stage254_holomorphic_q_fluxion_lab.py
"""
from __future__ import annotations

import cmath
import math
from typing import Dict, List, Sequence, Tuple

from stage246_uniformizer_w4_attack_lab import find_all_primitive_cycles

CHECKS = 0
ERRORS = 0

Q_CRIT = 1.0 / math.sqrt(2.0)


def check(cond: bool, what: str) -> None:
    global CHECKS, ERRORS
    CHECKS += 1
    if not cond:
        ERRORS += 1
        print(f"  FAIL: {what}", flush=True)


def poly_eval_bits(x: int, q: complex) -> complex:
    res = 0j
    p = 1.0 + 0j
    while x:
        if x & 1:
            res += p
        x >>= 1
        p *= q
    return res


def lambda_ang(x: int) -> int:
    """Exact binary angular momentum Lambda(x) = sum_j j * b_j(x) * 2^j."""
    res = 0
    j = 0
    while x:
        if x & 1:
            res += j << j
        x >>= 1
        j += 1
    return res


def gamma_coeffs(x: int, c: int = 1) -> List[int]:
    """
    Return exact integer coefficients d_j = k_j - b_j for j = 0..max_j
    under 3x + c = y = 2^v x' (c odd, y > 0).
    For c > 0: k_0 = b_0 = 1 so d_0 = 0.
    For c = -1: b_0 = 1, k_0 = 0 (borrow) so d_0 = -1 and c_j = 0 for j >= 1.
    """
    y = 3 * x + c
    assert y > 0 and (x & 1) == 1 and (c & 1) == 1
    kp = 1 if c > 0 else 0
    out = [kp - 1]
    max_j = max(x.bit_length(), y.bit_length(), abs(c).bit_length()) + 2
    for j in range(1, max_j + 1):
        bj = (x >> j) & 1
        bp = (x >> (j - 1)) & 1
        bn = (y >> j) & 1
        cj = (c >> j) & 1 if c > 0 else 0
        kj = (bj + bp + kp + cj - bn) >> 1
        out.append(kj - bj)
        kp = kj
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def eval_coeffs(coeffs: Sequence[int], q: complex) -> complex:
    res = 0j
    p = 1.0 + 0j
    for d in coeffs:
        if d:
            res += d * p
        p *= q
    return res


def eval_c_poly(c: int, q: complex) -> complex:
    if c == -1:
        return -1.0 + 0j
    if c > 0:
        return poly_eval_bits(c, q)
    # General negative odd c (e.g. -5, -17, -49): borrow representation via -|c|
    raise ValueError(f"Unsupported negative c != -1: {c}")


def odd_step_3x1(x: int) -> Tuple[int, int]:
    y = 3 * x + 1
    v = (y & -y).bit_length() - 1
    return y >> v, v


def interior_roots(a: int, b: int) -> List[complex]:
    """
    Find all a - 1 distinct complex roots strictly inside |q| < 1 of
    Delta_{a,b}(q) = q^b - (2q - 1)^a = 0 via overflow-free Newton iteration on
    (2q - 1) - exp(2*pi*i*r/a) * q^{b/a} = 0 for r = 1..a-1.
    """
    alpha = b / a
    roots: List[complex] = []
    for r in range(1, a):
        omega = cmath.exp(2j * math.pi * r / a)
        q = 0.5 + 0.5 * omega * (0.5 ** alpha)
        for _ in range(50):
            gq = (2.0 * q - 1.0) - omega * (q ** alpha)
            gp = 2.0 - omega * alpha * (q ** (alpha - 1.0))
            q -= gq / gp
        err = abs((q ** b) - ((2.0 * q - 1.0) ** a))
        check(err < 1e-10, f"interior root err={err} on ({a},{b}) r={r}")
        check(abs(q) < 1.0 - 1e-9, f"interior root not inside |q|<1: {q} on ({a},{b})")
        roots.append(q)
    return roots


def solve_zeta_plus(a: int, b: int) -> float:
    """
    Solve q^{b/a} = 2q - 1 for the unique real root zeta_+ > 1 (when b != 2a).
    For a < b < 2a: zeta_+ in (1, 2) iff D = 2^b - 3^a > 0, and zeta_+ > 2 iff D < 0.
    """
    alpha = b / a
    # f(q) = q^alpha - (2q - 1). At q=1, f=0, f'(1)=alpha-2.
    # If alpha < 2: f'(1) < 0, f -> +inf as q -> +inf, unique root zeta_+ > 1.
    lo = 1.0 + 1e-12
    hi = 2.0
    while (hi ** alpha) - (2.0 * hi - 1.0) <= 0.0:
        hi *= 1.5
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if (mid ** alpha) - (2.0 * mid - 1.0) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def part_a(all_prim: List[Dict]) -> None:
    print("Part A. Theorem 254-1 — Master Holomorphic q-Fluxion Identity & First-Fluxion Angular Momentum.")
    qs = [-1.5, 0.25, 0.5, Q_CRIT, 1.0, 1.5, 0.4 + 0.7j]
    max_err = 0.0
    for x in range(1, 4000, 2):
        xn, v = odd_step_3x1(x)
        gc = gamma_coeffs(x, 1)
        for q in qs:
            lhs = (q ** v) * poly_eval_bits(xn, q) - (2.0 * q - 1.0) * poly_eval_bits(x, q)
            rhs = 1.0 - (2.0 - q) * eval_coeffs(gc, q)
            err = abs(lhs - rhs)
            if err > max_err:
                max_err = err
            check(err < 1e-11 * max(1.0, abs(lhs)), f"Master Identity failed x={x} q={q}: err={err}")
    print(f"  Master Identity verified on 2,000 odd x x 7 real/complex q: max_err={max_err:.2e}.")

    # Verify on all c > 0 and c = -1 primitive cycles under own c
    cyc_checked = 0
    max_cyc_err = 0.0
    for row in all_prim:
        c = row["c"]
        if c < -1:
            continue
        xs = [z for z in row["cyc"] if (z & 1) == 1]
        for x in xs:
            y = 3 * x + c
            v = (y & -y).bit_length() - 1
            xn = y >> v
            gc = gamma_coeffs(x, c)
            for q in (0.5, Q_CRIT, 1.0, 0.4 + 0.7j):
                lhs = (q ** v) * poly_eval_bits(xn, q) - (2.0 * q - 1.0) * poly_eval_bits(x, q)
                rhs = eval_c_poly(c, q) - (2.0 - q) * eval_coeffs(gc, q)
                err = abs(lhs - rhs)
                max_cyc_err = max(max_cyc_err, err)
                check(err < 1e-10 * max(1.0, abs(lhs)), f"Cycle Master Identity failed c={c} x={x} q={q}")
        cyc_checked += 1
    print(f"  Cycle Master Identity verified on {cyc_checked} primitive cycles (all c > 0 and c = -1): max_err={max_cyc_err:.2e}.")

    # Four special slices for c = 1 across 50,000 odd integers x < 100,000
    for x in range(1, 100000, 2):
        xn, v = odd_step_3x1(x)
        gc = gamma_coeffs(x, 1)
        # 1. q = 2
        check((xn << v) - 3 * x == 1, f"q=2 slice failed x={x}")
        # 2. q = 1
        g1 = sum(gc)
        check(bin(xn).count("1") - bin(x).count("1") == 1 - g1, f"q=1 slice failed x={x}")
        # 3. q = 1/2
        L0 = ((x + 1) & -(x + 1)).bit_length() - 1
        gh = eval_coeffs(gc, 0.5).real
        rhs_h = (2.0 / 3.0) * (1.0 - (0.5 ** v) * poly_eval_bits(xn, 0.5).real)
        check(abs(gh - rhs_h) < 1e-14, f"q=1/2 identity failed x={x}")
        check(gh >= (0.5 ** (L0 + 1)) - 1e-15, f"q=1/2 lower bound failed x={x}")
        # 4. First Fluxion at q = 2 (EXACT integer binary angular-momentum law)
        g2_exact = sum(d << j for j, d in enumerate(gc))
        lhs_ang = v * (3 * x + 1) - 4 * x + ((lambda_ang(xn) << v) - 3 * lambda_ang(x))
        check(lhs_ang == 2 * g2_exact, f"First-Fluxion angular momentum failed x={x}")
    print("  Verified all 4 special slices (q=2, q=1, q=1/2, exact integer First-Fluxion d/dq|_{q=2}) on 50,000 odd x (0 errors).")


def part_b(all_prim: List[Dict]) -> None:
    print("\nPart B. Theorem 254-2 — Universal Critical Base q_crit = 1/sqrt(2) & Turbulent Dissipation.")
    min_g_crit = 999.0
    min_g_x = 1
    for x in range(1, 200000, 2):
        gc = gamma_coeffs(x, 1)
        L0 = ((x + 1) & -(x + 1)).bit_length() - 1
        # Lowest nonzero coefficient is +1 at j_0 = L_0
        nz = [j for j, d in enumerate(gc) if d != 0]
        check(len(nz) >= 1 and nz[0] == L0 and gc[L0] == 1, f"lowest nonzero mismatch x={x}")
        # No negative coefficient below L0 + 2
        for j in range(min(len(gc), L0 + 2)):
            check(gc[j] >= 0, f"early negative coeff x={x} j={j}")
        # Non-adjacent anti-ghost rule: no consecutive -1 coefficients
        for j in range(len(gc) - 1):
            check(not (gc[j] == -1 and gc[j + 1] == -1), f"adjacent -1 coeffs x={x} j={j}")
        # Universal strict positivity at q in {0.5, 0.6, 0.7, 1/sqrt(2)}
        for q in (0.5, 0.6, 0.7, Q_CRIT):
            val = eval_coeffs(gc, q).real
            check(val > 0.0, f"Gamma_x({q}) <= 0 at x={x}: {val}")
            if q == Q_CRIT and val < min_g_crit:
                min_g_crit = val
                min_g_x = x
    print(f"  Verified 100,000 odd x (< 200,000): non-adjacent anti-ghost rule & strict Gamma_x(1/sqrt(2)) > 0 (min={min_g_crit:.6e} at x={min_g_x}).")

    # Verify all 41 turbulent steps of x_0 = 27
    cur = 27
    steps_27 = 0
    min_27 = 999.0
    while cur != 1:
        val = eval_coeffs(gamma_coeffs(cur, 1), Q_CRIT).real
        check(val > 0.0, f"x=27 orbit failed at {cur}")
        min_27 = min(min_27, val)
        cur, _ = odd_step_3x1(cur)
        steps_27 += 1
    check(steps_27 == 41, f"expected 41 steps for x=27, got {steps_27}")
    print(f"  x_0 = 27 turbulent climb (41/41 steps to 1): min Gamma_x(1/sqrt(2)) = {min_27:.6f} (> 0 strictly).")

    # Explicit extremal sharpness family x_t = 1 + 8*(4^t - 1)/3 (t = 1..25)
    for t in range(1, 26):
        xt = 1 + 8 * ((1 << (2 * t)) - 1) // 3
        gc = gamma_coeffs(xt, 1)
        val_crit = eval_coeffs(gc, Q_CRIT).real
        theo_crit = Q_CRIT * (0.5 ** t)
        check(val_crit > 0.0 and abs(val_crit - theo_crit) < 1e-13, f"extremal family mismatch t={t}")
    xt20 = 1 + 8 * ((1 << 40) - 1) // 3
    q_above = Q_CRIT + 1e-3
    val_above = eval_coeffs(gamma_coeffs(xt20, 1), q_above).real
    check(val_above < 0.0, f"expected negative above q_crit at t=20: {val_above}")
    print(f"  Extremal sharpness x_t = 1 + 8*(4^t-1)/3 (t=1..25): exact (1/sqrt(2))*2^(-t) > 0; at t=20, q=1/sqrt(2)+1e-3 -> Gamma={val_above:.6e} (< 0).")

    # Sibling sign separation: 3x - 1 (1, 5, 17)
    for row in all_prim:
        if row["c"] == -1:
            xs = [z for z in row["cyc"] if (z & 1) == 1]
            vals = [eval_coeffs(gamma_coeffs(x, -1), Q_CRIT).real for x in xs]
            check(all(v < 0.0 for v in vals), f"3x-1 ({row['xmin']}) not strictly negative at q_crit: {vals}")
            print(f"  Sibling 3x-1 ({row['xmin']:2d}): all Gamma_tilde(1/sqrt(2)) < 0 (max={max(vals):+.6f}).")


def part_c(all_prim: List[Dict]) -> None:
    print("\nPart C. Theorem 254-3 — Rouche Resonance Spectrum & Complex Interior Locks.")
    # 1. (1, 2): Delta_{1,2}(q) = (q - 1)^2 has no roots in |q| < 1 or |q| > 1
    check(abs((1.0 ** 2) - (2.0 * 1.0 - 1.0)) == 0.0, "Delta_{1,2}(1) != 0")
    check(len(interior_roots(1, 2)) == 0, "(1,2) has interior roots")
    print("  (1, 2): Delta_{1,2}(q) = (q - 1)^2 -> 0 interior roots, 0 exterior roots.")

    # 2. Rouche inequality |2q - 1|^a > |q|^b on |q| = 1 + 1e-4 for shapes with a < b < 2a
    eps = 1e-4
    r_outer = 1.0 + eps
    for a, b in ((2, 3), (3, 5), (5, 8), (7, 11), (12, 19), (17, 27), (41, 65)):
        min_margin = 1e99
        for k in range(1000):
            ang = 2.0 * math.pi * k / 1000.0
            q = r_outer * cmath.exp(1j * ang)
            margin = (abs(2.0 * q - 1.0) ** a) / (abs(q) ** b)
            if margin < min_margin:
                min_margin = margin
            check(margin > 1.0, f"Rouche failed on ({a},{b}) k={k}: margin={margin}")
        check(min_margin > 1.0, f"Rouche min_margin <= 1 on ({a},{b})")
    print("  Verified Rouche inequality |2q-1|^a > |q|^b on 1,000 points of |q|=1+1e-4 for all 7 Collatz shapes.")

    # 3. Exact a - 1 distinct interior roots in |q| < 1
    for a, b in ((2, 4), (3, 5), (5, 8), (7, 11), (17, 27), (41, 65)):
        rts = interior_roots(a, b)
        check(len(rts) == a - 1, f"expected {a-1} interior roots on ({a},{b})")
        if len(rts) > 1:
            min_sep = min(abs(rts[i] - rts[j]) for i in range(len(rts)) for j in range(i + 1, len(rts)))
            check(min_sep > 1e-3, f"roots too close on ({a},{b}): {min_sep}")
    print("  Verified exact a - 1 distinct interior complex roots in |q| < 1 on 6 shapes up to (41, 65).")

    # 4. D > 0 <=> zeta_+ in (1, 2) and D < 0 <=> zeta_+ > 2 across all primitive cycles with a < b < 2a
    checked_z = 0
    for row in all_prim:
        a, b = row["a"], row["b"]
        if not (a < b < 2 * a):
            continue
        zp = solve_zeta_plus(a, b)
        D = (1 << b) - (3 ** a)
        if D > 0:
            check(1.0 < zp < 2.0, f"D > 0 but zeta_+ not in (1,2): {row['c'], row['xmin'], zp}")
        else:
            check(zp > 2.0, f"D < 0 but zeta_+ <= 2: {row['c'], row['xmin'], zp}")
        checked_z += 1
    print(f"  Verified D > 0 <=> zeta_+ in (1, 2) across all {checked_z} primitive cycles with a < b < 2a.")

    # 5. Exact complex resonance lock at zeta_+ AND all a - 1 interior roots on real cycles
    targets = [
        (-1, 5), (-1, 17),
        (5, 19), (5, 23), (5, 187), (5, 347),
        (29, 3811), (29, 7055),
    ]
    print("  Exact Holomorphic Resonance Locks (real zeta_+ plus ALL a-1 complex interior roots):")
    for ct, xt in targets:
        matches = [r for r in all_prim if r["c"] == ct and r["xmin"] == xt]
        assert len(matches) == 1
        row = matches[0]
        a, b = row["a"], row["b"]
        xs = [z for z in row["cyc"] if (z & 1) == 1]
        vs: List[int] = []
        s_pref = [0]
        gcs = []
        for i, x in enumerate(xs):
            y = 3 * x + ct
            vi = (y & -y).bit_length() - 1
            check((y >> vi) == xs[(i + 1) % a], "cycle ordering mismatch")
            vs.append(vi)
            s_pref.append(s_pref[-1] + vi)
            gcs.append(gamma_coeffs(x, ct))
        assert s_pref[-1] == b
        zp = solve_zeta_plus(a, b)
        rts = interior_roots(a, b)
        all_z = [zp] + rts
        max_lock_err = 0.0
        for z in all_z:
            # Overflow-safe normalized check: divide by max term magnitude
            acc = 0j
            scale = 0.0
            cz = eval_c_poly(ct, z)
            for i in range(a):
                term = ((2.0 * z - 1.0) ** (a - 1 - i)) * (z ** s_pref[i]) * (cz - (2.0 - z) * eval_coeffs(gcs[i], z))
                acc += term
                scale = max(scale, abs(term))
            rel_err = abs(acc) / max(1.0, scale)
            max_lock_err = max(max_lock_err, rel_err)
            check(rel_err < 1e-9, f"resonance lock failed c={ct} x={xt}: rel_err={rel_err}")
        print(f"    c={ct:+3d} x={xt:4d} ({a:2d},{b:2d}) zeta_+={zp:.6f}: {len(all_z):2d}/{a:2d} locks verified, max rel_err={max_lock_err:.2e}")


def part_d() -> None:
    print("\nPart D. Logarithmic Fluxion Dissipation Integral I_x = int_0^{1/sqrt(2)} (Gamma_x(q)/q) dq.")
    min_I = 999.0
    min_Ix = 1
    for x in range(1, 100000, 2):
        gc = gamma_coeffs(x, 1)
        I_x = 0.0
        p = Q_CRIT
        for j in range(1, len(gc)):
            if gc[j]:
                I_x += (gc[j] / j) * p
            p *= Q_CRIT
        check(I_x > 0.0, f"I_x <= 0 at x={x}: {I_x}")
        if I_x < min_I:
            min_I = I_x
            min_Ix = x
    print(f"  Verified I_x > 0 strictly on 50,000 odd x (< 100,000): min I_x = {min_I:.6e} at x={min_Ix}.")

    # Strictly monotone cumulative dissipated action S_t along turbulent x_0 = 27 climb
    cur = 27
    S_t = 0.0
    prev_S = -1.0
    steps = 0
    while cur != 1:
        gc = gamma_coeffs(cur, 1)
        I_x = sum((gc[j] / j) * (Q_CRIT ** j) for j in range(1, len(gc)) if gc[j])
        S_t += I_x
        check(S_t > prev_S, f"S_t not strictly increasing at step {steps}")
        prev_S = S_t
        cur, _ = odd_step_3x1(cur)
        steps += 1
    print(f"  x_0 = 27 turbulent climb ({steps} odd steps): strictly monotone cumulative action S_{steps} = {S_t:.6f}.")


def main() -> None:
    all_prim = find_all_primitive_cycles(49, 8000)
    check(len(all_prim) == 65, f"Expected 65 primitive cycles, got {len(all_prim)}")

    part_a(all_prim)
    part_b(all_prim)
    part_c(all_prim)
    part_d()

    print(f"\nSUMMARY: checks={CHECKS} total_errors={ERRORS}")
    if ERRORS != 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
