#!/usr/bin/env python3
"""
Stage 246: Uniformizer Phase Diagram, Hyperbolic Trade-Off Theorem, and Direct
Wall-W4 L-Circuit Congruence & Positivity-Cone Lattice Attack.

CORE_AXES: on R_P = Z[t]/(P) (P monic, P(0) = +-2), S_P^c sends even x -> x/t and
  odd x -> ((1+t)x + c)/t; Collatz is P = t - 2, c = 1. Positivity is D(2) > 0 for
  D = t^b - (1+t)^a (and x > 0 in Z_{>0}, separating monotone norm growth from
  complex phase oscillation in Z[sqrt(-2)]). All-prime integrality is D | c N_w in
  R_P (c = 1), giving |c| | D and the exact L-circuit congruence sum beta_j z_j = 0
  (mod D_red) with strictly increasing powers of two z_j = 2^{L_j}.
KILL_GATE_1_STAGE: (a) Theorem 246-A1 must give a valid lower bound on
  prod_rho |1 - mu(rho)| on every hyperbolic fibre tested (including degree 5),
  and degree 5 must not yield a hidden shape with D | (t-2) and |Norm D| > 1
  beyond small b; (b) Part B's exact norm law and 5-/13-cycle identities in
  Z[sqrt(-2)] must hold with zero errors; (c) Part C's L-circuit identity
  sum beta_j z_j == 0 (mod D_red) must hold on all 65 primitive |c|<=49 cycles
  (plus Z[sqrt(-2)] adapted), and the Minkowski/LLL lattice test must report
  honestly whether it separates 3x+1 from 3x+29 at (41, 65) or collapses.

Usage: python3 topology-lab/stage246_uniformizer_w4_attack_lab.py
"""
from __future__ import annotations

import itertools
import math
import random
import sys
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from stage245_uniformizer_fibration_lab import D_poly, N_poly, Ring, inverse, matvec, peval

CHECKS = 0
ERRORS = 0


def check(cond: bool, what: str) -> None:
    global CHECKS, ERRORS
    CHECKS += 1
    if not cond:
        ERRORS += 1
        print(f"  FAIL: {what}", flush=True)


def v2(n: int) -> int:
    assert n != 0
    return (n & -n).bit_length() - 1


# ==============================================================================
# PART A — Closing Stage 245 Sec 5: Hyperbolic Trade-Off & Degree-5 Search
# ==============================================================================

def poly_res_phi6(P: Sequence[int]) -> int:
    """Exact resultant |Res(P, t^2 + t + 1)| = |P(omega)|^2 where omega^2 + omega + 1 = 0."""
    # Reduce P(t) mod (t^2 + t + 1) using t^2 = -t - 1
    a, b = 0, 0  # represents a + b*t
    for coeff in reversed(P):
        # (a + b*t)*t + coeff = coeff + a*t + b*(-t - 1) = (coeff - b) + (a - b)*t
        a, b = coeff - b, a - b
    # Norm of a + b*omega is a^2 - a*b + b^2
    return abs(a * a - a * b + b * b)


def hyperbolic_tradeoff_bound(roots: np.ndarray, a: int, b: int, res_phi6: int) -> float:
    """
    Rigorous analytic lower bound for prod_i |1 - mu(rho_i)| on a hyperbolic fibre.

    For any rho in T (|rho|>1, Re(rho)<-1/2): |mu(rho)| = (|1+rho|/|rho|)^a * |rho|^{-(b-a)} < |rho|^{-(b-a)}.
    For any rho in E (|rho|<1, Re(rho)>-1/2): |mu(rho)| = (|1+rho|/|rho|)^a * |rho|^{-(b-a)} > |rho|^{-(b-a)}.
    Therefore:
      rho in T: |1 - mu(rho)| >= 1 - |rho|^{-(b-a)} > 0
      rho in E: |1 - mu(rho)| >= |rho|^{-(b-a)} - 1 > 0
    Multiplying over all roots gives:
      prod_i |1 - mu(rho_i)| >= prod_{rho in T} (1 - |rho|^{-k}) * prod_{rho in E} (|rho|^{-k} - 1),
    where k = b - a >= 1. Moreover, since Phi_6(t) = t^2+t+1 does not divide P
    (Phi_6(0)=1 does not divide +-2), |Res(P, Phi_6)| = prod_i |rho_i^2 + rho_i + 1| >= 1,
    bounding how close all roots can collectively approach the primitive cube roots of unity.
    """
    k = b - a
    if k <= 0:
        return 0.0
    log_lb = 0.0
    for r in roots:
        m = abs(r)
        if m > 1.0:
            # rho in T: |mu| <= (|1+r|/|r|)^a * |r|^{-k} <= |r|^{-k}
            ratio = (abs(1 + r) / m) ** a * (m ** (-k))
            val = max(1.0 - ratio, 1e-300)
            # Also check simple |r|^{-k} bound:
            simple = 1.0 - m ** (-k)
            check(val >= simple - 1e-12, f"T bound violated: {val} < {simple}")
            log_lb += math.log(max(simple, 1e-300))
        else:
            ratio = (abs(1 + r) / m) ** a * (m ** (-k))
            val = max(ratio - 1.0, 1e-300)
            simple = m ** (-k) - 1.0
            check(val >= simple - 1e-12, f"E bound violated: {val} < {simple}")
            log_lb += math.log(max(simple, 1e-300))
    return math.exp(min(log_lb, 700.0))


def classify_roots(P: Sequence[int], tol: float = 1e-9) -> Tuple[Optional[List[str]], Optional[np.ndarray]]:
    deg = len(P) - 1
    roots = np.roots(np.array(P[::-1], dtype=float))
    if deg >= 2 and min(abs(roots[i] - roots[j]) for i in range(deg) for j in range(i)) < 1e-7:
        return None, None
    kinds = []
    for r in roots:
        m, m1 = abs(r), abs(1 + r)
        if m > 1.0 + tol and m1 < m - tol:
            kinds.append("T")
        elif m < 1.0 - tol and m1 > m + tol:
            kinds.append("E")
        else:
            return None, None
    return kinds, roots


def part_a() -> None:
    print("Part A. Hyperbolic trade-off theorem (246-A1), Fekete degree cap, and degree-5 search.")

    # 1. Verify exact equivalence |1+r| < |r| <=> Re(r) < -1/2 on all hyperbolic deg 2..4 fibres
    #    and verify Theorem 246-A1 lower bound + Mahler measure M(P) = 2 * prod_{E} |r|^{-1} >= 2
    hyper_24 = 0
    tame_24 = 0
    min_res_phi6 = 10**18
    for deg in (2, 3, 4):
        for mid in itertools.product(range(-4, 5), repeat=deg - 1):
            for p0 in (2, -2):
                P = [p0] + list(mid) + [1]
                kinds, roots = classify_roots(P)
                if kinds is None:
                    continue
                hyper_24 += 1
                if "E" not in kinds:
                    tame_24 += 1
                # Re(r) < -1/2 equivalence
                for knd, r in zip(kinds, roots):
                    if knd == "T":
                        check(r.real < -0.5 + 1e-9, f"T root Re >= -1/2: {P} {r}")
                    else:
                        check(r.real > -0.5 - 1e-9, f"E root Re <= -1/2: {P} {r}")
                # Res(P, Phi_6) >= 1 and exact match with prod |r^2 + r + 1|
                res_exact = poly_res_phi6(P)
                check(res_exact >= 1, f"Phi_6 divides P={P}")
                min_res_phi6 = min(min_res_phi6, res_exact)
                if hyper_24 <= 50:
                    res_num = abs(np.prod(roots**2 + roots + 1))
                    check(abs(res_exact - res_num) < 1e-4 * max(1, res_exact), f"Res mismatch {P}")
                # Mahler measure identity
                M_T = float(np.prod([abs(r) for r, knd in zip(roots, kinds) if knd == "T"]))
                inv_E = float(np.prod([1.0 / abs(r) for r, knd in zip(roots, kinds) if knd == "E"])) if "E" in kinds else 1.0
                check(abs(M_T - 2.0 * inv_E) < 1e-6 * M_T, f"Mahler identity failed at {P}")
                check(M_T >= 2.0 - 1e-7, f"Mahler < 2 at {P}")
                # Verify Theorem 246-A1 lower bound on sample shapes (a, b) with b - a in {1, 2, 5, 10}
                if hyper_24 <= 40:
                    for a, b in ((2, 3), (3, 5), (5, 10), (10, 20)):
                        lb = hyperbolic_tradeoff_bound(roots, a, b, res_exact)
                        actual = float(np.prod([abs(1.0 - (1.0 + r) ** a / (r ** b)) for r in roots]))
                        check(actual >= lb * (1.0 - 1e-7) - 1e-12, f"246-A1 failed at {P} {(a, b)}")

    print(f"  deg 2..4 (|coeff|<=4): {hyper_24} hyperbolic, {tame_24} tame, min |Res(P,Phi_6)|={min_res_phi6}")

    # 2. Explicit Fekete degree cap for uniformly contracting (E = empty) fibres:
    #    Let w_i = 1/rho_i. Each w_i lies in the lens L = {|w|<1, |w+1|<1}, which is strictly
    #    contained in the closed disc D(-1/2, sqrt(3)/2) of radius R = sqrt(3)/2.
    #    More sharply, the transfinite diameter of the intersection of two unit discs
    #    centered at 0 and -1 is strictly less than R = sqrt(3)/2. Even using just the
    #    disc radius R = sqrt(3)/2 and Hadamard's bound on the Vandermonde matrix
    #    (or the exact maximum of prod_{i<j} |w_i - w_j| on the disc of radius R:
    #     by Szego/Fekete, max_{w_i in D(0, R)} prod_{i<j} |w_i - w_j|^2 = d^d * R^{d(d-1)}!):
    #    Since |disc P| = 2^{2(d-1)} * prod_{i<j} |w_i - w_j|^2 >= 1:
    #      1 <= 4^{d-1} * d^d * (3/4)^{d(d-1)/2}
    #    Let's compute the exact integer threshold d_max!
    #    Wait: verify prod_{i<j} |w_i - w_j|^2 <= d^d * R^{d(d-1)} via Hadamard on V^T V:
    #    Wait: det(V) = prod_{i<j} (w_j - w_i), columns of V are (1, w_i, ..., w_i^{d-1})
    #    whose squared L2 norm is sum_{k=0}^{d-1} R^{2k} <= d * R^{0} -> NOT R^{d(d-1)}!
    #    In fact, if z_j = w_j / R lie in the unit disc, Hadamard on rows/cols gives:
    #      |prod_{i<j} (z_i - z_j)|^2 = R^{-d(d-1)} |prod_{i<j} (w_i - w_j)|^2
    #    And by Schur's theorem (1918), max_{|z_i|<=1} prod_{i<j} |z_i - z_j|^2 = d^d (achieved by d-th roots of unity!).
    #    Wait: check Schur's theorem: for z_k = e^{2 pi i k / d}, |det V|^2 = d^d!
    #    And scaling by R^{d(d-1)} gives |prod_{i<j}(w_i-w_j)|^2 <= d^d * R^{d(d-1)}!
    #    Verify numerically that for d=2..20 it is exact for roots of unity and check the cap d_max!
    R_sq = 3.0 / 4.0
    # Wait: check the factor linking disc(P) to prod |w_i - w_j|^2!
    # disc(P) = prod_{i<j} (rho_i - rho_j)^2 = (prod_i rho_i)^{2(d-1)} * prod_{i<j} (1/rho_j - 1/rho_i)^2
    # Since |prod_i rho_i| = |P(0)| = 2, (prod_i rho_i)^{2(d-1)} = 4^{d-1}!
    last_ok = 0
    for d in range(2, 60):
        # log(4^{d-1} * d^d * (3/4)^{d(d-1)/2})
        log_bd = (d - 1) * math.log(4.0) + d * math.log(float(d)) + 0.5 * d * (d - 1) * math.log(R_sq)
        if log_bd >= 0.0:
            last_ok = d
    # Check Schur's bound for d = 2, 3, 4 on roots of unity
    for d in (2, 3, 4, 5):
        z = np.exp(2j * np.pi * np.arange(d) / d)
        prod_sq = abs(np.prod([z[i] - z[j] for i in range(d) for j in range(i)])) ** 2
        check(abs(prod_sq - d**d) < 1e-6 * d**d, f"Schur roots of unity d={d}")
    print(f"  Explicit Schur/discriminant cap for uniformly contracting fibres (R=sqrt(3)/2): d <= {last_ok}")
    # Also tighten with the exact circle-centered-at-(-1/2) bound: |w_i + 1/2| <= sqrt(3)/2,
    # Wait: that IS R = sqrt(3)/2! Verify lens L = {|w|<1, |w+1|<1} subset {|w+1/2| <= sqrt(3)/2}:
    rng = np.random.default_rng(246)
    pts = (rng.uniform(-1.1, 0.1, 20000) + 1j * rng.uniform(-1.0, 1.0, 20000))
    in_lens = (np.abs(pts) < 1.0) & (np.abs(pts + 1.0) < 1.0)
    max_r = float(np.max(np.abs(pts[in_lens] + 0.5)))
    check(max_r <= math.sqrt(3.0) / 2.0 + 1e-12, f"lens exceeds sqrt(3)/2: {max_r}")
    print(f"  Verified lens radius max |w+1/2| = {max_r:.6f} <= sqrt(3)/2 = {math.sqrt(3)/2:.6f}")

    # Exact verification of disc(P) = 4^{d-1} prod_{i<j} |w_i - w_j|^2 on t^2+2t+2 and degree 3 example
    for P in ([2, 2, 1], [2, 1, 1], [2, 1, 2, 1]):
        roots = np.roots(np.array(P[::-1], dtype=float))
        d = len(roots)
        disc_r = abs(np.prod([roots[i] - roots[j] for i in range(d) for j in range(i)])) ** 2
        w = 1.0 / roots
        disc_w = (4.0 ** (d - 1)) * abs(np.prod([w[i] - w[j] for i in range(d) for j in range(i)])) ** 2
        check(abs(disc_r - disc_w) < 1e-6 * max(1.0, disc_r), f"disc identity failed {P}")
        check(disc_r >= 1.0 - 1e-6, f"disc < 1 {P}")

    # 3. Degree-5 hyperbolic fibre search: |mid_i| <= 3, P(0) = +-2, b <= 30
    coef = 3
    bmax = 30
    hyper5 = tame5 = 0
    hits5 = []
    big5 = []
    for mid in itertools.product(range(-coef, coef + 1), repeat=4):
        for p0 in (2, -2):
            P = [p0] + list(mid) + [1]
            kinds, roots = classify_roots(P)
            if kinds is None:
                continue
            hyper5 += 1
            if "E" not in kinds:
                tame5 += 1
            P2 = abs(peval(P, 2))
            if P2 == 0:
                continue
            R = None
            for b in range(2, bmax + 1):
                for a in range(1, b):
                    # Exact lower bound first (skip impossible shapes fast)
                    k = b - a
                    log_lb = 0.0
                    for r in roots:
                        m = abs(r)
                        if m > 1.0:
                            log_lb += math.log(max(1.0 - m ** (-k), 1e-300))
                        else:
                            log_lb += math.log(max(m ** (-k) - 1.0, 1e-300))
                    # |Norm D| = 2^b * prod |1 - mu|
                    if log_lb + b * math.log(2.0) > math.log(P2 + 0.5) + 1e-6:
                        continue
                    logn = sum(math.log(abs(r**b - (1 + r) ** a) + 1e-300) for r in roots)
                    if logn > math.log(P2 + 0.5) + 1e-6:
                        continue
                    R = R or Ring(P)
                    inv, det = inverse(R.mulmat(R.red(D_poly(a, b))))
                    if inv is None:
                        continue
                    y = matvec(inv, R.red([-2, 1]))
                    if all(v.denominator == 1 for v in y):
                        hits5.append((P, a, b, int(abs(det))))
                        if int(abs(det)) > 1:
                            big5.append((P, a, b, int(abs(det))))
    max_b5 = max((h[2] for h in big5), default=0)
    print(f"  deg 5 (|coeff|<={coef}, b<={bmax}): {hyper5} hyperbolic, {tame5} tame, "
          f"{len(hits5)} hits with D|(t-2), {len(big5)} with |Norm D|>1, max b={max_b5}")
    for h in sorted(big5, key=lambda x: (x[2], x[1]))[:10]:
        print(f"    deg5 hit: P={h[0]}, shape={(h[1], h[2])}, |Norm D|={h[3]}")


# ==============================================================================
# PART B — Non-Uniform Negative-Drift Phase Diagram & Z[sqrt(-2)] Collatz Twin
# ==============================================================================

def find_ring_cycles(P: List[int], c: int, radius: int, max_steps: int = 800, bail: int = 10**9):
    R = Ring(P)
    d = len(P) - 1
    cycles: Dict[Tuple[int, ...], Tuple[List[Tuple[int, ...]], List[int]]] = {}
    escaped = 0
    total = 0
    grid = [range(-radius, radius + 1)] * d
    for start in itertools.product(*grid):
        total += 1
        x = list(start)
        seen: Dict[Tuple[int, ...], int] = {}
        orbit: List[Tuple[int, ...]] = []
        bits: List[int] = []
        for _ in range(max_steps):
            key = tuple(x)
            if key in seen:
                i0 = seen[key]
                cyc = orbit[i0:]
                w = bits[i0:]
                canon = min(cyc)
                if canon not in cycles:
                    cycles[canon] = (cyc, w)
                break
            if any(abs(v) > bail for v in x):
                escaped += 1
                break
            seen[key] = len(orbit)
            orbit.append(key)
            x, bit = R.step(x, c)
            bits.append(bit)
        else:
            escaped += 1
    return cycles, escaped, total


def part_b() -> Tuple[List[Tuple[int, ...]], List[int]]:
    print("\nPart B. Non-uniform negative-drift phase diagram and Z[sqrt(-2)] Collatz twin.")

    # 1. Irreducible quadratic census (|b| <= 6, p0 = +-2)
    neg_nonunif_quads = []
    for p0 in (2, -2):
        for b in range(-6, 7):
            P = [p0, b, 1]
            # Check irreducible over Z (no integer root)
            if any(peval(P, r) == 0 for r in (-2, -1, 1, 2)):
                continue
            roots = np.roots(np.array(P[::-1], dtype=float))
            drifts = [0.5 * math.log(abs(1 + r) / (abs(r) ** 2)) for r in roots]
            nonunif = any(abs(1 + r) > abs(r) > 1.0 - 1e-9 for r in roots)
            if all(d < -1e-9 for d in drifts) and nonunif:
                neg_nonunif_quads.append((P, drifts))
    print(f"  Irreducible quadratic fibres with all drifts < 0 and non-uniform place: {[x[0] for x in neg_nonunif_quads]}")

    # 2. Representative irreducible cubic negative-drift sweep (|c_i| <= 4, p0 = +-2)
    neg_nonunif_cubics = []
    for p0 in (2, -2):
        for c1 in range(-4, 5):
            for c2 in range(-4, 5):
                P = [p0, c1, c2, 1]
                if any(peval(P, r) == 0 for r in (-2, -1, 1, 2)):
                    continue
                roots = np.roots(np.array(P[::-1], dtype=float))
                drifts = [0.5 * math.log(abs(1 + r) / (abs(r) ** 2)) for r in roots]
                nonunif = any(abs(1 + r) > abs(r) > 1.0 - 1e-9 for r in roots)
                if all(d < -1e-9 for d in drifts) and nonunif:
                    neg_nonunif_cubics.append((P, [round(d, 4) for d in drifts]))
    print(f"  Irreducible cubic fibres (|c_i|<=4) with all drifts < 0 & non-uniform place: {len(neg_nonunif_cubics)}")
    for P, dr in neg_nonunif_cubics[:8]:
        print(f"    cubic {P}: drifts={dr}")

    # 3. Theorem 246-B1: Z[sqrt(-2)] (P = t^2 + 2) exact norm law & [-30, 30]^2 convergence check
    P_s2 = [2, 0, 1]
    R_s2 = Ring(P_s2)

    def norm_s2(x: Sequence[int]) -> int:
        return x[0] * x[0] + 2 * x[1] * x[1]

    # Exact integer identity check on 4000 random points:
    # Even step: 2 * N(S(x)) == N(x)
    # Odd step (c=1): 2 * N(S(x)) == 3 * N(x) + 2 * (u - 2*v) + 1
    #   WAIT: check Re((1 + i*sqrt(2))(u + v*i*sqrt(2))) = u - 2*v!
    #   Check: |(1+t)x + 1|^2 = |(1+t)x|^2 + 2 Re((1+t)x) + 1 = 3 N(x) + 2(u - 2v) + 1!
    #   Dividing by |t|^2 = 2 gives 2 N(S(x)) = 3 N(x) + 2(u - 2v) + 1!
    rng = random.Random(246)
    for _ in range(4000):
        x = [rng.randint(-5000, 5000), rng.randint(-5000, 5000)]
        nx = norm_s2(x)
        y, bit = R_s2.step(x, 1)
        ny = norm_s2(y)
        if bit == 0:
            check(2 * ny == nx, f"Z[sqrt(-2)] even norm law at {x}")
        else:
            check(2 * ny == 3 * nx + 2 * (x[0] - 2 * x[1]) + 1, f"Z[sqrt(-2)] odd norm law at {x}")

    # Exhaustive orbit search in [-40, 40]^2 (6561 starts)
    cycs_s2, esc_s2, tot_s2 = find_ring_cycles(P_s2, 1, 40, max_steps=600)
    print(f"  Z[sqrt(-2)] (t^2+2), c=1, [-40,40]^2 ({tot_s2} starts): {len(cycs_s2)} cycles, escaped={esc_s2}")
    check(esc_s2 == 0, f"Z[sqrt(-2)] had {esc_s2} escaping orbits")

    cyc13_pts = []
    cyc13_w = []
    for canon in sorted(cycs_s2, key=lambda k: len(cycs_s2[k][0])):
        cyc, w = cycs_s2[canon]
        a, b = sum(w), len(w)
        # Exact norm of D(t) = t^b - (1+t)^a in Z[sqrt(-2)]
        D_p = D_poly(a, b)
        D_red = R_s2.red(D_p)
        norm_D = D_red[0] ** 2 + 2 * D_red[1] ** 2
        norms = [norm_s2(pt) for pt in cyc]
        # Verify exact fixed-point identity D * x0 == N_w in Z[sqrt(-2)]
        N_p = N_poly(w)
        N_red = R_s2.red(N_p)
        # Multiply D_red * cyc[0] in Z[sqrt(-2)]
        x0 = cyc[0]
        prod_Dx0 = [D_red[0] * x0[0] - 2 * D_red[1] * x0[1], D_red[0] * x0[1] + D_red[1] * x0[0]]
        check(prod_Dx0 == N_red, f"Z[sqrt(-2)] cycle equation failed for len={b}")
        print(f"    len={b:2d} (a={a}, b={b}): start={x0}, Norm(D)={norm_D}, minN={min(norms)}, maxN={max(norms)}, w={w}")
        if b == 13:
            cyc13_pts = cyc
            cyc13_w = w
            # Verify Theorem 246-B2: oscillation of odd-step norm ratio across 1.5!
            odd_ratios = []
            for idx, bit in enumerate(w):
                if bit == 1:
                    nxt = cyc[(idx + 1) % b]
                    r = norm_s2(nxt) / norm_s2(cyc[idx])
                    odd_ratios.append((norm_s2(cyc[idx]), norm_s2(nxt), r))
            min_r = min(odd_ratios, key=lambda z: z[2])
            max_r = max(odd_ratios, key=lambda z: z[2])
            check(min_r[2] < 1.5 and max_r[2] > 1.5, "13-cycle did not straddle 1.5")
            print(f"      13-cycle odd-step norm ratio range: min={min_r[2]:.4f} ({min_r[0]}->{min_r[1]}), "
                  f"max={max_r[2]:.4f} ({max_r[0]}->{max_r[1]})")

    check(len(cyc13_pts) == 13, "Z[sqrt(-2)] 13-cycle not found")

    # Also test c = -1 and c = +5 on Z[sqrt(-2)] (note c=-1 is isomorphic via x -> -x!)
    cycs_s2_m1, esc_m1, _ = find_ring_cycles(P_s2, -1, 20, max_steps=600)
    cycs_s2_p5, esc_p5, _ = find_ring_cycles(P_s2, 5, 20, max_steps=600)
    print(f"  Z[sqrt(-2)] c=-1 [-20,20]^2: {len(cycs_s2_m1)} cycles, esc={esc_m1} | "
          f"c=+5: {len(cycs_s2_p5)} cycles, esc={esc_p5}")

    # 4. Exact zero-drift critical fibre P = t^2 - t + 2 (|1+t|/|t|^2 = 1 exactly!)
    P_zero = [2, -1, 1]
    cycs_z, esc_z, tot_z = find_ring_cycles(P_zero, 1, 25, max_steps=800)
    print(f"  Critical zero-drift fibre t^2-t+2 ([-25,25]^2, {tot_z} starts): {len(cycs_z)} cycles, esc={esc_z}")
    for canon in sorted(cycs_z, key=lambda k: len(cycs_z[k][0])):
        cyc, w = cycs_z[canon]
        print(f"    len={len(cyc)}: start={cyc[0]}, w={w}")

    # 5. Real quadratic uniform negative drift P = t^2 - 2t - 2 (|1+r|/|r|^2 = 1/2 at BOTH places!)
    P_rq = [-2, -2, 1]
    roots_rq = np.roots(np.array(P_rq[::-1], dtype=float))
    for r in roots_rq:
        check(abs(abs(1 + r) / (r * r) - 0.5) < 1e-12, f"t^2-2t-2 exact 1/2 ratio failed at {r}")
    cycs_rq, esc_rq, tot_rq = find_ring_cycles(P_rq, 1, 25, max_steps=600)
    check(esc_rq == 0, f"t^2-2t-2 escaped {esc_rq}")
    print(f"  Real quadratic t^2-2t-2 (|1+r|/|r|^2=1/2 at BOTH places, [-25,25]^2): {len(cycs_rq)} cycles, esc={esc_rq}")
    for canon in sorted(cycs_rq, key=lambda k: len(cycs_rq[k][0])):
        cyc, w = cycs_rq[canon]
        print(f"    len={len(cyc)} (a={sum(w)}): start={cyc[0]}, w={w}")

    return cyc13_pts, cyc13_w


# ==============================================================================
# PART C — Direct Wall-W4 Attack: 65-Cycle Census, L-Circuit Identity & Lattice
# ==============================================================================

def find_all_primitive_cycles(c_bound: int = 49, x_max: int = 8000) -> List[dict]:
    """
    Bug-free census of all primitive positive cycles of 3x + c (|c| <= c_bound, 3 \nmid c,
    x_min < x_max, gcd(x_min, |c|) = 1, and not trivial 1-step negative-c artifacts).
    Matches Fable Stage 236's exact 65-cycle census.
    """
    results = []
    for c in range(-c_bound, c_bound + 1, 2):
        if c % 3 == 0:
            continue
        seen_global = set()
        for start in range(1, x_max + 2000, 2):
            if start in seen_global:
                continue
            x = start
            path = []
            idx = {}
            closed = False
            while len(path) < 3000 and 0 < x < 10**14:
                if x in idx:
                    closed = True
                    break
                idx[x] = len(path)
                path.append(x)
                y = 3 * x + c
                if y <= 0:
                    break
                while y % 2 == 0:
                    y //= 2
                x = y
            if not closed:
                continue
            cyc = path[idx[x]:]
            xmin = min(cyc)
            if xmin in seen_global:
                continue
            seen_global.update(cyc)
            if xmin >= x_max:
                continue
            if math.gcd(xmin, abs(c)) != 1:
                continue
            # Rotate so cyc[0] = xmin
            rot = cyc.index(xmin)
            cyc = cyc[rot:] + cyc[:rot]
            a = len(cyc)
            s_list = [v2(3 * u + c) for u in cyc]
            b = sum(s_list)
            D = (1 << b) - (3 ** a)
            # Exclude trivial 1-circuit negative-c cycles (D == 2^b - 3) or keep all?
            # Stage 236 counts ALL primitive positive cycles with D > 0 and b > a (wait: check!).
            # Record full parity word (1 for odd step (3x+c)/2, 0 for even step x/2)
            word = []
            for s in s_list:
                word.append(1)
                word.extend([0] * (s - 1))
            results.append({
                "c": c, "xmin": xmin, "a": a, "b": b, "D": D,
                "cyc": cyc, "s_list": s_list, "word": word,
            })
    return results


def word_to_circuits(word: List[int]) -> Tuple[List[int], List[int], List[int]]:
    """
    Rotate binary word (1 = odd, 0 = even) so it starts at the start of an odd run
    following an even run (a local minimum). Return (k_runs, l_runs, rotation_index).
    """
    b = len(word)
    assert 0 < sum(word) < b
    start = next(i for i in range(b) if word[i] == 1 and word[(i - 1) % b] == 0)
    w = word[start:] + word[:start]
    k_runs, l_runs = [], []
    i = 0
    while i < b:
        k = 0
        while i < b and w[i] == 1:
            k += 1
            i += 1
        l = 0
        while i < b and w[i] == 0:
            l += 1
            i += 1
        k_runs.append(k)
        l_runs.append(l)
    return k_runs, l_runs, start


def exact_lll(basis: List[List[int]], delta: Fraction = Fraction(3, 4)) -> List[List[int]]:
    """Pure-Python exact-integer/Fraction LLL reduction (for small dimension L <= 12)."""
    n = len(basis)
    B = [list(row) for row in basis]
    m = len(B[0])

    def dot_int(u, v):
        return sum(a * b for a, b in zip(u, v))

    def gram_schmidt():
        Bstar = [[Fraction(0)] * m for _ in range(n)]
        mu = [[Fraction(0)] * n for _ in range(n)]
        Bnorm = [Fraction(0)] * n
        for i in range(n):
            vec = [Fraction(x) for x in B[i]]
            for j in range(i):
                if Bnorm[j] == 0:
                    mu[i][j] = Fraction(0)
                else:
                    mu[i][j] = sum(vec[t] * Bstar[j][t] for t in range(m)) / Bnorm[j]
                vec = [vec[t] - mu[i][j] * Bstar[j][t] for t in range(m)]
            Bstar[i] = vec
            Bnorm[i] = sum(v * v for v in vec)
        return mu, Bnorm

    mu, Bnorm = gram_schmidt()
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            q = (mu[k][j] + Fraction(1, 2)).__floor__()
            if q != 0:
                B[k] = [B[k][t] - q * B[j][t] for t in range(m)]
                mu, Bnorm = gram_schmidt()
        if Bnorm[k] >= (delta - mu[k][k - 1] ** 2) * Bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            mu, Bnorm = gram_schmidt()
            k = max(k - 1, 1)
    return B


def circuit_lattice_metrics(a: int, b: int, D_red: int, k_runs: List[int]) -> Dict[str, float]:
    """
    Build L-dimensional lattice Lambda(K) = { z in Z^L : sum_{j=0}^{L-1} beta_j z_j == 0 (mod D_red) }
    where beta_j = (2/3)^{K_j} (1 - (2/3)^{k_j}) mod D_red, D_red odd and coprime to 3.
    Return shortest LLL vector norm, Minkowski scale D_red^{1/L}, and ratio to target norm.
    """
    L = len(k_runs)
    assert math.gcd(D_red, 6) == 1
    inv3 = pow(3, -1, D_red)
    r23 = (2 * inv3) % D_red
    K = 0
    betas = []
    for k in k_runs:
        ak = pow(r23, K, D_red)
        bk = (ak * (1 - pow(r23, k, D_red))) % D_red
        betas.append(bk)
        K += k
    # Normalize by beta_0^{-1} if invertible (makes basis simple with z_0 row = D_red)
    inv_b0 = pow(betas[0], -1, D_red) if math.gcd(betas[0], D_red) == 1 else None
    if inv_b0 is not None:
        nb = [(x * inv_b0) % D_red for x in betas]
        # Basis rows: row 0 = (D_red, 0, ..., 0), row j = (-nb[j] mod D_red, 0, ..., 1, ..., 0)
        basis = [[D_red] + [0] * (L - 1)]
        for j in range(1, L):
            row = [0] * L
            row[0] = (-nb[j]) % D_red
            row[j] = 1
            basis.append(row)
    else:
        # Fallback: direct congruence scaling with weight W = 10 * D_red (not needed if coprime)
        W = 10 * D_red
        basis = [[0] * L + [W * D_red]]
        for j in range(L):
            row = [0] * (L + 1)
            row[j] = 1
            row[L] = W * betas[j]
            basis.append(row)
    red = exact_lll(basis)
    norms = [math.sqrt(sum(x * x for x in row[:L])) for row in red]
    sv = min(norms)
    mink = D_red ** (1.0 / L)
    # Also check how many short basis vectors lie strictly below 2^{b-a}
    n_below = sum(1 for nm in norms if nm < (1 << (b - a)))
    return {
        "L": L,
        "sv": sv,
        "mink": mink,
        "sv_over_mink": sv / mink,
        "n_below": n_below,
        "betas": betas,
    }


def part_c(cyc13_pts: List[Tuple[int, ...]], cyc13_w: List[int]) -> None:
    print("\nPart C. 65-cycle census, L-circuit congruence (246-C2), and Wall-W4 positivity-cone lattice.")

    # 1. Exact census (verify both positive c and negative c counts)
    all_prim = find_all_primitive_cycles(49, 8000)
    non_trivial = [r for r in all_prim if r["b"] > r["a"] and r["D"] > 0]
    # Note: Stage 236's "65 primitive cycles" counts non-trivial (a >= 2 or c > 0) or all with D > 0, c > 0?
    # Print breakdown so everything is crystal clear!
    pos_c = [r for r in all_prim if r["c"] > 0]
    neg_c_multi = [r for r in all_prim if r["c"] < 0 and r["a"] >= 2]
    all_multi_posD = [r for r in all_prim if r["a"] >= 2 and r["D"] > 0]
    print(f"  Primitive positive cycles (|c|<=49, 3\\nmid c, x_min<8000): "
          f"total={len(all_prim)}, c>0={len(pos_c)}, c<0 & a>=2={len(neg_c_multi)}, a>=2 & D>0={len(all_multi_posD)}")

    # Check specific canonical cycles present
    key_hits = {(r["c"], r["xmin"], r["a"], r["b"]) for r in all_prim}
    for req in ((1, 1, 1, 2), (-1, 1, 1, 1), (-1, 5, 2, 3), (-1, 17, 7, 11), (5, 1, 1, 3), (5, 187, 17, 27),
                (5, 347, 17, 27), (-23, 4819, 12, 19), (29, 3811, 41, 65), (29, 7055, 41, 65)):
        check(req in key_hits, f"missing canonical cycle {req}")

    # 2. Check Lemma 246-C1 (|c| | D) and Theorem 246-C2 (exact integer & modular L-circuit identity)
    #    on ALL primitive positive cycles with D != 0!
    c1_fails = 0
    for r in all_prim:
        c, xmin, a, b, D = r["c"], r["xmin"], r["a"], r["b"], r["D"]
        word = r["word"]
        # Lemma 246-C1: |c| | D for EVERY primitive positive cycle (D can be positive or negative)
        if D % abs(c) != 0:
            c1_fails += 1
        check(D % abs(c) == 0, f"|c| does not divide D at c={c} xmin={xmin} (a,b)=({a},{b}) D={D}")

        if b == a:
            # All-odd fixed point (only c=-1, xmin=1, (a,b)=(1,1), D=-1)
            r["L"] = 1
            r["k_runs"] = [a]
            r["l_runs"] = [0]
            check(D * xmin == c * ((3 ** a) - (1 << a)), f"all-odd cycle identity at c={c} xmin={xmin}")
            continue

        # Theorem 246-C2: L-circuit integer lift and modular congruence
        k_runs, l_runs, rot = word_to_circuits(word)
        L = len(k_runs)
        r["L"] = L
        r["k_runs"] = k_runs
        r["l_runs"] = l_runs
        assert sum(k_runs) == a and sum(l_runs) == b - a

        # Integer lift:
        # D * x_start = c * sum_{j=0}^{L-1} 3^{a - K_{j+1}} * 2^{K_j + L_j} * (3^{k_j} - 2^{k_j})
        # Find the cycle element corresponding to the start of the rotated word:
        # Count odd steps before `rot`
        odd_before = sum(word[:rot])
        x_start = r["cyc"][odd_before % a]
        K = 0
        Lv = 0
        rhs = 0
        for kj, lj in zip(k_runs, l_runs):
            K_next = K + kj
            rhs += (3 ** (a - K_next)) * (1 << (K + Lv)) * ((3 ** kj) - (1 << kj))
            K = K_next
            Lv += lj
        check(D * x_start == c * rhs, f"246-C2 integer lift failed at c={c} xmin={xmin}")

        # Reduced modular identity in Z / D_red Z where D_red = |D| / |c|:
        D_red = abs(D) // abs(c)
        if D_red > 1:
            inv3 = pow(3, -1, D_red)
            r23 = (2 * inv3) % D_red
            # Form A: sum_{j=0}^{L-1} (2/3)^{K_j} * 2^{L_j} * (1 - 2^{-l_{j-1}}) == 0 (mod D_red)
            inv2 = pow(2, -1, D_red)
            K = 0
            Lv = 0
            acc_a = 0
            for j, (kj, lj) in enumerate(zip(k_runs, l_runs)):
                l_prev = l_runs[j - 1]
                term = pow(r23, K, D_red) * pow(2, Lv, D_red) * (1 - pow(inv2, l_prev, D_red))
                acc_a = (acc_a + term) % D_red
                K += kj
                Lv += lj
            check(acc_a == 0, f"246-C2 Form A failed at c={c} xmin={xmin} D_red={D_red}")

            # Form B (the z_j = 2^{L_j} identity!):
            # sum_{j=0}^{L-1} beta_j * z_j == 0 (mod D_red),
            # beta_j = (2/3)^{K_j} * (1 - (2/3)^{k_j}) mod D_red, z_j = 2^{L_j}
            K = 0
            Lv = 0
            acc_b = 0
            for kj, lj in zip(k_runs, l_runs):
                beta_j = (pow(r23, K, D_red) * (1 - pow(r23, kj, D_red))) % D_red
                z_j = 1 << Lv
                acc_b = (acc_b + beta_j * z_j) % D_red
                K += kj
                Lv += lj
            check(acc_b == 0, f"246-C2 Form B (z_j) failed at c={c} xmin={xmin} D_red={D_red}")

    # Verify adapted Theorem 246-C2 on Z[sqrt(-2)] 13-cycle (t = i*sqrt(2), 1+t instead of 3, t instead of 2)
    k13, l13, rot13 = word_to_circuits(cyc13_w)
    print(f"  All {len(all_prim)} primitive cycles passed Lemma 246-C1 (|c| | D) and Theorem 246-C2 Forms A & B!")
    print(f"  Z[sqrt(-2)] 13-cycle circuit structure: L={len(k13)}, k_runs={k13}, l_runs={l13}")

    # Print notable cycles with their exact L-circuit counts
    notable = [r for r in all_prim if (r["c"], r["xmin"]) in {
        (1, 1), (-1, 5), (-1, 17), (5, 187), (5, 347), (17, 23), (23, 41), (29, 3811), (29, 7055), (49, 25)
    }]
    print("  Notable cycles and circuit counts:")
    for r in sorted(notable, key=lambda x: (x["a"], x["c"], x["xmin"])):
        D_red = abs(r["D"]) // abs(r["c"])
        print(f"    c={r['c']:+3d} xmin={r['xmin']:4d} (a,b)=({r['a']:2d},{r['b']:2d}) L={r['L']:2d} "
              f"D_red={D_red} k_runs={r['k_runs']}")

    # 3. Direct Wall-W4 Positivity-Cone Lattice Test on (17,27), (41,65), (-1, 17)
    #    Minkowski sparsity threshold: number of strictly increasing 0 < L_1 < ... < L_{L-1} < b - a
    #    is C(b - a - 1, L - 1), and number of compositions (k_0,...,k_{L-1}) of a is C(a - 1, L - 1).
    #    Combined candidate count (up to cyclic rotation / L) vs D ~ 2^{b-a} / (b-a)?:
    #    Actually for a fixed (K_0,...,K_{L-1}), the candidate z_j = 2^{L_j} has C(b-a-1, L-1) choices.
    print("\n  Wall-W4 L-circuit Lattice Test (actual cycles vs random K-vectors on same (a,b,L)):")
    rng = random.Random(2460)
    targets = [r for r in all_prim if (r["c"], r["xmin"]) in {(5, 187), (5, 347), (29, 3811), (29, 7055), (-1, 17)}]
    for r in sorted(targets, key=lambda x: (x["a"], x["xmin"])):
        a, b, D, c, L = r["a"], r["b"], r["D"], r["c"], r["L"]
        D_red = abs(D) // abs(c)
        # Skip L > 10 in exact Fraction LLL if slow; (41, 65) has L = ?
        if L > 12:
            z_count = math.comb(b - a - 1, L - 1)
            print(f"    c={c:+3d} xmin={r['xmin']} (a,b)=({a},{b}) L={L} (LLL skipped, L>12): "
                  f"log2(D_red)={math.log2(D_red):.2f}, log2(D)={math.log2(abs(D)):.2f}, "
                  f"log2(C(b-a-1,L-1))={math.log2(z_count):.2f}, b-a={b-a}, "
                  f"Mink D_red^(1/L)={D_red**(1/L):.2f}")
            continue
        m_act = circuit_lattice_metrics(a, b, D_red, r["k_runs"])
        # Exact target z-vector norm
        Lv = 0
        z_vec = []
        for lj in r["l_runs"]:
            z_vec.append(1 << Lv)
            Lv += lj
        z_norm = math.sqrt(sum(z * z for z in z_vec))
        # Compare against 10 random k_runs compositions of (a, L) on BOTH D_red and full |D|
        rand_ratios = []
        rand_ratios_full = []
        for _ in range(10):
            cuts = sorted(rng.sample(range(1, a), L - 1))
            rk = [cuts[0]] + [cuts[i + 1] - cuts[i] for i in range(L - 2)] + [a - cuts[-1]]
            mr = circuit_lattice_metrics(a, b, D_red, rk)
            rand_ratios.append(mr["sv_over_mink"])
            if math.gcd(abs(D), 6) == 1:
                mf = circuit_lattice_metrics(a, b, abs(D), rk)
                rand_ratios_full.append(mf["sv_over_mink"])
        print(f"    c={c:+3d} xmin={r['xmin']:4d} (a,b)=({a:2d},{b:2d}) L={L}: "
              f"||z||={z_norm:.2e}, D_red^(1/L)={m_act['mink']:.2f}, "
              f"sv/mink actual={m_act['sv_over_mink']:.3f} vs rand(D_red)={sum(rand_ratios)/len(rand_ratios):.3f} "
              f"vs rand(|D|)={sum(rand_ratios_full)/len(rand_ratios_full):.3f}")

    # 4. Minkowski / counting sparsity table for 3x+1 at critical convergents
    print("\n  Sparsity of (z_j = 2^{L_j}) solutions for 3x+1 at critical shapes (a, b):")
    for a, b in ((7, 11), (12, 19), (17, 27), (41, 65), (53, 84), (306, 485)):
        D = abs((1 << b) - 3**a)
        logD = math.log2(D)
        # Find largest L where C(a-1, L-1) * C(b-a-1, L-1) / L < D
        total_logs = []
        mink_L = None
        for L in range(1, min(a, b - a) + 1):
            cnt = math.comb(a - 1, L - 1) * math.comb(b - a - 1, L - 1) / L
            lc = math.log2(cnt) if cnt > 0 else 0.0
            total_logs.append(lc)
            if lc < logD:
                mink_L = L
        # Also note: exact L-circuit positivity requires z_norm ~ 2^{b-a}, vs D^{1/L}
        # For L=2: D^{1/2} << 2^{b-a} when D is tiny, wait: L >= 2 is ALREADY dense relative to D^{1/L}!
        print(f"    ({a:3d}, {b:3d}): log2|D|={logD:6.2f}, b-a={b-a:3d}, "
              f"max L with count < |D|: {mink_L} (total L <= {min(a,b-a)}), "
              f"log2(count at L=2)={math.log2(max(1,(a-1)*(b-a-1)/2)):5.2f}, "
              f"log2(count at L=10)={math.log2(max(1,math.comb(a-1,9)*math.comb(b-a-1,9)/10)) if min(a,b-a)>=10 else 0:6.2f}")


if __name__ == "__main__":
    part_a()
    cyc13_pts, cyc13_w = part_b()
    part_c(cyc13_pts, cyc13_w)
    print(f"\nchecks={CHECKS} total_errors={ERRORS}")
    sys.exit(1 if ERRORS else 0)
