#!/usr/bin/env python3
"""
Stage 251: The Ghost-Spin Existence Axiom — G = Z[eta]/(eta^2 = 0) on Exact
Classical Collatz Bits, Carry-Ghost Annihilation, Maximal-Ghost Spectral Gap,
Exact Ghost Chirality Split, and Ring-Shift Iso-Spectrality.

CORE_AXES: elements of the Ghost-Spin ring G = Z[eta]/(eta^2 = 0) pair exact
  classical Collatz spin bits sigma, tau in {-1, +1} with an exact integer
  nilpotent shadow u, w in Z attached to eta (eta != 0, eta^2 = 0). Unlike
  Stage 250's continuous deformation, the real part stays 100% identical to
  classical vertical Collatz V_v while the ghost layer extracts an exact integer
  Floquet monodromy spectrum M_cycle, carry-ghost annihilation count zero_w,
  and ghost chirality separating 3x+1 (negative-chiral, mu/rho = 1, zero_w = 0)
  from 3x-1 (positive-chiral, mu/rho = 1, zero_w = 0) and all 61 |c| > 1
  equatorial siblings (mixed chirality, zero_w >= 2, mu/rho <= 0.918 < 1).
KILL_GATE_1_STAGE: (a) Theorem 251-1: exact integer closure (mod 2 == 0) and
  exact 4-case w_new table on all 8 spin triples x 100 random integer triples,
  plus 50-step exact integer evolution matching run_vertical(v, c=1) on all
  65 primitive |c| <= 49 cycles; (b) Theorem 251-2: exact period-P Floquet
  ghost spectrum across all 65 cycles (North 1 & South 3 at mu/rho == 1,
  zero_w == 0; all 61 equatorial cycles at zero_w >= 2 and mu/rho < 0.92) plus
  exhaustive enumeration of every non-polar periodic orbit in Omega_v across
  12 rings with a + b <= 10 (100% zero_w >= 2 and mu/rho < 0.90);
  (c) Theorem 251-3: exact ghost chirality split (3x+1 u,w < 0 vs 3x-1 u,w > 0
  vs mixed signs on all 61 |c| > 1 cycles) plus 2nd-order Q[eta]/(eta^3 = 0)
  quadratic-ghost sign separation on 3x+1 (1) vs 3x-1 (1, 5, 17);
  (d) Theorem 251-4: exact full-multiset iso-spectrality of all non-polar
  periodic orbits (P, sorted |eig|, zero_w) across the 4 iso-shape pairs
  ((1,3),(2,2)), ((2,3),(1,4)), ((1,2,2),(1,1,3)), ((2,2,2),(1,2,3)).

Usage: python3 topology-lab/stage251_ghost_spin_existence_lab.py
"""
from __future__ import annotations

from fractions import Fraction
import random
from typing import Dict, List, Sequence, Tuple

import numpy as np

from stage246_uniformizer_w4_attack_lab import find_all_primitive_cycles
from stage249_vertical_collatz_wheel_lab import run_vertical
from stage250_hyperbolic_spin_arithmetic_lab import cycle_to_v, solve_rho

CHECKS = 0
ERRORS = 0


def check(cond: bool, what: str) -> None:
    global CHECKS, ERRORS
    CHECKS += 1
    if not cond:
        ERRORS += 1
        print(f"  FAIL: {what}", flush=True)


def run_int_ghost(v: Sequence[int], steps: int = 50) -> Dict:
    """
    Exact arbitrary-precision integer evolution in G = Z[eta]/(eta^2 = 0)
    from the canonical inward Dual-Spin spark S_i(0) = T_i(0) = -1 + eta,
    pre-horizon S_i(j) = +1 - eta for j < 0.
    """
    a = len(v)
    sh = [[0] * steps for _ in range(a)]
    th = [[0] * steps for _ in range(a)]
    uh = [[0] * steps for _ in range(a)]
    wh = [[0] * steps for _ in range(a)]
    for i in range(a):
        sh[i][0] = -1
        th[i][0] = -1
        uh[i][0] = 1
        wh[i][0] = 1
    for j in range(1, steps):
        for i in range(a):
            sp, tp = sh[i][j - 1], th[i][j - 1]
            up, wp = uh[i][j - 1], wh[i][j - 1]
            if j - v[i] >= 0:
                sn = sh[(i + 1) % a][j - v[i]]
                un = uh[(i + 1) % a][j - v[i]]
            else:
                sn = 1
                un = -1
            sij = sp * tp * sn
            num_t = sp + tp - sn + sij
            uij = tp * sn * up + sp * sn * wp + sp * tp * un
            num_w = up + wp - un + uij
            check((num_t & 1) == 0, f"real parity failed at j={j} i={i}")
            check((num_w & 1) == 0, f"ghost parity failed at j={j} i={i}")
            sh[i][j] = sij
            th[i][j] = num_t >> 1
            uh[i][j] = uij
            wh[i][j] = num_w >> 1
    return {"s": sh, "t": th, "u": uh, "w": wh}


def run_jet2_ghost(v: Sequence[int], steps: int = 21) -> Dict:
    """
    Exact 2nd-order jet evolution in Q[eta]/(eta^3 = 0):
        S = sigma + u*eta + p*eta^2,   T = tau + w*eta + q*eta^2
    from spark S_i(0) = T_i(0) = -1 + eta (p=q=0), pre-horizon +1 - eta.
    Uses exact Fraction arithmetic so no rounding ever enters.
    """
    a = len(v)
    sh = [[0] * steps for _ in range(a)]
    th = [[0] * steps for _ in range(a)]
    uh = [[0] * steps for _ in range(a)]
    wh = [[0] * steps for _ in range(a)]
    ph = [[Fraction(0)] * steps for _ in range(a)]
    qh = [[Fraction(0)] * steps for _ in range(a)]
    for i in range(a):
        sh[i][0] = -1
        th[i][0] = -1
        uh[i][0] = 1
        wh[i][0] = 1
    half = Fraction(1, 2)
    for j in range(1, steps):
        for i in range(a):
            sp, tp = sh[i][j - 1], th[i][j - 1]
            up, wp = uh[i][j - 1], wh[i][j - 1]
            pp, qp = ph[i][j - 1], qh[i][j - 1]
            if j - v[i] >= 0:
                sn = sh[(i + 1) % a][j - v[i]]
                un = uh[(i + 1) % a][j - v[i]]
                pn = ph[(i + 1) % a][j - v[i]]
            else:
                sn = 1
                un = -1
                pn = Fraction(0)
            sij = sp * tp * sn
            tij = (sp + tp - sn + sij) >> 1
            uij = tp * sn * up + sp * sn * wp + sp * tp * un
            wij = (up + wp - un + uij) >> 1
            pij = (
                sp * tp * pn
                + sp * sn * qp
                + tp * sn * pp
                + sp * wp * un
                + tp * up * un
                + sn * up * wp
            )
            qij = (pp + qp - pn + pij) * half
            sh[i][j] = sij
            th[i][j] = tij
            uh[i][j] = uij
            wh[i][j] = wij
            ph[i][j] = pij
            qh[i][j] = qij
    return {"s": sh, "t": th, "u": uh, "w": wh, "p": ph, "q": qh}


def build_ring_layout(v: Sequence[int]) -> Tuple[List[int], List[int], List[int], int]:
    a = len(v)
    lens = [v[(i - 1) % a] for i in range(a)]
    u_off: List[int] = []
    w_off: List[int] = []
    pos = 0
    for i in range(a):
        u_off.append(pos)
        pos += lens[i]
        w_off.append(pos)
        pos += 1
    return lens, u_off, w_off, pos


def ghost_floquet_from_orbit(v: Sequence[int], spin_states: List[Tuple[int, ...]]) -> Dict:
    """
    Build exact period-P Floquet monodromy matrix M_cycle from a sequence of
    P binary states (ordered along the limit cycle, where bit 0 -> +1, bit 1 -> -1).
    """
    a = len(v)
    lens, u_off, w_off, dim = build_ring_layout(v)
    P = len(spin_states)
    M_prod = np.eye(dim, dtype=float)
    zero_w = 0
    for st in spin_states:
        M = np.zeros((dim, dim), dtype=float)
        for i in range(a):
            ui0 = u_off[i]
            wi = w_off[i]
            nbr = (i + 1) % a
            sp = 1 - 2 * st[ui0]
            tp = 1 - 2 * st[wi]
            sn = 1 - 2 * st[u_off[nbr] + v[i] - 1]
            c_up = tp * sn
            c_wp = sp * sn
            c_un = sp * tp
            M[ui0, ui0] += c_up
            M[ui0, wi] += c_wp
            M[ui0, u_off[nbr] + v[i] - 1] += c_un
            for t in range(1, lens[i]):
                M[ui0 + t, ui0 + t - 1] = 1.0
            wu = (1 + c_up) // 2
            ww = (1 + c_wp) // 2
            wn = (-1 + c_un) // 2
            if wu == 0 and ww == 0 and wn == 0:
                zero_w += 1
            M[wi, ui0] += wu
            M[wi, wi] += ww
            M[wi, u_off[nbr] + v[i] - 1] += wn
        M_prod = M @ M_prod
    abs_eigs = sorted((float(abs(z)) for z in np.linalg.eigvals(M_prod)), reverse=True)
    mu = abs_eigs[0] ** (1.0 / P)
    return {"P": P, "abs_eigs": abs_eigs, "mu": mu, "zero_w": zero_w}


def enumerate_nonpolar_orbits(v: Sequence[int]) -> List[Dict]:
    """Exhaustively enumerate every non-polar periodic orbit of V_v (c=1) in Omega_v."""
    a = len(v)
    lens, u_off, w_off, dim = build_ring_layout(v)

    def step_state(bits: Tuple[int, ...]) -> Tuple[int, ...]:
        nxt = [0] * dim
        for i in range(a):
            ui0 = u_off[i]
            wi = w_off[i]
            nbr = (i + 1) % a
            bp = bits[ui0]
            kp = bits[wi]
            bn = bits[u_off[nbr] + v[i] - 1]
            bi = bp ^ kp ^ bn
            ki = (bi + bp + kp - bn) >> 1
            nxt[ui0] = bi
            for t in range(1, lens[i]):
                nxt[ui0 + t] = bits[ui0 + t - 1]
            nxt[wi] = ki
        return tuple(nxt)

    visited = set()
    results: List[Dict] = []
    rho = solve_rho(sum(v) / a)
    for mask in range(1 << dim):
        st = tuple((mask >> k) & 1 for k in range(dim))
        if st in visited:
            continue
        path: Dict[Tuple[int, ...], int] = {}
        order: List[Tuple[int, ...]] = []
        cur = st
        idx = 0
        while cur not in visited and cur not in path:
            path[cur] = idx
            order.append(cur)
            cur = step_state(cur)
            idx += 1
        visited.update(path.keys())
        if cur in path:
            cyc = order[path[cur]:]
            if len(cyc) == 1 and (all(x == 0 for x in cyc[0]) or all(x == 1 for x in cyc[0])):
                continue
            fl = ghost_floquet_from_orbit(v, cyc)
            fl["rho"] = rho
            fl["ratio"] = fl["mu"] / rho
            results.append(fl)
    return results


def part_a(all_prim: List[Dict]) -> Dict[Tuple[int, int, int, int], Dict]:
    print("Part A. Theorem 251-1 — Exact Integer Closure of G = Z[eta]/(eta^2 = 0) & Carry-Ghost Annihilation.")
    rng = random.Random(25101)
    # Exact 4-case table on all 8 spin triples x 100 random integer triples
    for sp in (-1, 1):
        for tp in (-1, 1):
            for sn in (-1, 1):
                sig_new = sp * tp * sn
                for _ in range(100):
                    up = rng.randint(-1000, 1000)
                    wp = rng.randint(-1000, 1000)
                    un = rng.randint(-1000, 1000)
                    u_new = tp * sn * up + sp * sn * wp + sp * tp * un
                    num_w = up + wp - un + u_new
                    check((num_w & 1) == 0, f"parity failed {(sp, tp, sn, up, wp, un)}")
                    w_new = num_w >> 1
                    if (sp, tp, sn) in ((1, 1, 1), (-1, -1, -1)):
                        check(w_new == up + wp, f"polar amplification mismatch {(sp, tp, sn)}")
                    elif (sp, tp, sn) in ((1, 1, -1), (-1, -1, 1)):
                        check(w_new == 0, f"carry-ghost annihilation mismatch {(sp, tp, sn)}")
                    elif (sp, tp, sn) in ((1, -1, 1), (-1, 1, -1)):
                        check(w_new == wp - un, f"mixed-1 mismatch {(sp, tp, sn)}")
                    else:
                        check(w_new == up - un, f"mixed-2 mismatch {(sp, tp, sn)}")
                    check(((sp + tp - sn + sig_new) & 1) == 0, "real parity mismatch")

    print("  Verified exact integer closure and 4-case w_new table on 8 x 100 = 800 triples.")
    print("    (+1,+1,+1), (-1,-1,-1) -> u_p + w_p  (maximal polar amplification)")
    print("    (+1,+1,-1), (-1,-1,+1) -> 0          (carry-ghost annihilation)")
    print("    (+1,-1,+1), (-1,+1,-1) -> w_p - u_n")
    print("    (+1,-1,-1), (-1,+1,+1) -> u_p - u_n")

    # 50-step exact integer evolution on all 65 primitive |c| <= 49 cycles
    ghost_runs: Dict[Tuple[int, int, int, int], Dict] = {}
    for row in all_prim:
        v = cycle_to_v(row)
        vr = run_vertical(v, c=1, max_steps=600)
        check(vr is not None, f"run_vertical failed for {row['c'], row['xmin']}")
        gr = run_int_ghost(v, steps=50)
        # Verify real part matches run_vertical exactly on overlapping steps
        max_j = min(50, len(vr["b_hist"][0]))
        a = len(v)
        for j in range(max_j):
            for i in range(a):
                check(gr["s"][i][j] == 1 - 2 * vr["b_hist"][i][j], f"real s mismatch {row['c'], row['xmin']} j={j} i={i}")
                check(gr["t"][i][j] == 1 - 2 * vr["k_hist"][i][j], f"real t mismatch {row['c'], row['xmin']} j={j} i={i}")
        key = (row["c"], row["xmin"], row["a"], row["b"])
        ghost_runs[key] = {"vr": vr, "gr": gr, "v": v}
    print("  Verified 50-step exact integer Z[eta]/(eta^2=0) evolution matches V_v (c=1) on all 65/65 cycles.")
    return ghost_runs


def part_b(all_prim: List[Dict], ghost_runs: Dict[Tuple[int, int, int, int], Dict]) -> None:
    print("\nPart B. Theorem 251-2 — Maximal-Ghost Spectral Gap Across All 65 Cycles & Exhaustive Omega_v.")
    north_rows: List[Tuple] = []
    south_rows: List[Tuple] = []
    eq_rows: List[Tuple] = []
    for row in all_prim:
        key = (row["c"], row["xmin"], row["a"], row["b"])
        vr = ghost_runs[key]["vr"]
        v = ghost_runs[key]["v"]
        a = len(v)
        lens, u_off, w_off, dim = build_ring_layout(v)
        t0, P = vr["t0"], vr["period"]
        bh, kh = vr["b_hist"], vr["k_hist"]
        # Pack binary limit-cycle states j = t0 .. t0 + P - 1
        states: List[Tuple[int, ...]] = []
        for j in range(t0, t0 + P):
            st = [0] * dim
            for i in range(a):
                for t in range(lens[i]):
                    st[u_off[i] + t] = bh[i][j - t]
                st[w_off[i]] = kh[i][j]
            states.append(tuple(st))
        fl = ghost_floquet_from_orbit(v, states)
        rho = solve_rho(row["b"] / row["a"])
        ratio = fl["mu"] / rho
        rec = (row["c"], row["xmin"], row["a"], row["b"], fl["P"], fl["mu"], rho, ratio, fl["zero_w"])
        if vr["all_zero"]:
            check(abs(ratio - 1.0) < 1e-10 and fl["zero_w"] == 0, f"North check failed: {rec}")
            north_rows.append(rec)
        elif vr["all_one"]:
            check(abs(ratio - 1.0) < 1e-10 and fl["zero_w"] == 0, f"South check failed: {rec}")
            south_rows.append(rec)
        else:
            check(fl["zero_w"] >= 2, f"Equatorial zero_w < 2: {rec}")
            check(ratio < 0.92, f"Equatorial mu/rho >= 0.92: {rec}")
            eq_rows.append(rec)

    check(len(north_rows) == 1 and len(south_rows) == 3 and len(eq_rows) == 61, "Unexpected 1/3/61 partition")
    print(f"  Exact partition: North={len(north_rows)}, South={len(south_rows)}, Equatorial={len(eq_rows)} (total=65)")
    for label, group in (("North", north_rows), ("South", south_rows)):
        for r in group:
            print(f"    {label:<5}: c={r[0]:+3d} x={r[1]:4d} ({r[2]:2d},{r[3]:2d}) P={r[4]:2d} mu={r[5]:.6f} rho={r[6]:.6f} mu/rho={r[7]:.9f} zero_w={r[8]}")
    max_eq = max(r[7] for r in eq_rows)
    min_eq = min(r[7] for r in eq_rows)
    min_zw = min(r[8] for r in eq_rows)
    print(f"  Equatorial (61/61): mu/rho in [{min_eq:.6f}, {max_eq:.6f}], min zero_w = {min_zw}")
    print("  Top 8 equatorial cycles by mu/rho:")
    for r in sorted(eq_rows, key=lambda x: -x[7])[:8]:
        print(f"    c={r[0]:+3d} x={r[1]:5d} ({r[2]:2d},{r[3]:2d}) P={r[4]:3d} mu={r[5]:.6f} rho={r[6]:.6f} mu/rho={r[7]:.6f} zero_w={r[8]}")
    print("  Notable siblings (3x+5, 3x+29):")
    for r in eq_rows:
        if (r[0], r[1]) in ((5, 187), (5, 347), (29, 3811), (29, 7055)):
            print(f"    c={r[0]:+3d} x={r[1]:5d} ({r[2]:2d},{r[3]:2d}) P={r[4]:3d} mu={r[5]:.6f} rho={r[6]:.6f} mu/rho={r[7]:.6f} zero_w={r[8]}")

    # Exhaustive enumeration across all 12 rings with a + b <= 10
    rings_12 = [
        (2,), (3,), (4,),
        (1, 2), (1, 3), (2, 2), (2, 3), (1, 4),
        (1, 2, 2), (1, 1, 3), (2, 2, 2), (1, 2, 3),
    ]
    print("  Exhaustive Omega_v check on 12 rings (a + b <= 10):")
    total_nonpolar = 0
    for v in rings_12:
        orbs = enumerate_nonpolar_orbits(v)
        total_nonpolar += len(orbs)
        if orbs:
            mr = max(o["ratio"] for o in orbs)
            mzw = min(o["zero_w"] for o in orbs)
            check(mr < 0.90 and mzw >= 2, f"Omega_v bound failed on {v}: mr={mr}, mzw={mzw}")
            print(f"    v={str(v):<10} dim={len(v)+sum(v):2d} nonpolar={len(orbs):2d} max(mu/rho)={mr:.6f} min_zero_w={mzw}")
        else:
            print(f"    v={str(v):<10} dim={len(v)+sum(v):2d} nonpolar= 0 (pure polar attractors only)")
    print(f"  Verified {total_nonpolar}/{total_nonpolar} non-polar periodic orbits satisfy zero_w >= 2 and mu/rho < 0.90.")


def part_c(all_prim: List[Dict], ghost_runs: Dict[Tuple[int, int, int, int], Dict]) -> None:
    print("\nPart C. Theorem 251-3 — Exact Ghost Chirality Split & 2nd-Order Q[eta]/(eta^3 = 0) Curvature.")
    neg_chiral: List[Tuple[int, int]] = []
    pos_chiral: List[Tuple[int, int]] = []
    mixed_chiral: List[Tuple[int, int]] = []
    for row in all_prim:
        key = (row["c"], row["xmin"], row["a"], row["b"])
        vr = ghost_runs[key]["vr"]
        v = ghost_runs[key]["v"]
        a = len(v)
        # Inspect one FULL attractor period (after transient settles, ensuring all_zero/all_one polar signs lock)
        t_start = max(vr["t0"] + 10, 25)
        P = vr["period"]
        gr = run_int_ghost(v, steps=t_start + P)
        u_vals = [gr["u"][i][j] for j in range(t_start, t_start + P) for i in range(a)]
        w_vals = [gr["w"][i][j] for j in range(t_start, t_start + P) for i in range(a)]
        if all(x < 0 for x in u_vals) and all(y < 0 for y in w_vals):
            neg_chiral.append((row["c"], row["xmin"]))
        elif all(x > 0 for x in u_vals) and all(y > 0 for y in w_vals):
            pos_chiral.append((row["c"], row["xmin"]))
        else:
            mixed_chiral.append((row["c"], row["xmin"]))

    check(neg_chiral == [(1, 1)], f"Expected only 3x+1 (1) negative-chiral, got {neg_chiral}")
    check(sorted(pos_chiral) == [(-1, 1), (-1, 5), (-1, 17)], f"Expected 3x-1 (1,5,17) positive-chiral, got {pos_chiral}")
    check(len(mixed_chiral) == 61, f"Expected 61 mixed-chiral cycles, got {len(mixed_chiral)}")
    print(f"  1st-order chirality partition: neg={neg_chiral}, pos={sorted(pos_chiral)}, mixed={len(mixed_chiral)} (total=65)")

    # 2nd-order Q[eta]/(eta^3 = 0) quadratic-ghost sign separation on the 4 polar cycles
    print("  2nd-order Q[eta]/(eta^3 = 0) quadratic ghost (p_i, q_i) at step j = 20:")
    for c_t, x_t in ((1, 1), (-1, 1), (-1, 5), (-1, 17)):
        matches = [k for k in ghost_runs if k[0] == c_t and k[1] == x_t]
        assert len(matches) == 1
        v = ghost_runs[matches[0]]["v"]
        jr = run_jet2_ghost(v, steps=21)
        a = len(v)
        p_end = [jr["p"][i][20] for i in range(a)]
        q_end = [jr["q"][i][20] for i in range(a)]
        if c_t == 1:
            check(all(z > 0 for z in p_end) and all(z > 0 for z in q_end), f"3x+1 jet2 not uniformly > 0")
            sgn_label = "ALL > 0"
        else:
            check(all(z < 0 for z in p_end) and all(z < 0 for z in q_end), f"3x-1 ({x_t}) jet2 not uniformly < 0")
            sgn_label = "ALL < 0"
        print(f"    c={c_t:+3d} x={x_t:2d}: p[0]={float(p_end[0]):+.4e}, q[0]={float(q_end[0]):+.4e} ({sgn_label})")


def part_d() -> None:
    print("\nPart D. Theorem 251-4 — Full-Multiset Ring-Shift Iso-Spectrality Across Compositions of (a, b).")
    pairs = [
        ((1, 3), (2, 2)),
        ((2, 3), (1, 4)),
        ((1, 2, 2), (1, 1, 3)),
        ((2, 2, 2), (1, 2, 3)),
    ]
    for v1, v2 in pairs:
        o1 = enumerate_nonpolar_orbits(v1)
        o2 = enumerate_nonpolar_orbits(v2)
        check(len(o1) == len(o2), f"orbit count mismatch {v1} vs {v2}: {len(o1)} vs {len(o2)}")
        # Sort by (P, zero_w, tuple of |eig|)
        key_fn = lambda o: (o["P"], o["zero_w"], tuple(o["abs_eigs"]))
        s1 = sorted(o1, key=key_fn)
        s2 = sorted(o2, key=key_fn)
        max_norm_diff = 0.0
        for a_orb, b_orb in zip(s1, s2):
            check(a_orb["P"] == b_orb["P"], f"P mismatch {v1} vs {v2}: {a_orb['P']} vs {b_orb['P']}")
            check(a_orb["zero_w"] == b_orb["zero_w"], f"zero_w mismatch {v1} vs {v2}")
            check(len(a_orb["abs_eigs"]) == len(b_orb["abs_eigs"]), "eig dim mismatch")
            scale = max(1.0, a_orb["abs_eigs"][0], b_orb["abs_eigs"][0])
            for e1, e2 in zip(a_orb["abs_eigs"], b_orb["abs_eigs"]):
                nd = abs(e1 - e2) / scale
                max_norm_diff = max(max_norm_diff, nd)
                check(nd < 1e-8, f"eig mismatch {v1} vs {v2}: {e1} vs {e2} (norm_diff={nd})")
        print(
            f"  {str(v1):<10} vs {str(v2):<10}: {len(s1)} non-polar orbits, "
            f"exact (P, zero_w, full |eig|) match, max |diff|/|eig_max|={max_norm_diff:.2e}"
        )


def main() -> None:
    all_prim = find_all_primitive_cycles(49, 8000)
    check(len(all_prim) == 65, f"Expected 65 primitive cycles, got {len(all_prim)}")

    ghost_runs = part_a(all_prim)
    part_b(all_prim, ghost_runs)
    part_c(all_prim, ghost_runs)
    part_d()

    print(f"\nSUMMARY: checks={CHECKS} total_errors={ERRORS}")
    if ERRORS != 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
