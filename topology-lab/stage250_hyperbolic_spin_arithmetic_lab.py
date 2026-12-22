#!/usr/bin/env python3
"""
Stage 250: Hyperbolic Spin-Arithmetic S_v(eps, gamma) — Breaking the Rigid-Bit
Postulate, Exact Ideal-Boundary North-Pole Repeller Spectrum, and Asymmetric
Carry Curvature Equator Shift.

CORE_AXES: elements of S_v(eps, gamma) are continuous spin states (s_i, tau_i)
  in [-1, 1]^{a+b} on a valuation ring v = (v_0, ..., v_{a-1}) (sum v_i = b),
  replacing the rigid discrete bit constraint s^2 = 1 (eps = gamma = 0) with a
  strictly interior hyperbolic cube (-1, 1)^{a+b} (eps > 0) or an asymmetric
  carry curvature parameter gamma > 0. The two classical poles (+1, +1) (North
  Pole / positive-integer vacuum) and (-1, -1) (South Pole / 3x-1 freeze) lie on
  the ideal boundary of (-1, 1)^{a+b} and cannot be reached from the interior.
  All-prime / sibling separation is measured directly through polar excursion
  signatures and the exact Perron-Frobenius repeller radius rho(b/a) > 2
  determined by z^{b/a}(z - 2) = z - 1.
KILL_GATE_1_STAGE: (a) Theorem 250-1: strict open-cube invariance
  |x*y*z| < 1 and |f(x,y,z)| < 1 on 10,000 random interior triples (including
  corners at 1 - 1e-9), exact max_{[-r,r]^3} |f| = (3r - r^3)/2 and boundary
  gap 1 - (3r - r^3)/2 = (1 - r)^2(2 + r)/2, global collapse to (0, 0)
  (< 1e-12) with strict < 1 invariance in float64 across 27 rings for eps in
  {1e-2, 1e-6, 1e-7} plus random interior starts, and exact 80-digit Decimal
  strict < 1 verification at eps = 1e-12 for 30 steps on 5 canonical rings;
  (b) Theorem 250-2: max |eig(J_v)| matches the unique root rho(b/a) > 2 of
  z^{b/a}(z - 2) = z - 1 to < 1e-10 on 12 rings including (1,2,2) == (1,1,3)
  and (7, 11), plus North-Pole residence time scaling log(1/eps)/log(rho(2)),
  plus exact South-Pole clamping dead-zone root rho_-(b/a) > 1 of
  z^{b/a - 1}(z - 1) = 1 on 3x-1 (5) and (17);
  (c) Theorem 250-3: on all 65 primitive |c| <= 49 cycles at gamma in
  {1e-6, 1e-3, 1e-2} from rigid spark (-1, -1), exact 1/64 partition: ONLY
  3x-1 (1) (v = (1,)) stays pinned at (-1, -1), while all 64 cycles with
  max(v) >= 2 (incl. 3x+1 (1), 3x-1 (5, 17), 3x+5 (187, 347), and 3x+29
  (3811, 7055)) converge to the shifted equator (0, -2*gamma) to < 1e-9, with
  half-frozen bifurcation at gamma = 1/2 and 3-way transient polar signatures
  at gamma = 1e-6;
  (d) Part D: polar excursion signatures at eps = 1e-9, gamma = 0 on 3x+1,
  3x-1, 3x+5, and 3x+29.

Usage: python3 topology-lab/stage250_hyperbolic_spin_arithmetic_lab.py
"""
from __future__ import annotations

from decimal import Decimal, getcontext
import math
import random
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from stage246_uniformizer_w4_attack_lab import find_all_primitive_cycles

CHECKS = 0
ERRORS = 0


def check(cond: bool, what: str) -> None:
    global CHECKS, ERRORS
    CHECKS += 1
    if not cond:
        ERRORS += 1
        print(f"  FAIL: {what}", flush=True)


def f_spin(x: float, y: float, z: float) -> float:
    return 0.5 * (x + y - z + x * y * z)


def solve_rho(alpha: float) -> float:
    """
    Solve z^alpha * (z - 2) = z - 1 for the unique real root z > 2,
    where alpha = b / a >= 1.
    """
    assert alpha >= 1.0
    lo = 2.0
    hi = 3.0
    while (hi ** alpha) * (hi - 2.0) - (hi - 1.0) <= 0.0:
        hi *= 1.5
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        val = (mid ** alpha) * (mid - 2.0) - (mid - 1.0)
        if val > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def solve_rho_minus(alpha: float) -> float:
    """
    Solve z^(alpha - 1) * (z - 1) = 1 for the unique real root z > 1,
    governing the South-Pole clamping dead-zone instability (tau === -1)
    under asymmetric carry curvature gamma > 0:
        u_i(j) = u_i(j-1) + u_{i+1}(j - v_i),   s_i(j) = -1 + u_i(j).
    Derivation: u_i(j) = A_i z^j gives ((z - 1) / z)^a = z^{-b},
    hence z^{b - a} (z - 1)^a = 1, i.e. z^{b/a - 1} (z - 1) = 1.
    """
    assert alpha >= 1.0
    if alpha == 1.0:
        return 2.0
    exp = alpha - 1.0
    lo = 1.0
    hi = 2.0
    while (hi ** exp) * (hi - 1.0) - 1.0 <= 0.0:
        hi *= 1.5
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        val = (mid ** exp) * (mid - 1.0) - 1.0
        if val > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def build_south_deadzone_jacobian(v: Sequence[int]) -> np.ndarray:
    """
    Build the exact b x b linearized transition matrix J_v^- for the South-Pole
    clamping dead-zone (tau_i clamped to -1, s_i = -1 + u_i):
        u_i(j+1) = u_i(j) + u_{i+1}(j + 1 - v_i).
    """
    a = len(v)
    lens = [v[(i - 1) % a] for i in range(a)]
    u_off: List[int] = []
    pos = 0
    for i in range(a):
        u_off.append(pos)
        pos += lens[i]
    dim = pos
    Jm = np.zeros((dim, dim), dtype=float)
    for i in range(a):
        ui0 = u_off[i]
        nbr = (i + 1) % a
        Jm[ui0, ui0] += 1.0
        Jm[ui0, u_off[nbr] + v[i] - 1] += 1.0
        for t in range(1, lens[i]):
            Jm[ui0 + t, ui0 + t - 1] = 1.0
    return Jm


def build_north_pole_jacobian(v: Sequence[int]) -> np.ndarray:
    """
    Build the exact (a + b) x (a + b) linearized transition matrix J_v around
    the ideal-boundary North Pole (+1, +1) with s = 1 - u, tau = 1 - w:
        u_i(j) = u_i(j-1) + w_i(j-1) + u_{i+1}(j - v_i)
        w_i(j) = u_i(j-1) + w_i(j-1)
    State vector layout: for each node i in 0..a-1, store
        u_i(j), u_i(j-1), ..., u_i(j - v_{(i-1) % a} + 1), w_i(j).
    Total dimension = sum_i (v_{(i-1) % a} + 1) = b + a.
    """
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
    dim = pos
    J = np.zeros((dim, dim), dtype=float)
    for i in range(a):
        ui0 = u_off[i]
        wi = w_off[i]
        nbr = (i + 1) % a
        # u_i(j+1) = u_i(j) + w_i(j) + u_{i+1}(j + 1 - v_i)
        J[ui0, ui0] += 1.0
        J[ui0, wi] += 1.0
        J[ui0, u_off[nbr] + v[i] - 1] += 1.0
        # Shift delay line: u_i_new[t] = u_i_old[t-1]
        for t in range(1, lens[i]):
            J[ui0 + t, ui0 + t - 1] = 1.0
        # w_i(j+1) = u_i(j) + w_i(j)
        J[wi, ui0] += 1.0
        J[wi, wi] += 1.0
    return J


def run_spin_ring(
    v: Sequence[int],
    eps: float = 0.0,
    gamma: float = 0.0,
    max_steps: int = 800,
    init_state: Optional[Tuple[List[List[float]], List[float]]] = None,
    record_mean: bool = False,
) -> Dict:
    """
    Evolve S_v(eps, gamma) on a valuation ring v = (v_0, ..., v_{a-1}).
    If init_state is None, initialize from soft spark s_i(0) = -(1 - eps),
    tau_i(0) = -(1 - eps) with pre-horizon s_i(j) = +(1 - eps) for j < 0.
    If init_state = (s_init_per_i, tau_init), s_init_per_i[i] has length
    v_{(i-1) % a} with index t giving s_i(-t).
    """
    a = len(v)
    vmax = max(v)
    s_hist = [[0.0] * max_steps for _ in range(a)]
    t_hist = [[0.0] * max_steps for _ in range(a)]
    pre_val = 1.0 - eps
    if init_state is None:
        for i in range(a):
            s_hist[i][0] = -(1.0 - eps)
            t_hist[i][0] = -(1.0 - eps)
    else:
        s_init_per_i, tau_init = init_state
        for i in range(a):
            s_hist[i][0] = s_init_per_i[i][0]
            t_hist[i][0] = tau_init[i]

    def get_s(idx: int, jj: int) -> float:
        if jj >= 0:
            return s_hist[idx][jj]
        if init_state is not None:
            back = -jj
            if back < len(init_state[0][idx]):
                return init_state[0][idx][back]
        return pre_val

    target_tau = -2.0 * gamma if gamma <= 0.5 else -1.0
    m_trace: List[float] = []
    if record_mean:
        m_trace.append(sum(s_hist[i][0] + t_hist[i][0] for i in range(a)) / (2.0 * a))

    t_col: Optional[int] = None
    t_eq: Optional[int] = None
    max_abs_ever = max(abs(s_hist[i][0]) for i in range(a))
    max_abs_ever = max(max_abs_ever, max(abs(t_hist[i][0]) for i in range(a)))

    for j in range(1, max_steps):
        max_s_err = 0.0
        max_t_err = 0.0
        max_s_abs = 0.0
        max_t_abs = 0.0
        for i in range(a):
            sp = s_hist[i][j - 1]
            tp = t_hist[i][j - 1]
            sn = get_s((i + 1) % a, j - v[i])
            sij = sp * tp * sn
            if gamma == 0.0:
                tij = f_spin(sp, tp, sn)
            else:
                raw = 0.5 * (sp + tp - sn + sij) - gamma
                tij = -1.0 if raw < -1.0 else (1.0 if raw > 1.0 else raw)
            s_hist[i][j] = sij
            t_hist[i][j] = tij
            if abs(sij) > max_s_abs:
                max_s_abs = abs(sij)
            if abs(tij) > max_t_abs:
                max_t_abs = abs(tij)
            if abs(sij) > max_s_err:
                max_s_err = abs(sij)
            if abs(tij - target_tau) > max_t_err:
                max_t_err = abs(tij - target_tau)
        max_abs_ever = max(max_abs_ever, max_s_abs, max_t_abs)
        if record_mean:
            m_trace.append(sum(s_hist[i][j] + t_hist[i][j] for i in range(a)) / (2.0 * a))
        if t_col is None and j >= vmax and max(max_s_abs, max_t_abs) < 1e-12:
            t_col = j
        if t_eq is None and j >= vmax and max(max_s_err, max_t_err) < 1e-9:
            t_eq = j

    final_s = [s_hist[i][max_steps - 1] for i in range(a)]
    final_t = [t_hist[i][max_steps - 1] for i in range(a)]
    return {
        "final_s": final_s,
        "final_t": final_t,
        "max_final_s": max(abs(x) for x in final_s),
        "max_final_t": max(abs(x) for x in final_t),
        "max_final_eq_err": max(
            max(abs(x) for x in final_s),
            max(abs(y - target_tau) for y in final_t),
        ),
        "max_abs_ever": max_abs_ever,
        "t_col": t_col,
        "t_eq": t_eq,
        "m_trace": m_trace,
        "s_hist": s_hist if record_mean else None,
        "t_hist": t_hist if record_mean else None,
    }


def make_random_ring(a: int, b: int, rng: random.Random) -> List[int]:
    """Sample a random composition v of b into a positive integers."""
    cuts = sorted(rng.sample(range(1, b), a - 1))
    prev = 0
    res: List[int] = []
    for c in cuts:
        res.append(c - prev)
        prev = c
    res.append(b - prev)
    return res


def get_canonical_rings(all_prim: List[Dict]) -> Dict[str, Tuple[List[int], Dict]]:
    out: Dict[str, Tuple[List[int], Dict]] = {}
    targets = {
        "3x+1 (1)": (1, 1),
        "3x-1 (1)": (-1, 1),
        "3x-1 (5)": (-1, 5),
        "3x-1 (17)": (-1, 17),
        "3x+5 (187)": (5, 187),
        "3x+5 (347)": (5, 347),
        "3x+29 (3811)": (29, 3811),
        "3x+29 (7055)": (29, 7055),
    }
    for label, (c, xmin) in targets.items():
        hits = [row for row in all_prim if row["c"] == c and row["xmin"] == xmin]
        assert len(hits) == 1, f"Missing canonical cycle {label}"
        row = hits[0]
        # Convert word/s_list to positive valuations v_i with sum v_i = b
        word = row["word"]
        a = row["a"]
        b = row["b"]
        odd_pos = [idx for idx, bit in enumerate(word) if bit == 1]
        assert len(odd_pos) == a
        v = [(odd_pos[(k + 1) % a] - odd_pos[k]) % b or b for k in range(a)]
        assert sum(v) == b
        out[label] = (v, row)
    return out


def cycle_to_v(row: Dict) -> List[int]:
    word = row["word"]
    a = row["a"]
    b = row["b"]
    odd_pos = [idx for idx, bit in enumerate(word) if bit == 1]
    v = [(odd_pos[(k + 1) % a] - odd_pos[k]) % b or b for k in range(a)]
    assert sum(v) == b
    return v


def part_a(canon: Dict[str, Tuple[List[int], Dict]]) -> None:
    print("Part A. Theorem 250-1 — Strict Open-Cube Invariance & Global Equatorial Collapse.")
    rng = random.Random(25001)

    # 1. Strict interior invariance on 10,000 triples (incl. near-corner 1 - 1e-9)
    max_prod = 0.0
    max_f = 0.0
    for idx in range(10000):
        if idx < 1000:
            # Near-corner triples with radius up to 1 - 1e-9
            r = 1.0 - 1e-9
            x = rng.choice((-1.0, 1.0)) * rng.uniform(0.9999, r)
            y = rng.choice((-1.0, 1.0)) * rng.uniform(0.9999, r)
            z = rng.choice((-1.0, 1.0)) * rng.uniform(0.9999, r)
        else:
            x = rng.uniform(-1.0 + 1e-9, 1.0 - 1e-9)
            y = rng.uniform(-1.0 + 1e-9, 1.0 - 1e-9)
            z = rng.uniform(-1.0 + 1e-9, 1.0 - 1e-9)
        p = x * y * z
        fv = f_spin(x, y, z)
        check(abs(p) < 1.0, f"|xyz| < 1 failed at {(x, y, z)}: {p}")
        check(abs(fv) < 1.0, f"|f| < 1 failed at {(x, y, z)}: {fv}")
        max_prod = max(max_prod, abs(p))
        max_f = max(max_f, abs(fv))

    # 2. Exact max_{[-r, r]^3} |f| = (3r - r^3)/2 and gap = (1 - r)^2(2 + r)/2
    for r in (0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1.0 - 1e-6):
        theo = 0.5 * (3.0 * r - r ** 3)
        gap = 0.5 * ((1.0 - r) ** 2) * (2.0 + r)
        corner_max = max(
            abs(f_spin(sx * r, sy * r, sz * r))
            for sx in (-1.0, 1.0)
            for sy in (-1.0, 1.0)
            for sz in (-1.0, 1.0)
        )
        check(abs(corner_max - theo) < 1e-14, f"max |f| mismatch at r={r}")
        check(abs((1.0 - theo) - gap) < 1e-14, f"gap identity mismatch at r={r}")
        check(theo < 1.0, f"(3r - r^3)/2 < 1 failed at r={r}")

    # 3. Also verify all 8 ideal corners map into {-1, +1}
    for sx in (-1.0, 1.0):
        for sy in (-1.0, 1.0):
            for sz in (-1.0, 1.0):
                fv = f_spin(sx, sy, sz)
                check(fv in (-1.0, 1.0), f"corner {(sx, sy, sz)} -> {fv}")

    print(f"  Verified 10,000 interior triples: max|xyz|={max_prod:.12f}, max|f|={max_f:.12f} (all < 1).")
    print("  Verified exact max_{[-r, r]^3} |f| = (3r - r^3)/2 and gap = (1-r)^2(2+r)/2 on 7 radii.")

    # 4. Global equatorial collapse on canonical rings + 20 random rings (10 of (17,27), 10 of (41,65))
    test_rings: List[Tuple[str, List[int]]] = [
        ("3x+1 (1)", canon["3x+1 (1)"][0]),
        ("3x-1 (5)", canon["3x-1 (5)"][0]),
        ("3x-1 (17)", canon["3x-1 (17)"][0]),
        ("3x+5 (187)", canon["3x+5 (187)"][0]),
        ("3x+5 (347)", canon["3x+5 (347)"][0]),
        ("3x+29 (3811)", canon["3x+29 (3811)"][0]),
        ("3x+29 (7055)", canon["3x+29 (7055)"][0]),
    ]
    for k in range(10):
        test_rings.append((f"rand(17,27)#{k}", make_random_ring(17, 27, rng)))
    for k in range(10):
        test_rings.append((f"rand(41,65)#{k}", make_random_ring(41, 65, rng)))

    print("  Global collapse times T_col(v, eps) from soft spark -(1 - eps) to max(|s|, |tau|) < 1e-12:")
    print(f"    {'ring':<16} {'(a,b)':<9} {'eps=1e-2':>10} {'eps=1e-6':>10} {'eps=1e-7':>10} {'eps=1e-12*':>10} {'rand_int':>10}")
    for name, v in test_rings:
        a = len(v)
        b = sum(v)
        t_cols: List[Optional[int]] = []
        for eps in (1e-2, 1e-6, 1e-7):
            res = run_spin_ring(v, eps=eps, gamma=0.0, max_steps=600)
            check(res["max_abs_ever"] < 1.0, f"{name} eps={eps} left open cube: {res['max_abs_ever']}")
            check(res["max_final_s"] < 1e-12 and res["max_final_t"] < 1e-12, f"{name} eps={eps} did not collapse")
            check(res["t_col"] is not None, f"{name} eps={eps} t_col is None")
            t_cols.append(res["t_col"])
        # eps = 1e-12 in float64: gap ~ 1.5*eps^2 = 1.5e-24 < float64 eps (2.22e-16),
        # so only check collapse time T_col here; exact strict < 1 is verified in Decimal(80) below.
        res12 = run_spin_ring(v, eps=1e-12, gamma=0.0, max_steps=600)
        check(res12["max_final_s"] < 1e-12 and res12["max_final_t"] < 1e-12, f"{name} eps=1e-12 did not collapse")
        check(res12["t_col"] is not None, f"{name} eps=1e-12 t_col is None")
        t_cols.append(res12["t_col"])
        # Random interior initial state
        lens = [v[(i - 1) % a] for i in range(a)]
        s_init = [[rng.uniform(-0.999, 0.999) for _ in range(lens[i])] for i in range(a)]
        t_init = [rng.uniform(-0.999, 0.999) for _ in range(a)]
        res_r = run_spin_ring(v, eps=1e-3, gamma=0.0, max_steps=600, init_state=(s_init, t_init))
        check(res_r["max_abs_ever"] < 1.0, f"{name} rand_int left open cube")
        check(res_r["max_final_s"] < 1e-12 and res_r["max_final_t"] < 1e-12, f"{name} rand_int did not collapse")
        check(res_r["t_col"] is not None, f"{name} rand_int t_col is None")
        if not name.startswith("rand") or name.endswith("#0"):
            print(
                f"    {name:<16} ({a},{b}){'':<{max(0, 5 - len(f'{a},{b}'))}} "
                f"{str(t_cols[0]):>10} {str(t_cols[1]):>10} {str(t_cols[2]):>10} {str(t_cols[3]):>10} {str(res_r['t_col']):>10}"
            )
    print("  All 27 rings x 4 strict-float64 starts (108 runs) stayed strictly inside (-1,1)^{a+b} and collapsed to < 1e-12.")
    print("  (*At eps=1e-12, 1.5*eps^2 = 1.5e-24 < float64 eps; verified strictly < 1 in Decimal(prec=80) below.)")

    # 5. Exact 80-digit Decimal check at eps = 1e-12 for 30 steps on 5 canonical rings
    getcontext().prec = 80
    one = Decimal(1)
    half = Decimal("0.5")
    eps_d = Decimal("1e-12")
    pre_d = one - eps_d
    print("  Exact Decimal(prec=80) strict open-cube check at eps = 1e-12 (steps 0..30):")
    for label in ("3x+1 (1)", "3x-1 (5)", "3x-1 (17)", "3x+5 (187)", "3x+29 (3811)"):
        v = canon[label][0]
        a = len(v)
        steps_d = 31
        sh = [[Decimal(0)] * steps_d for _ in range(a)]
        th = [[Decimal(0)] * steps_d for _ in range(a)]
        for i in range(a):
            sh[i][0] = -pre_d
            th[i][0] = -pre_d
        min_gap = one
        for j in range(1, steps_d):
            for i in range(a):
                sp = sh[i][j - 1]
                tp = th[i][j - 1]
                sn = sh[(i + 1) % a][j - v[i]] if j - v[i] >= 0 else pre_d
                sij = sp * tp * sn
                tij = half * (sp + tp - sn + sij)
                sh[i][j] = sij
                th[i][j] = tij
                check(abs(sij) < one and abs(tij) < one, f"Decimal {label} j={j} i={i} left (-1,1)")
                min_gap = min(min_gap, one - abs(sij), one - abs(tij))
        print(f"    {label:<14} min(1 - max(|s|,|tau|)) = {min_gap:.3e} (> 0, strict)")


def part_b(canon: Dict[str, Tuple[List[int], Dict]]) -> None:
    print("\nPart B. Theorem 250-2 — Exact Ideal-Boundary North-Pole Repeller Spectrum.")
    rings_12: List[Tuple[str, Tuple[int, ...]]] = [
        ("(2,)", (2,)),
        ("(3,)", (3,)),
        ("(1,2)", (1, 2)),
        ("(1,3)", (1, 3)),
        ("(2,2)", (2, 2)),
        ("(2,3)", (2, 3)),
        ("(1,4)", (1, 4)),
        ("(1,2,2)", (1, 2, 2)),
        ("(1,1,3)", (1, 1, 3)),
        ("(2,2,2)", (2, 2, 2)),
        ("(1,2,3)", (1, 2, 3)),
        ("3x-1 (17)", tuple(canon["3x-1 (17)"][0])),
    ]
    print(f"    {'ring':<14} {'(a,b)':<8} {'b/a':>8} {'max|eig(J_v)|':>16} {'rho(b/a)':>16} {'|diff|':>12}")
    rhos: Dict[str, float] = {}
    for label, v in rings_12:
        a = len(v)
        b = sum(v)
        J = build_north_pole_jacobian(v)
        eigs = np.linalg.eigvals(J)
        eig_max = float(np.max(np.abs(eigs)))
        rho = solve_rho(b / a)
        diff = abs(eig_max - rho)
        check(diff < 1e-10, f"rho mismatch on {label}: {eig_max} vs {rho} (diff={diff})")
        rhos[label] = rho
        print(f"    {label:<14} ({a},{b}){'':<{max(0, 4 - len(f'{a},{b}'))}} {b / a:>8.4f} {eig_max:>16.12f} {rho:>16.12f} {diff:>12.2e}")

    # Verify (1,2,2) and (1,1,3) have identical spectral radius rho(5/3)
    diff_iso = abs(rhos["(1,2,2)"] - rhos["(1,1,3)"])
    check(diff_iso < 1e-12, f"(1,2,2) vs (1,1,3) mismatch: {diff_iso}")
    print(f"  Iso-spectral check: |rho((1,2,2)) - rho((1,1,3))| = {diff_iso:.2e} (both = rho(5/3)).")

    # Report rho(b/a) at key Collatz ratios
    key_ratios = [
        ("2", 2.0),
        ("11/7", 11.0 / 7.0),
        ("27/17", 27.0 / 17.0),
        ("65/41", 65.0 / 41.0),
        ("log2(3)", math.log2(3.0)),
    ]
    print("  Key Collatz North-Pole repeller radii z^{b/a}(z - 2) = z - 1:")
    for rlabel, alpha in key_ratios:
        rho = solve_rho(alpha)
        print(f"    b/a = {rlabel:<8} ({alpha:.8f}) -> rho = {rho:.12f}, log(rho) = {math.log(rho):.10f}")

    # North-Pole residence time scaling on v = (2,) from soft spark -(1 - eps)
    # Near North Pole: mean m(j) stays within |m - 1| < 0.05 (wait: starts at -1, jumps to +1 - O(eps))
    rho2 = solve_rho(2.0)
    print(f"  North-Pole residence time on v = (2,) (rho(2) = {rho2:.10f}):")
    t_res_list: List[Tuple[float, int, float]] = []
    for eps in (1e-3, 1e-6, 1e-9, 1e-12):
        res = run_spin_ring((2,), eps=eps, gamma=0.0, max_steps=120, record_mean=True)
        tr = res["m_trace"]
        n_north = sum(1 for m in tr if abs(m - 1.0) < 0.05)
        pred = math.log(1.0 / eps) / math.log(rho2)
        t_res_list.append((eps, n_north, pred))
        print(f"    eps={eps:.0e}: north_steps(|m-1|<0.05) = {n_north:3d}, log(1/eps)/log(rho(2)) = {pred:7.3f}")
    # Verify linear scaling in log(1/eps) with slope ~ 1/log(rho(2))
    slope_num = (t_res_list[-1][1] - t_res_list[0][1]) / (math.log(1.0 / t_res_list[-1][0]) - math.log(1.0 / t_res_list[0][0]))
    slope_theo = 1.0 / math.log(rho2)
    check(abs(slope_num - slope_theo) < 0.05, f"residence slope mismatch: {slope_num} vs {slope_theo}")
    print(f"    Measured slope = {slope_num:.6f} vs theory 1/log(rho(2)) = {slope_theo:.6f} (diff={abs(slope_num - slope_theo):.6f}).")

    # South-Pole clamping dead-zone growth rate rho_-(b/a) > 1 (z^{b/a - 1}(z - 1) = 1)
    print("  South-Pole clamping dead-zone instability z^{b/a - 1}(z - 1) = 1 (tau clamped at -1):")
    for label in ("3x-1 (5)", "3x-1 (17)"):
        v = canon[label][0]
        a = len(v)
        b = sum(v)
        Jm = build_south_deadzone_jacobian(v)
        eig_m = float(np.max(np.abs(np.linalg.eigvals(Jm))))
        rho_m = solve_rho_minus(b / a)
        diff_m = abs(eig_m - rho_m)
        check(diff_m < 1e-10 and rho_m > 1.0, f"rho_minus mismatch on {label}: {eig_m} vs {rho_m}")
        print(f"    {label:<12} ({a},{b}) b/a={b/a:.4f}: max|eig(J_v^-)|={eig_m:.12f}, rho_-(b/a)={rho_m:.12f}, |diff|={diff_m:.2e}")


def part_c(all_prim: List[Dict], canon: Dict[str, Tuple[List[int], Dict]]) -> None:
    print("\nPart C. Theorem 250-3 — Universal Equator Collapse Under Asymmetric Curvature S_v(0, gamma).")
    gammas = (1e-6, 1e-3, 1e-2)
    for gamma in gammas:
        south_pinned: List[Tuple[int, int, int, int]] = []
        eq_shifted: List[Tuple[int, int, int, int]] = []
        other: List[Tuple[int, int, int, int, float, float]] = []
        max_steps = 800
        for row in all_prim:
            v = cycle_to_v(row)
            res = run_spin_ring(v, eps=0.0, gamma=gamma, max_steps=max_steps)
            key = (row["c"], row["xmin"], row["a"], row["b"])
            if all(s == -1.0 for s in res["final_s"]) and all(t == -1.0 for t in res["final_t"]):
                south_pinned.append(key)
            elif res["max_final_eq_err"] < 1e-9:
                eq_shifted.append(key)
            else:
                other.append(key + (res["max_final_s"], max(abs(t + 2.0 * gamma) for t in res["final_t"])))

        # Exact 1 / 64 partition: ONLY all-odd v = (1,) stays pinned at (-1, -1);
        # all 64 cycles with max(v_i) >= 2 collapse to the shifted equator (0, -2*gamma).
        check(south_pinned == [(-1, 1, 1, 1)], f"Expected only 3x-1 (1) pinned at gamma={gamma}, got {south_pinned}")
        check(len(eq_shifted) == 64, f"Expected 64 cycles at shifted equator for gamma={gamma}, got {len(eq_shifted)}")
        check(len(other) == 0, f"Unexpected non-equator cycles at gamma={gamma}: {other[:5]}")
        eq_set = set(eq_shifted)
        for label in ("3x+1 (1)", "3x-1 (5)", "3x-1 (17)", "3x+5 (187)", "3x+5 (347)", "3x+29 (3811)", "3x+29 (7055)"):
            _, row = canon[label]
            key = (row["c"], row["xmin"], row["a"], row["b"])
            check(key in eq_set, f"{label} did not converge to (0, -2*gamma) at gamma={gamma}")

        print(
            f"  gamma={gamma:.0e}: south_pinned={len(south_pinned)} {south_pinned}, "
            f"shifted_equator(0,-2g)={len(eq_shifted)}, other={len(other)} (total={len(all_prim)})"
        )

    # Three-way transient polar excursion signature at gamma = 1e-6 (eps = 0)
    print("  Transient polar excursion signatures at eps = 0, gamma = 1e-6:")
    print(f"    {'cycle':<14} {'max m(j)':>10} {'min_{j>=5} m':>14} {'north':>7} {'south':>7} {'T_eq':>7}")
    for label in ("3x+1 (1)", "3x-1 (1)", "3x-1 (5)", "3x-1 (17)", "3x+5 (187)", "3x+29 (3811)"):
        v, _ = canon[label]
        res = run_spin_ring(v, eps=0.0, gamma=1e-6, max_steps=200, record_mean=True)
        tr = res["m_trace"]
        nn = sum(1 for m in tr if abs(m - 1.0) < 0.05)
        ns = sum(1 for m in tr if abs(m + 1.0) < 0.05)
        if label == "3x+1 (1)":
            check(nn > 0 and ns <= 1, f"3x+1 (1) should be North-resonant at gamma=1e-6")
        elif label == "3x-1 (1)":
            check(ns == 200 and res["t_eq"] is None, f"3x-1 (1) should be South-pinned at gamma=1e-6")
        elif label in ("3x-1 (5)", "3x-1 (17)"):
            check(ns >= 5 and nn == 0 and res["t_eq"] is not None, f"{label} should be South-resonant then equator")
        else:
            check(nn == 0 and ns <= 1 and res["t_eq"] is not None, f"{label} should be equatorial")
        print(f"    {label:<14} {max(tr):>+10.6f} {min(tr[5:]):>+14.6f} {nn:>7d} {ns:>7d} {str(res['t_eq']):>7}")

    # Verify bifurcation threshold at gamma = 0.5 (shifted equator collides with South Pole tau = -1)
    print("  Bifurcation scan on 3x+1 v=(2,) around gamma = 1/2:")
    for g in (0.1, 0.25, 0.49, 0.50, 0.51):
        res = run_spin_ring((2,), eps=0.0, gamma=g, max_steps=600)
        print(f"    gamma={g:.2f}: final_s={res['final_s'][0]:+.6e}, final_t={res['final_t'][0]:+.6f}, target_tau={max(-1.0, -2.0 * g):+.6f}")
        if g < 0.5:
            check(res["max_final_eq_err"] < 1e-9, f"3x+1 bifurcation below 0.5 failed at g={g}")
        else:
            check(abs(res["final_t"][0] - (-1.0)) < 1e-12, f"3x+1 at g={g} did not hit tau=-1")


def part_d(canon: Dict[str, Tuple[List[int], Dict]]) -> None:
    print("\nPart D. Polar Excursion Signatures at eps = 1e-9, gamma = 0.")
    eps = 1e-9
    order = [
        "3x+1 (1)",
        "3x-1 (5)",
        "3x-1 (17)",
        "3x+5 (187)",
        "3x+5 (347)",
        "3x+29 (3811)",
        "3x+29 (7055)",
    ]
    print(f"    {'cycle':<14} {'(a,b)':<8} {'max m(j)':>11} {'min_{j>=5} m':>14} {'north(|m-1|<.05)':>17} {'south(|m+1|<.05)':>17} {'T_col':>7}")
    for label in order:
        v, row = canon[label]
        res = run_spin_ring(v, eps=eps, gamma=0.0, max_steps=400, record_mean=True)
        tr = res["m_trace"]
        max_m = max(tr)
        min_m5 = min(tr[5:])
        n_north = sum(1 for m in tr if abs(m - 1.0) < 0.05)
        n_south = sum(1 for m in tr if abs(m + 1.0) < 0.05)
        check(res["t_col"] is not None, f"Part D {label} did not collapse")
        ab = f"({row['a']},{row['b']})"
        print(f"    {label:<14} {ab:<8} {max_m:>11.8f} {min_m5:>14.8f} {n_north:>17d} {n_south:>17d} {str(res['t_col']):>7}")


def main() -> None:
    all_prim = find_all_primitive_cycles(49, 8000)
    check(len(all_prim) == 65, f"Expected 65 primitive cycles, got {len(all_prim)}")
    canon = get_canonical_rings(all_prim)

    part_a(canon)
    part_b(canon)
    part_c(all_prim, canon)
    part_d(canon)

    print(f"\nSUMMARY: checks={CHECKS} total_errors={ERRORS}")
    if ERRORS != 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
