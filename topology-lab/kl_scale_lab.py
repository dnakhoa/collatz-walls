#!/usr/bin/env python3
"""
Stage 20 -- Krasikov-Lagarias density exponent at large modulus level k.

Background.  Let pi_a(x) count the n <= x whose 3x+1 orbit reaches a.  Krasikov
and Lagarias (Acta Arith. 109, 2003, Theorem 2.2) prove: if the linear program
L_k^{NT}(lambda) on residues m = 2 (mod 3) modulo 3^k has a positive feasible
vector c, then pi_a(x) >= x^gamma with gamma = log2(lambda) for every
a != 0 (mod 3) and all large x.  Their published table stops at k = 11
(gamma = 0.84175), limited by 2002-era LP solvers.

This lab solves the same program with a matrix-free monotone value iteration
(`kl_scale.c`), which needs only O(3^(k-1)) memory and a few hundred sweeps.

  Exp 1  Reproduce the published table for k = 2..11, then extend.
  Exp 2  Exact integer-arithmetic re-verification of the feasibility
         certificate, with an independent implementation of the index maps.
  Exp 3  Trend of the deficit 1 - gamma_k and what it implies about how far
         this method can go.

Run:  python3 kl_scale_lab.py            (k up to 14, about 10 seconds)
      KL_KMAX=18 python3 kl_scale_lab.py (k = 18 needs ~2.5 GB RAM, ~4 min)
      KL_KMAX=19 python3 kl_scale_lab.py (k = 19 needs ~4.1 GB RAM, ~12 min more)
"""
from __future__ import annotations

import math
import os
import subprocess
import sys
import tempfile
import time
from array import array
from decimal import Decimal, getcontext
from pathlib import Path
from typing import Dict, List, Tuple

HERE = Path(__file__).resolve().parent

# Krasikov & Lagarias (2003), Table 2: certified gamma_k and C_k^max.
PUBLISHED: Dict[int, Tuple[float, float]] = {
    2: (0.4365880, 1.8316920),
    3: (0.6112620, 3.4881908),
    4: (0.6891080, 5.4951954),
    5: (0.7335790, 9.0756176),
    6: (0.7608180, 12.8769418),
    7: (0.7825670, 20.1963763),
    8: (0.8031960, 29.1315157),
    9: (0.8168300, 43.3394210),
    10: (0.8295450, 64.9801068),
    11: (0.8417560, 98.4009647),
}

# Certified values from separate long runs of kl_scale (reproduce with
# KL_KMAX=19).  Used only by Exp 3 when the current run stops below them.
RECORDED: Dict[int, float] = {
    15: 0.881248335318,
    16: 0.889266982069,
    17: 0.896611883752,
    18: 0.903288945232,
    19: 0.909437616794,  # in-place mode, 387,420,489 inequalities, 698 s
}


def build_solver(workdir: Path) -> Path:
    exe = workdir / "kl_scale"
    cmd = ["cc", "-O3", "-Wall", "-Wextra", "-o", str(exe), str(HERE / "kl_scale.c"), "-lm"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        raise RuntimeError(f"compile failed or warned:\n{res.stderr}")
    return exe


def run_solver(exe: Path, k: int, dump: Path | None = None) -> Dict[str, float]:
    cmd = [str(exe), str(k), "1e-11", "200000", str(dump) if dump is not None else "-"]
    if k >= 19:
        cmd.append("1")  # in-place sweeps: 4/3 N doubles instead of 7/3 N
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"kl_scale k={k} failed (certificate not reached):\n{res.stdout}{res.stderr}")
    out: Dict[str, float] = {}
    for line in res.stdout.splitlines():
        for tok in line.split():
            if "=" in tok:
                key, val = tok.split("=", 1)
                try:
                    out[key] = float(val.rstrip("s"))
                except ValueError:
                    pass
    return out


# --------------------------------------------------------------------------
# Experiment 1: reproduce the published table, then extend
# --------------------------------------------------------------------------
def run_exp1(exe: Path, kmax: int) -> Dict[int, float]:
    print("=" * 78)
    print("Exp 1: L_k^NT critical exponent gamma_k -- published (k<=11) vs this solver")
    print("=" * 78)
    print(f"{'k':>3} {'states':>12} {'gamma_k (cert)':>15} {'published':>10} {'diff':>10} "
          f"{'Cmax':>12} {'pub Cmax':>11} {'sweeps':>7} {'sec':>7}")
    gammas: Dict[int, float] = {}
    for k in range(2, kmax + 1):
        r = run_solver(exe, k)
        g = r["gamma"]
        gammas[k] = g
        assert r["ok"] == 1.0 and r["min_ratio"] >= 1.0 + 1e-9
        pub = PUBLISHED.get(k)
        if pub is not None:
            # published values are certified lower bounds rounded to 7 digits
            assert abs(g - pub[0]) < 3e-6, (k, g, pub[0])
            assert abs(r["Cmax"] / pub[1] - 1.0) < 1e-5, (k, r["Cmax"], pub[1])
            pub_s, diff_s, cm_s = f"{pub[0]:.7f}", f"{g - pub[0]:+.1e}", f"{pub[1]:.7f}"
        else:
            pub_s, diff_s, cm_s = "--", "--", "--"
        print(f"{k:>3d} {3 ** (k - 1):>12,d} {g:>15.9f} {pub_s:>10} {diff_s:>10} "
              f"{r['Cmax']:>12.5f} {cm_s:>11} {int(r['sweeps']):>7d} {r['time']:>7.2f}")
    print("\nAll ten published rows reproduced (|diff| < 3e-6, Cmax to 5 digits).")
    beyond = {k: g for k, g in gammas.items() if k > 11}
    if beyond:
        kb = max(beyond)
        print(f"Beyond the published table: gamma_{kb} = {beyond[kb]:.6f}  "
              f"=> pi_a(x) >= x^{math.floor(beyond[kb] * 1e4) / 1e4:.4f} for large x.")
    return gammas


# --------------------------------------------------------------------------
# Experiment 2: exact integer certificate with independent index arithmetic
# --------------------------------------------------------------------------
def exact_certificate(k: int, lam: float, c: array) -> Tuple[int, float]:
    """
    Check, in exact integer arithmetic, the inequalities (2.9)-(2.11) of
    Krasikov-Lagarias for the integer vector C[m] = floor(c[m] * 2^62) at the
    real number lambda = (the double `lam`, taken as an exact rational).
    The irrational weights lambda^-2, lambda^(alpha-2), lambda^(alpha-1) are
    replaced by rational LOWER bounds, which only makes the test harder.
    Residues are handled directly as m, 4m mod 3^k, (4m-2)/3, (2m-1)/3 --
    not with the incremental index trick used in kl_scale.c.
    Returns (violations, smallest slack ratio).
    """
    getcontext().prec = 70
    L = Decimal(lam)  # exact binary -> decimal conversion
    alpha = Decimal(3).ln() / Decimal(2).ln()
    lnL = L.ln()
    scale = 10 ** 45
    shave = Decimal(1) - Decimal(10) ** -50  # absorbs 70-digit rounding
    W1 = int(((Decimal(1) / (L * L)) * shave) * scale)
    W2 = int((((alpha - 2) * lnL).exp() * shave) * scale)
    W3 = int((((alpha - 1) * lnL).exp() * shave) * scale)

    mod, prev = 3 ** k, 3 ** (k - 1)
    two62 = float(2 ** 62)
    C: List[int] = [int(x * two62) for x in c]
    assert min(C) > 0

    def idx(m: int) -> int:
        assert m % 3 == 2
        return (m - 2) // 3

    violations = 0
    min_slack = float("inf")
    for i in range(prev):
        m = 3 * i + 2
        rhs = W1 * C[idx((4 * m) % mod)]
        r9 = m % 9
        if r9 == 2:
            u = ((4 * m - 2) // 3) % prev
            rhs += W2 * min(C[idx(u)], C[idx(u + prev)], C[idx(u + 2 * prev)])
        elif r9 == 8:
            u = ((2 * m - 1) // 3) % prev
            rhs += W3 * min(C[idx(u)], C[idx(u + prev)], C[idx(u + 2 * prev)])
        lhs = C[i] * scale
        if lhs > rhs:
            violations += 1
        slack = rhs / lhs
        if slack < min_slack:
            min_slack = slack
    return violations, min_slack


def run_exp2(exe: Path, workdir: Path, levels: List[int]) -> None:
    print("\n" + "=" * 78)
    print("Exp 2: exact integer re-verification of the feasibility certificate")
    print("=" * 78)
    print(f"{'k':>3} {'inequalities':>13} {'lambda (exact double)':>24} {'gamma':>12} "
          f"{'violations':>11} {'min slack - 1':>14} {'sec':>6}")
    for k in levels:
        dump = workdir / f"cert_{k}.bin"
        run_solver(exe, k, dump)
        raw = dump.read_bytes()
        vals = array("d")
        vals.frombytes(raw)
        lam, c = vals[0], vals[1:]
        assert len(c) == 3 ** (k - 1) and 1.0 <= lam <= 2.0
        t0 = time.time()
        bad, slack = exact_certificate(k, lam, c)
        print(f"{k:>3d} {len(c):>13,d} {lam:>24.15f} {math.log2(lam):>12.9f} "
              f"{bad:>11d} {slack - 1.0:>14.3e} {time.time() - t0:>6.1f}")
        assert bad == 0
        dump.unlink()
    print("\n0 violations: each vector is an exact positive feasible point of L_k^NT(lambda),")
    print("so Theorem 2.2 of Krasikov-Lagarias applies with gamma = log2(lambda).")


# --------------------------------------------------------------------------
# Experiment 3: how fast does the deficit 1 - gamma_k close?
# --------------------------------------------------------------------------
def run_exp3(gammas: Dict[int, float]) -> None:
    print("\n" + "=" * 78)
    print("Exp 3: deficit 1 - gamma_k -- decay law and the reach of the method")
    print("=" * 78)
    g = dict(RECORDED)
    g.update(gammas)
    ks = sorted(g)
    print(f"{'k':>3} {'gamma_k':>12} {'1-gamma_k':>11} {'ratio to k-1':>13} {'k(1-gamma_k)':>13}")
    for k in ks:
        d = 1.0 - g[k]
        ratio = f"{d / (1.0 - g[k - 1]):.5f}" if k - 1 in g else "--"
        print(f"{k:>3d} {g[k]:>12.9f} {d:>11.6f} {ratio:>13} {k * d:>13.5f}")

    # least-squares fit of ln(1 - gamma_k) = ln A + k ln q on k >= 9
    pts = [(k, math.log(1.0 - g[k])) for k in ks if k >= 9]
    n = len(pts)
    sx = sum(p[0] for p in pts)
    sy = sum(p[1] for p in pts)
    sxx = sum(p[0] ** 2 for p in pts)
    sxy = sum(p[0] * p[1] for p in pts)
    slope = (n * sxy - sx * sy) / (n * sxx - sx ** 2)
    icept = (sy - slope * sx) / n
    q, A = math.exp(slope), math.exp(icept)
    resid = max(abs(math.exp(icept + slope * k) / (1.0 - g[k]) - 1.0) for k, _ in pts)
    print(f"\nGeometric fit on k >= 9 ({n} points): 1 - gamma_k ~ {A:.4f} * {q:.5f}^k "
          f"(max relative residual {resid:.2%}).")
    print("If that law persisted (an extrapolation, not a theorem):")
    for target in (0.90, 0.95, 0.99):
        k_need = math.ceil((math.log(1.0 - target) - icept) / slope)
        mem = 8.0 * (2 + 1 / 3) * 3.0 ** (k_need - 1)
        print(f"  gamma >= {target:.2f} needs k ~ {k_need:>3d}: 3^{k_need - 1} = {3.0 ** (k_need - 1):.2e} "
              f"inequalities, ~{mem / 2 ** 30:.1e} GiB with this solver")
    last = [k for k in ks if k - 1 in g][-3:]
    drift = ", ".join(f"{(1.0 - g[k]) / (1.0 - g[k - 1]):.4f}" for k in last)
    print(f"\nCaveat: the level-to-level ratio is still creeping up at the top ({drift}),")
    print("so the true decay is somewhat slower than geometric and the k above are optimistic.")
    print("Reading: each extra level costs 3x the memory and buys under 7% of the remaining")
    print("deficit.  The LP route can only approach gamma -> 1 as k -> infinity, and even")
    print("gamma = 1 - eps for every eps is weaker than the conjecture (pi_1(x) = x).")


def main() -> None:
    kmax = int(os.environ.get("KL_KMAX", "14"))
    if not 2 <= kmax <= 20:
        sys.exit("KL_KMAX must be in [2, 20]")
    t0 = time.time()
    with tempfile.TemporaryDirectory(prefix="kl_scale_") as tmp:
        workdir = Path(tmp)
        exe = build_solver(workdir)
        gammas = run_exp1(exe, kmax)
        run_exp2(exe, workdir, [k for k in (11, 12, 13, 14) if k <= kmax])
        run_exp3(gammas)
    print(f"\nAll experiments and assertions passed in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
