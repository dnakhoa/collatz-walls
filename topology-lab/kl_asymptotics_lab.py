#!/usr/bin/env python3
"""
Stage 25 -- the density-exponent line: exact certificates to level 20 and the
asymptotics of the Krasikov-Lagarias exponents gamma_k.

Write-up: KL_ASYMPTOTICS.md.  Every number quoted there is either asserted
here or listed in RECORDED with the command that reproduces it.

  Exp 1  Exact integer certificates (kl_exact_cert.c).  Weights are rational
         lower bounds from interval arithmetic on exact fractions, cross-checked
         against 70-digit decimals.  Levels 11-14 are re-run and compared with
         the pure-Python checker of Stage 20; two negative controls must fail.
  Exp 2  The averaged identity (Applegate-Lagarias criterion (4.6) in closed
         form): for a vector with every row tight,
             sum_u min_j c[u + j 3^(k-1)] / sum_u avg_j c[u + j 3^(k-1)]
                 = 3 (lambda - 1) / lambda^alpha.
  Exp 3  gamma_k < 1 for every k: the mechanism of the proof on small levels.
  Exp 4  The program at lambda = 2 with "min over lifts" replaced by "mean
         over lifts" is solved exactly by the distribution of Tao's Syracuse
         random variable; the critical tree sums Z_D are that distribution.
  Exp 5  Top-digit oscillation of the Syracuse density: decay ratios of its
         theta-moments against M(theta) = 3^(theta-1) / (2^theta - 1).
  Exp 6  The tree criterion gamma_k >= gamma_tree(D) for D <= k-1, with the
         feasible vector of the proof constructed and checked.
  Exp 7  The deficit 1 - gamma_k next to the oscillation ratios.

Run:  python3 kl_asymptotics_lab.py                 (about a minute; needs numpy and cc)
      KL_KMAX=18 python3 kl_asymptotics_lab.py      (re-certifies 15-18; ~4 min, 2.5 GB)
      KL_KMAX=19 python3 kl_asymptotics_lab.py      (adds level 19; ~15 min more, 4.1 GB)
      KL_KMAX=20 python3 kl_asymptotics_lab.py      (adds level 20 in single precision; 4.7 GB)
      KL_DEPTH=16 python3 kl_asymptotics_lab.py     (Exp 5 to depth 16; ~1 min more, 2 GB)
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
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from kl_scale_lab import exact_certificate as python_exact_certificate  # noqa: E402

ALPHA = math.log2(3.0)

# Exact certificates from long runs on this machine (Apple clang 21, arm64).
# gamma = log2(lambda) truncated to 9 places; lambda is the double with the
# given bit pattern; rows = 3^(k-1) inequalities, all satisfied exactly.
# Reproduce 15-19 with KL_KMAX=19.  The fnv hash identifies the integer vector
# and may differ on another compiler or libm (the vector is then a different,
# equally valid, feasible point).  Level 20 comes from the multi-threaded
# single-precision solver, whose output is not bit-reproducible at all; the
# entry records the run that was certified.
RECORDED: Dict[int, Dict[str, object]] = {
    15: dict(gamma=0.881248335, lam_bits="3ffd78b3e396cef8", rows=4782969, slack=1.294431e-09, fnv="650811d36d119d88"),
    16: dict(gamma=0.889266982, lam_bits="3ffda2c0f0da136f", rows=14348907, slack=1.338744e-09, fnv="549a83b4ae678fe2"),
    17: dict(gamma=0.896611883, lam_bits="3ffdc97a2138946b", rows=43046721, slack=1.526041e-09, fnv="92cd81cda95397e4"),
    18: dict(gamma=0.903288945, lam_bits="3ffdecd9dab7e1fc", rows=129140163, slack=1.220518e-09, fnv="01ac6faab6165d81"),
    19: dict(gamma=0.909437616, lam_bits="3ffe0d921a3c0705", rows=387420489, slack=1.146042e-09, fnv="04c8a5b7f6d7f360"),
    # single-precision vector: certified value, about 6e-6 below the optimum (iteration value 0.915106)
    20: dict(gamma=0.915100510, lam_bits="3ffe2bd439ef7edd", rows=1162261467, slack=1.111893e-06, fnv="5cee1952d5985be1"),
}

# gamma_2 .. gamma_14 are recomputed on every run; this table only feeds Exp 7
# when the run stops below a level.
GAMMA_STAGE20: Dict[int, float] = {
    2: 0.436588, 3: 0.611262, 4: 0.689108, 5: 0.733579, 6: 0.760818, 7: 0.782568, 8: 0.803196,
    9: 0.816831, 10: 0.829546,
}


# --------------------------------------------------------------------------
# rigorous weights
# --------------------------------------------------------------------------
PREC = 320
ONE = 1 << PREC


def _down(x: Fraction) -> Fraction:
    return Fraction((x.numerator << PREC) // x.denominator, ONE)


def _up(x: Fraction) -> Fraction:
    return Fraction(-((-x.numerator << PREC) // x.denominator), ONE)


def ln_bounds(x: Fraction, terms: int = 260) -> Tuple[Fraction, Fraction]:
    """Enclosure of ln x for rational x > 1, from ln x = 2 atanh((x-1)/(x+1))."""
    assert x > 1
    t = Fraction(x - 1, x + 1)
    t_lo, t_hi = _down(t), _up(t)
    t2_lo, t2_hi = _down(t_lo * t_lo), _up(t_hi * t_hi)
    lo = hi = Fraction(0)
    p_lo, p_hi = t_lo, t_hi
    for j in range(terms):
        lo += _down(p_lo / (2 * j + 1))
        hi += _up(p_hi / (2 * j + 1))
        p_lo, p_hi = _down(p_lo * t2_lo), _up(p_hi * t2_hi)
    # tail: sum_{j >= terms} t^(2j+1)/(2j+1) < t^(2 terms + 1) / ((2 terms + 1)(1 - t^2))
    hi += _up(p_hi / ((2 * terms + 1) * (1 - t2_hi)))
    return 2 * lo, 2 * hi


def exp_bounds(y_lo: Fraction, y_hi: Fraction, terms: int = 90) -> Tuple[Fraction, Fraction]:
    """For 0 <= y_lo <= y_hi < 1: a lower bound for exp(y_lo) and an upper bound for exp(y_hi)."""
    assert 0 <= y_lo <= y_hi < 1
    lo = hi = Fraction(0)
    a_lo = a_hi = Fraction(1)
    for j in range(terms + 1):
        lo += a_lo
        hi += a_hi
        a_lo = _down(a_lo * y_lo / (j + 1))
        a_hi = _up(a_hi * y_hi / (j + 1))
    hi += _up(a_hi / (1 - y_hi / (terms + 2)))  # geometric bound on the tail
    return lo, hi


def weight_enclosures(lam: float) -> List[Tuple[int, int]]:
    """
    Integers (lo, hi) with lo / 2^62 <= w <= hi / 2^62 for
    w = lambda^-2, lambda^(alpha-2), lambda^(alpha-1), lambda being the double
    `lam` taken as an exact rational.  Only exact rational arithmetic with
    outward rounding is used.
    """
    L = Fraction(lam)
    assert 1 < L < 2
    ln2, ln3, lnL = ln_bounds(Fraction(2)), ln_bounds(Fraction(3)), ln_bounds(L)
    a_lo, a_hi = _down(ln3[0] / ln2[1]), _up(ln3[1] / ln2[0])
    assert Fraction(1584, 1000) < a_lo <= a_hi < Fraction(1585, 1000)
    S = 1 << 62

    def fl(x: Fraction) -> int:
        return x.numerator * S // x.denominator

    def ce(x: Fraction) -> int:
        return -((-x.numerator * S) // x.denominator)

    inv2 = 1 / (L * L)
    # lambda^(alpha-2) = 1 / exp((2 - alpha) ln lambda)
    e_lo, e_hi = exp_bounds(_down((2 - a_hi) * lnL[0]), _up((2 - a_lo) * lnL[1]))
    # lambda^(alpha-1) = exp((alpha - 1) ln lambda)
    f_lo, f_hi = exp_bounds(_down((a_lo - 1) * lnL[0]), _up((a_hi - 1) * lnL[1]))
    return [(fl(inv2), ce(inv2)), (fl(1 / e_hi), ce(1 / e_lo)), (fl(f_lo), ce(f_hi))]


def weight_decimals(lam: float) -> List[int]:
    """The same three weights times 2^62 from 70-digit decimal arithmetic (cross-check only)."""
    getcontext().prec = 70
    L = Decimal(lam)
    alpha = Decimal(3).ln() / Decimal(2).ln()
    lnL = L.ln()
    S = Decimal(2) ** 62
    return [int(S / (L * L)), int(((alpha - 2) * lnL).exp() * S), int(((alpha - 1) * lnL).exp() * S)]


def certified_weights(lam: float) -> List[int]:
    enc = weight_enclosures(lam)
    dec = weight_decimals(lam)
    for (lo, hi), d in zip(enc, dec):
        assert lo <= d <= hi and hi - lo <= 1, (lo, d, hi)
    return [lo for lo, _ in enc]


# --------------------------------------------------------------------------
# C helpers
# --------------------------------------------------------------------------
def build(workdir: Path, name: str, opt: str = "-O3") -> Path:
    exe = workdir / name
    cmd = ["cc", opt, "-Wall", "-Wextra", "-o", str(exe), str(HERE / f"{name}.c"), "-lm", "-lpthread"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        raise RuntimeError(f"compile of {name}.c failed or warned:\n{res.stderr}")
    return exe


def parse_kv(text: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for tok in text.split():
        if "=" in tok:
            key, val = tok.split("=", 1)
            out[key] = val
    return out


def solve(exe: Path, k: int, dump: Path) -> Dict[str, str]:
    cmd = [str(exe), str(k), "1e-11", "200000", str(dump)]
    if k >= 19:
        cmd.append("1")
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"kl_scale k={k} failed:\n{res.stdout}{res.stderr}")
    return parse_kv(res.stdout)


def read_lambda(dump: Path) -> float:
    with open(dump, "rb") as fh:
        head = array("d")
        head.frombytes(fh.read(8))
    return head[0]


def exact_c(exe: Path, k: int, dump: Path, weights: List[int], f32: bool = False) -> Dict[str, str]:
    cmd = [str(exe), str(k), str(dump)] + [str(w) for w in weights] + (["1"] if f32 else [])
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode not in (0, 1):
        raise RuntimeError(f"kl_exact_cert k={k} error:\n{res.stdout}{res.stderr}")
    out = parse_kv(res.stdout)
    assert (res.returncode == 0) == (out["violations"] == "0")
    return out


# --------------------------------------------------------------------------
# the operators on residues m = 2 (mod 3) modulo 3^k, in numpy
# --------------------------------------------------------------------------
class Level:
    """Index maps of level k, computed from residues with % (not with strides)."""

    def __init__(self, k: int) -> None:
        self.k = k
        self.mod, self.prev = 3 ** k, 3 ** (k - 1)
        self.N, self.M = self.prev, self.prev // 3
        m = 3 * np.arange(self.N, dtype=np.int64) + 2
        self.m = m
        self.i4 = ((4 * m) % self.mod - 2) // 3
        self.rows2 = np.nonzero(m % 9 == 2)[0]
        self.rows5 = np.nonzero(m % 9 == 5)[0]
        self.rows8 = np.nonzero(m % 9 == 8)[0]
        # side residue u mod 3^(k-1); its lifts u + j 3^(k-1) have indices iu + j M
        self.u2 = (((4 * m[self.rows2] - 2) // 3) % self.prev - 2) // 3
        self.u8 = (((2 * m[self.rows8] - 1) // 3) % self.prev - 2) // 3
        assert self.u2.max() < self.M and self.u8.max() < self.M

    def side(self, c: np.ndarray, lam: float, lifts: str) -> np.ndarray:
        tri = c.reshape(3, self.M)
        cb = tri.min(axis=0) if lifts == "min" else tri.mean(axis=0)
        s = np.zeros(self.N)
        s[self.rows2] = lam ** (ALPHA - 2.0) * cb[self.u2]
        s[self.rows8] = lam ** (ALPHA - 1.0) * cb[self.u8]
        return s

    def F(self, c: np.ndarray, lam: float, lifts: str = "min") -> np.ndarray:
        """Right-hand side of L_k^NT(lambda); lifts='mean' gives the averaged program."""
        return lam ** -2.0 * c[self.i4] + self.side(c, lam, lifts)

    def G(self, c: np.ndarray, lam: float, iters: int = 80) -> np.ndarray:
        """One division-by-3 level: the solution h of h = lambda^-2 h(4m) + side(c)."""
        s = self.side(c, lam, "min")
        h = s.copy()
        x = lam ** -2.0
        for _ in range(iters):
            h = s + x * h[self.i4]
        return h


def tree_next(Zprev: np.ndarray, lam: float, iters: int = 80) -> np.ndarray:
    """
    Z_D from Z_{D-1}: the weighted number of chain roots at division depth D in
    the formal backward tree of a 3-adic integer a = 2 (mod 3), as a function
    of a mod 3^(D+1).  No minimum is involved.
    """
    Mp = len(Zprev)
    n = 3 * Mp
    t = np.arange(Mp, dtype=np.int64)
    side = np.zeros(n)
    side[0::3] = lam ** (ALPHA - 2.0) * Zprev[(4 * t) % Mp]
    side[2::3] = lam ** (ALPHA - 1.0) * Zprev[(2 * t + 1) % Mp]
    perm = (4 * np.arange(n, dtype=np.int64) + 2) % n
    x = lam ** -2.0
    Z = side.copy()
    for _ in range(iters):
        Z = side + x * Z[perm]
    return Z


def syracuse_exact(n: int) -> List[Fraction]:
    """P(Syrac(Z/3^n Z) = x) for x = 0..3^n-1 by Tao's Lemma 1.12, in exact rationals."""
    P = [Fraction(0), Fraction(1, 3), Fraction(2, 3)]
    for level in range(1, n):
        q_old, q = 3 ** level, 3 ** (level + 1)
        period = 2 * q_old
        norm = 1 - Fraction(1, 2 ** period)
        new = [Fraction(0)] * q
        for x in range(q):
            if x % 3 == 0:
                continue
            tot = Fraction(0)
            for a in range(1, period + 1):
                t = (pow(2, a, q) * x) % q
                if t % 3 == 1:
                    tot += Fraction(1, 2 ** a) * P[(t - 1) // 3]
            new[x] = tot / norm
        P = new
    return P


def syracuse_float(n: int) -> np.ndarray:
    """The same distribution in floating point (geometric tail cut at 2^-70)."""
    P = np.array([0.0, 1.0 / 3.0, 2.0 / 3.0])
    for level in range(1, n):
        q = 3 ** (level + 1)
        x = np.arange(q, dtype=np.int64)
        new = np.zeros(q)
        for a in range(1, 71):
            t = (pow(2, a, q) * x) % q
            ok = t % 3 == 1
            new[ok] += 2.0 ** -a * P[(t[ok] - 1) // 3]
        P = new
    return P


def M_theta(theta: float) -> float:
    return 3.0 ** (theta - 1.0) / (2.0 ** theta - 1.0)


# --------------------------------------------------------------------------
# Experiment 1
# --------------------------------------------------------------------------
def run_exp1(workdir: Path, kmax: int) -> Tuple[Dict[int, float], Dict[int, Path]]:
    print("=" * 96)
    print("Exp 1: exact integer certificates for L_k^NT(lambda)")
    print("=" * 96)
    solver = build(workdir, "kl_scale")
    checker = build(workdir, "kl_exact_cert", "-O2")
    gammas: Dict[int, float] = {}
    dumps: Dict[int, Path] = {}

    lam_probe = 1.8419684305380866
    enc = weight_enclosures(lam_probe)
    dec = weight_decimals(lam_probe)
    print("weights at lambda = %.16f (times 2^62): interval lower end / 70-digit decimal / width" % lam_probe)
    for name, (lo, hi), d in zip(("lambda^-2", "lambda^(alpha-2)", "lambda^(alpha-1)"), enc, dec):
        print(f"  {name:<18} {lo:>21d} {d:>21d} {hi - lo:>3d}")
        assert lo <= d <= hi and hi - lo <= 1

    print(f"\n{'k':>3} {'inequalities':>13} {'lambda (exact double)':>22} {'gamma':>12} {'violations':>10} "
          f"{'min slack-1':>12} {'python':>8} {'sec':>6}")
    levels = [k for k in range(11, kmax + 1) if k <= 19]
    for k in levels:
        dump = workdir / f"cert_{k}.bin"
        t0 = time.time()
        solve(solver, k, dump)
        lam = read_lambda(dump)
        w = certified_weights(lam)
        out = exact_c(checker, k, dump, w)
        gamma = math.log2(lam)
        gammas[k] = gamma
        py = "--"
        if k <= 14:
            vals = array("d")
            vals.frombytes(dump.read_bytes())
            bad, slack = python_exact_certificate(k, vals[0], vals[1:])
            assert bad == 0
            assert abs((slack - 1.0) - float(out["min_slack_minus_1"])) < 1e-12
            py = "agrees"
        print(f"{k:>3d} {int(out['rows']):>13,d} {lam:>22.16f} {gamma:>12.9f} {out['violations']:>10} "
              f"{float(out['min_slack_minus_1']):>12.3e} {py:>8} {time.time() - t0:>6.1f}")
        assert out["violations"] == "0" and int(out["rows"]) == 3 ** (k - 1)
        assert int(out["rows2"]) == int(out["rows5"]) == int(out["rows8"]) == 3 ** (k - 2)
        if k in RECORDED:
            rec = RECORDED[k]
            assert abs(gamma - float(rec["gamma"])) < 2e-9, (k, gamma)
            same = out["fnv"] == rec["fnv"] and out["lam_bits"] == rec["lam_bits"]
            print(f"      recorded run: {'bit-identical vector' if same else 'different vector, same gamma to 2e-9'}")
        if k <= 14 or (k == 19 and kmax >= 20):
            dumps[k] = dump  # 11-14 feed Exp 2; 19 is the warm start of level 20
        else:
            dump.unlink()

    # negative controls at level 12
    d12 = dumps[12]
    lam12 = read_lambda(d12)
    too_big = certified_weights(lam12 * (1.0 + 1e-6))
    out = exact_c(checker, 12, d12, too_big)
    print(f"\nnegative control 1 (weights of lambda (1 + 1e-6), above critical): {out['violations']} violations")
    assert int(out["violations"]) > 0
    raw = bytearray(d12.read_bytes())
    vals = array("d")
    vals.frombytes(bytes(raw))
    vals[1 + 12345] *= 1.01
    bad_dump = workdir / "cert_12_bad.bin"
    bad_dump.write_bytes(vals.tobytes())
    out = exact_c(checker, 12, bad_dump, certified_weights(lam12))
    print(f"negative control 2 (one entry of the vector raised by 1%):          {out['violations']} violations")
    assert int(out["violations"]) >= 1
    bad_dump.unlink()

    if kmax >= 20:
        solver32 = build(workdir, "kl_scale32")
        dump20 = workdir / "cert_20.bin"
        t0 = time.time()
        res = subprocess.run([str(solver32), "20", str(dump20), "4", str(dumps[19])], capture_output=True, text=True)
        assert res.returncode == 0, res.stdout + res.stderr
        lam = read_lambda(dump20)
        out = exact_c(checker, 20, dump20, certified_weights(lam), f32=True)
        gammas[20] = math.log2(lam)
        print(f"{20:>3d} {int(out['rows']):>13,d} {lam:>22.16f} {gammas[20]:>12.9f} {out['violations']:>10} "
              f"{float(out['min_slack_minus_1']):>12.3e} {'--':>8} {time.time() - t0:>6.1f}   (single precision vector)")
        assert out["violations"] == "0" and int(out["rows"]) == 3 ** 19
        if 20 in RECORDED:
            assert gammas[20] > float(RECORDED[20]["gamma"]) - 3e-5
        dump20.unlink()
        dumps.pop(19).unlink()

    print("\nRecorded exact certificates from long runs (zero violations in each):")
    for k in sorted(RECORDED):
        rec = RECORDED[k]
        tag = "re-run above" if k in gammas else "not re-run (set KL_KMAX)"
        print(f"  k={k}: gamma >= {rec['gamma']:.9f}  lambda bits {rec['lam_bits']}  {int(rec['rows']):,d} rows  "
              f"min slack-1 {rec['slack']:.3e}  [{tag}]")
    return gammas, dumps


# --------------------------------------------------------------------------
# Experiment 2
# --------------------------------------------------------------------------
def R_of(lam: float) -> float:
    return 3.0 * (lam - 1.0) / lam ** ALPHA


def run_exp2(dumps: Dict[int, Path]) -> None:
    print("\n" + "=" * 96)
    print("Exp 2: mean of min-over-lifts / mean of c  =  3 (lambda - 1) / lambda^alpha")
    print("=" * 96)
    assert abs(R_of(2.0) - 1.0) < 1e-15
    # d/d lambda of R at 2 is 1 - alpha/2, so 1 - R ~ 2 ln2 (1 - alpha/2)(1 - gamma) near gamma = 1
    slope = 2.0 * math.log(2.0) * (1.0 - ALPHA / 2.0)
    print(f"first-order form near gamma = 1:  1 - R = {slope:.4f} (1 - gamma) + ...")
    print(f"{'k':>3} {'1-gamma':>10} {'G = 1 - min/avg':>16} {'1 - R(lambda)':>14} {'diff':>10} "
          f"{'median rel gap':>15} {'share of top 1%':>16}")
    for k in sorted(dumps):
        v = np.fromfile(dumps[k], dtype=np.float64)
        lam, c = float(v[0]), v[1:]
        tri = c.reshape(3, -1)
        avg, mn = tri.mean(axis=0), tri.min(axis=0)
        G = 1.0 - mn.sum() / avg.sum()
        gap = avg - mn
        top = np.sort(gap)[::-1][: max(1, len(gap) // 100)].sum() / gap.sum()
        print(f"{k:>3d} {1 - math.log2(lam):>10.6f} {G:>16.9f} {1 - R_of(lam):>14.9f} {G - (1 - R_of(lam)):>10.1e} "
              f"{float(np.median(gap / avg)):>15.5f} {top:>16.4f}")
        # the dumped vector is tight to 1e-9 at a lambda 1e-8 below critical
        assert abs(G - (1.0 - R_of(lam))) < 1e-7
    print("The identity holds on every solved vector; it is criterion (4.6) of Applegate-Lagarias (1995)")
    print("with the constant written out.")


# --------------------------------------------------------------------------
# Experiment 3
# --------------------------------------------------------------------------
def run_exp3() -> None:
    print("\n" + "=" * 96)
    print("Exp 3: lambda = 2 is infeasible at every level (mechanism of Theorem S)")
    print("=" * 96)
    rng = np.random.default_rng(25)
    print(f"{'k':>3} {'max |F c|_1/|c|_1 (200 random c)':>34} {'first j with |F^j 1|_1 < |1|_1':>32} "
          f"{'|F^(4k) 1|_1/|1|_1':>19} {'eigenvalue r_k(2)':>18}")
    for k in range(3, 10):
        lv = Level(k)
        worst = 0.0
        for _ in range(200):
            c = rng.lognormal(0.0, 2.0, lv.N)
            worst = max(worst, lv.F(c, 2.0).sum() / c.sum())
        assert worst <= 1.0 + 1e-12
        c = np.ones(lv.N)
        first = None
        for j in range(1, 4 * k + 1):
            flat = np.ptp(c.reshape(3, lv.M), axis=0).max() < 1e-12
            c = lv.F(c, 2.0)
            ratio = c.sum() / lv.N
            if first is None and ratio < 1.0 - 1e-12:
                first = j
            if j <= k - 1:
                assert flat and abs(ratio - 1.0) < 1e-12, (k, j, ratio)
        assert first == k, (k, first)
        total = c.sum() / lv.N
        # growth rate of F_2^n 1 (nonlinear eigenvalue at lambda = 2)
        for _ in range(400):
            c = lv.F(c, 2.0)
            c /= c.sum()
        r = lv.F(c, 2.0).sum() / c.sum()
        print(f"{k:>3d} {worst:>34.12f} {first:>32d} {total:>19.6f} {r:>18.6f}")
        assert r < 1.0
    print("At lambda = 2 the map F never increases the sum of a vector, keeps it only on vectors that do")
    print("not depend on the top digit, and F^j 1 depends on the top digit for the first time at j = k-1,")
    print("so the sum first drops at step k.")


# --------------------------------------------------------------------------
# Experiment 4
# --------------------------------------------------------------------------
def run_exp4() -> None:
    print("\n" + "=" * 96)
    print("Exp 4: the averaged program at lambda = 2 is solved by Tao's Syracuse distribution")
    print("=" * 96)
    P2 = syracuse_exact(2)
    print("P(Syrac(Z/9Z) = x) * 63, x = 0..8:", [int(p * 63) for p in P2])
    assert [p * 63 for p in P2] == [0, 8, 16, 0, 11, 4, 0, 2, 22]  # Tao (2019), example after Lemma 1.12
    P4 = syracuse_exact(4)
    Pf = syracuse_float(4)
    assert sum(P4) == 1 and max(abs(float(p) - f) for p, f in zip(P4, Pf)) < 1e-15

    print(f"{'k':>3} {'sum P':>12} {'max |P - F_mean(P)| / max P':>29} {'max |Z_(k-1) - 3^k P / 2|':>27} "
          f"{'min 3^k P/2':>12} {'max 3^k P/2':>12}")
    Z = np.ones(1)
    for k in range(2, 12):
        P = syracuse_float(k)
        lv = Level(k)
        c = P[lv.m]
        resid = np.abs(c - lv.F(c, 2.0, "mean")).max() / c.max()
        Z = tree_next(Z, 2.0)
        dens = 3.0 ** k * c / 2.0
        diff = np.abs(Z - dens).max()
        print(f"{k:>3d} {P.sum():>12.9f} {resid:>29.2e} {diff:>27.2e} {dens.min():>12.6f} {dens.max():>12.4f}")
        assert abs(P.sum() - 1.0) < 1e-12 and resid < 1e-12 and diff < 1e-9 * dens.max()
        assert abs(Z.mean() - 1.0) < 1e-12
    print("So c[m] = P(Syrac(Z/3^k Z) = m) satisfies every row of the program at lambda = 2 with equality")
    print("once the minimum over the three lifts is replaced by their mean, and the critical tree sum")
    print("Z_D(a; 2) equals (3^(D+1)/2) P(Syrac(Z/3^(D+1) Z) = a).")


# --------------------------------------------------------------------------
# Experiment 5
# --------------------------------------------------------------------------
def run_exp5(depth: int) -> Dict[int, float]:
    print("\n" + "=" * 96)
    print("Exp 5: top-digit oscillation of the Syracuse density, and the moment law M(theta)")
    print("=" * 96)
    assert abs(M_theta(1.0) - 1.0) < 1e-15 and abs(M_theta(2.0) - 1.0) < 1e-15
    # freezing point: theta (ln M)'(theta) = ln M(theta)
    def dlnM(th: float) -> float:
        return math.log(3.0) - 2.0 ** th * math.log(2.0) / (2.0 ** th - 1.0)
    lo, hi = 1.0, 1.438
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if mid * dlnM(mid) - math.log(M_theta(mid)) < 0:
            lo = mid
        else:
            hi = mid
    theta_c = 0.5 * (lo + hi)
    rho = math.exp(dlnM(theta_c))
    theta_min = math.log2(ALPHA / (ALPHA - 1.0))
    print(f"M(theta) = 3^(theta-1)/(2^theta-1):  M(1) = M(2) = 1,  minimum {M_theta(theta_min):.6f} at theta = {theta_min:.4f}")
    print(f"freezing point theta_c = {theta_c:.4f},  M(theta_c)^(1/theta_c) = exp((ln M)'(theta_c)) = {rho:.6f}")
    assert abs(theta_c - 1.3553) < 2e-3 and abs(rho - 0.9614) < 2e-4 and abs(M_theta(theta_min) - 0.9465) < 1e-4

    thetas = [1.0, 1.2, theta_c, 1.6, 1.8, 2.0, 2.5]
    print("\nratio of E|Z_D - E(Z_D | lower digits)|^theta between consecutive depths D-1, D")
    print(f"{'D':>3} {'min Z_D':>9} {'max Z_D':>10} {'rms osc':>8} " + " ".join(f"{'th=%.3f' % t:>9}" for t in thetas))
    print(f"{'':>3} {'':>9} {'':>10} {'model:':>8} " +
          " ".join(f"{(rho ** t if t < theta_c else M_theta(t)):>9.4f}" for t in thetas))
    Z = np.ones(1)
    prev = None
    l1_ratio: Dict[int, float] = {}
    last: List[float] = []
    for D in range(1, depth + 1):
        Zn = tree_next(Z, 2.0, 34)
        tri = Zn.reshape(3, -1)
        dev = np.abs(tri - tri.mean(axis=0)).ravel()
        mom = [float((dev ** t).mean()) for t in thetas]
        if prev is not None:
            last = [a / b for a, b in zip(mom, prev)]
            l1_ratio[D] = last[0]
            if D >= 6:
                print(f"{D:>3d} {Zn.min():>9.5f} {Zn.max():>10.2f} {math.sqrt(mom[5]):>8.4f} " +
                      " ".join(f"{r:>9.4f}" for r in last))
        prev, Z = mom, Zn
    assert abs(last[5] - 1.0) < 3e-3                      # theta = 2: no decay at all
    assert abs(last[4] - M_theta(1.8)) < 3e-3             # theta = 1.8
    assert abs(last[6] - M_theta(2.5)) < 1.5e-2           # theta = 2.5
    assert 0.90 < last[0] < rho                           # L^1 ratio: below the model limit, still rising
    assert Z.min() > 0.035 and abs(Z.max() / 1.5 ** depth - 1.0) < 0.2
    print("Second moments do not decay (M(2) = 1); the L^1 oscillation, which is what Tao's Proposition")
    print("1.14 bounds by m^-A, decays by about 0.93 per digit at these depths and the ratio is still rising.")
    return l1_ratio


# --------------------------------------------------------------------------
# Experiment 6
# --------------------------------------------------------------------------
def gamma_tree(D: int) -> float:
    def min_z(lam: float) -> float:
        Z = np.ones(1)
        for _ in range(D):
            Z = tree_next(Z, lam)
        return float(Z.min())
    lo, hi = 1.0, 2.0
    for _ in range(46):
        mid = 0.5 * (lo + hi)
        if min_z(mid) >= 1.0:
            lo = mid
        else:
            hi = mid
    assert min_z(lo) >= 1.0
    return math.log2(lo)


def run_exp6(gammas: Dict[int, float]) -> None:
    print("\n" + "=" * 96)
    print("Exp 6: tree criterion  gamma_k >= gamma_tree(D)  for D <= k - 1")
    print("=" * 96)
    print(f"{'D':>3} {'gamma_tree(D)':>14} {'gamma_(D+1) from the program':>29} {'D (1 - gamma_tree)':>19}")
    gt: Dict[int, float] = {}
    for D in range(2, 11):
        gt[D] = gamma_tree(D)
        g_lp = gammas.get(D + 1, GAMMA_STAGE20.get(D + 1))
        print(f"{D:>3d} {gt[D]:>14.6f} {g_lp:>29.6f} {D * (1 - gt[D]):>19.4f}")
        assert g_lp >= gt[D] - 1e-6
    # the vector built in the proof: w = sum_{i<D} G^i 1, c = G w, at level k = D + 1
    for D in (3, 5, 7):
        k = D + 1
        lam = 2.0 ** gt[D] * (1.0 - 1e-9)
        lv = Level(k)
        h = np.ones(lv.N)
        w = np.zeros(lv.N)
        for _ in range(D):
            w += h
            h = lv.G(h, lam)
        Z = np.ones(1)
        for _ in range(D):
            Z = tree_next(Z, lam)
        assert np.abs(h - Z).max() < 1e-9 * Z.max()       # G^D 1 is the tree sum: no minimum was active
        c = lv.G(w, lam)
        worst = float((lv.F(c, lam) / c).min())
        print(f"  D={D}, k={k}: G^D 1 = Z_D (max diff {np.abs(h - Z).max():.1e});  "
              f"c = G(sum_i G^i 1) has min F(c)/c = {worst:.12f}")
        assert worst >= 1.0 - 1e-11
    print("The tree bound is valid but far weaker than the program at the same level; its deficit")
    print("shrinks roughly like (log D)/D, the rate the conditional argument of the write-up gives.")


# --------------------------------------------------------------------------
# Experiment 7
# --------------------------------------------------------------------------
def run_exp7(gammas: Dict[int, float], l1_ratio: Dict[int, float]) -> None:
    print("\n" + "=" * 96)
    print("Exp 7: the deficit 1 - gamma_k beside the oscillation ratio of the Syracuse density")
    print("=" * 96)
    g = dict(GAMMA_STAGE20)
    g.update({k: float(v["gamma"]) for k, v in RECORDED.items()})
    g.update(gammas)
    ks = sorted(g)
    print(f"{'k':>3} {'gamma_k':>12} {'1-gamma_k':>10} {'ratio':>8} {'1-R(lambda_k)':>14} {'ratio':>8} "
          f"{'osc ratio at D=k-2':>19}")
    prev_d = prev_G = None
    for k in ks:
        d = 1.0 - g[k]
        G = 1.0 - R_of(2.0 ** g[k])
        r1 = f"{d / prev_d:.4f}" if prev_d else "--"
        r2 = f"{G / prev_G:.4f}" if prev_G else "--"
        osc = f"{l1_ratio[k - 2]:.4f}" if (k - 2) in l1_ratio else "--"
        if k >= 9:
            print(f"{k:>3d} {g[k]:>12.9f} {d:>10.6f} {r1:>8} {G:>14.6f} {r2:>8} {osc:>19}")
        prev_d, prev_G = d, G
    pts = [(k, math.log(1.0 - g[k])) for k in ks if k >= 9]
    n = len(pts)
    sx, sy = sum(p[0] for p in pts), sum(p[1] for p in pts)
    sxx, sxy = sum(p[0] ** 2 for p in pts), sum(p[0] * p[1] for p in pts)
    slope = (n * sxy - sx * sy) / (n * sxx - sx * sx)
    icept = (sy - slope * sx) / n
    print(f"\ngeometric fit on k >= 9 ({n} points): 1 - gamma_k ~ {math.exp(icept):.4f} * {math.exp(slope):.5f}^k")
    top = max(ks)
    print(f"last ratio (k = {top}): {(1 - g[top]) / (1 - g[top - 1]):.4f};  model limit for the L^1 oscillation: 0.9614")
    print("Both sequences of ratios sit near 0.93 and both are still rising; the fitted ratio is a")
    print("pre-asymptotic value, not a limit.  (Level 20 enters with its certified single-precision")
    print("value, about 6e-6 below the optimum; this moves its ratio by less than 1e-4.)")


def main() -> None:
    kmax = int(os.environ.get("KL_KMAX", "14"))
    depth = int(os.environ.get("KL_DEPTH", "12"))
    if not 14 <= kmax <= 20 or not 8 <= depth <= 17:
        sys.exit("KL_KMAX must be in [14, 20] and KL_DEPTH in [8, 17]")
    t0 = time.time()
    with tempfile.TemporaryDirectory(prefix="kl_asym_") as tmp:
        gammas, dumps = run_exp1(Path(tmp), kmax)
        run_exp2(dumps)
    run_exp3()
    run_exp4()
    l1_ratio = run_exp5(depth)
    run_exp6(gammas)
    run_exp7(gammas, l1_ratio)
    print(f"\nAll experiments and assertions passed in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
