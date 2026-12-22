#!/usr/bin/env python3
"""
Stage 239: iterated m-step bit-boundary XOR coupling (Open Ground #5), one-stage probe.

CORE_AXES: positivity enters as "x is a finite bit word" (a polynomial phi(x) in GF(2)[X], not a
  2-adic series), integrality as c = 1 in the carry word kappa(x) = phi(3x + c) + (1 + X) phi(x).
  The probe asks whether the m-step law built from these two sees either cut.
KILL_GATE_1_STAGE: registered before the run.  KILL if (a) the m-step law is the composition of
  one-step laws (exact, all families incl. 3x-1 and 3x+5 at 187, 347), (b) on the low 16 bits the
  100 open 40-bit 3x+1 orbits match the 50 synthetic 40-bit adjacent-coprime walks within 3 standard
  errors for m = 2, 3, 4, and (c) the (41, 65) 3x+29 cycles (3811, 7055), the census cycles and the
  58-bit (41, 65) cycles match random vertices of the same bit length and the same valuation word
  within 3 standard errors.  Any |z| >= 3 keeps the track alive for a second look.  (The 5x+1
  cycles 13 and 17 have at most 9 bits, too few for such a control: they enter (a) only.)

Derived first (STAGE239_ITERATED_XOR_BOUNDARY.md):
  C-1  X^{S_m} phi(x_m) = sigma^m phi(x_0) + sum_i sigma^{m-1-i} X^{S_i} kappa(x_i),  sigma = phi(q),
       and for q = 3: sigma^m = sum of X^j over the j whose binary digits lie inside those of m.
  C-2  kappa(x) is a sample-and-hold of x (c_{j+1} = x_j if x_j = x_{j-1} else c_j), and x is
       recovered from (kappa(x), k, T(x)) by a prefix XOR: the carry word is a re-encoding of x.
  C-3  uniform transport: for odd x uniform mod 2^n and any valuation word with S_m <= n - j,
       T^m(x) mod 2^j is exactly uniform on the odd residues.  So every bit-local, vertex-based
       m-step statistic has the same mean along an open orbit as on independent random vertices.

Usage: python3 stage239_iterated_xor_boundary_lab.py
"""
import math
import random
import sys
import time
from typing import Dict, List, Sequence, Tuple

import stage237_boundary_carry_semiring_lab as s237

ERRORS = 0
CHECKS = 0
MS = (2, 3, 4)
OBS = ("rho", "dens", "omega")


def check(cond: bool, what: str) -> None:
    global ERRORS, CHECKS
    CHECKS += 1
    if not cond:
        ERRORS += 1
        if ERRORS <= 20:
            print("  FAIL:", what, flush=True)


def popcount(n: int) -> int:
    return bin(n).count("1")


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def clmul(a: int, b: int) -> int:
    """Product in GF(2)[X] of the bit polynomials of a and b."""
    if popcount(a) > popcount(b):
        a, b = b, a
    r = 0
    while a:
        low = a & -a
        r ^= b * low
        a ^= low
    return r


_CLPOW: Dict[Tuple[int, int], int] = {}


def clpow(q: int, e: int) -> int:
    if (q, e) not in _CLPOW:
        _CLPOW[(q, e)] = 1 if e == 0 else clmul(clpow(q, e - 1), q)
    return _CLPOW[(q, e)]


def window(x: int, m: int, q: int, c: int) -> Tuple[List[int], List[int], List[int]]:
    """m steps of x -> (q x + c) / 2^k: vertices, valuations, carry words kappa = (qx + c) xor sigma x."""
    xs, ks, kap = [x], [], []
    for _ in range(m):
        y = q * x + c
        assert y > 0
        k = v2(y)
        kap.append(y ^ clmul(q, x))
        ks.append(k)
        x = y >> k
        xs.append(x)
    return xs, ks, kap


def observables(x: int, m: int, q: int, c: int, low: int = 0) -> Tuple[float, float, float]:
    """Cross-term statistics of the m-step law C-1, over all bits (low = 0) or the low `low` bits.
    rho   cancellation among the m carry terms: (sum of weights - weight of their XOR) / length
    dens  weight of the aggregated carry word C_m / length
    omega overlap of sigma^m x_0 with (sigma C_m) >> 1; identically 0 for m = 1, q = 3 (Stage 237 B-2)."""
    xs, ks, kap = window(x, m, q, c)
    S, terms = 0, []
    for i in range(m):
        terms.append(clmul(clpow(q, m - 1 - i), kap[i] << S))
        S += ks[i]
    Cm = 0
    for t in terms:
        Cm ^= t
    lhs = xs[m] << S
    head = clmul(clpow(q, m), x)
    check(lhs ^ Cm == head, "law C-1 at x=%d m=%d q=%d c=%d" % (x, m, q, c))
    if low:
        mask, length = (1 << low) - 1, float(low)
    else:
        mask, length = -1, float(lhs.bit_length())
    rho = (sum(popcount(t & mask) for t in terms) - popcount(Cm & mask)) / length
    dens = popcount(Cm & mask) / length
    omega = popcount(head & (clmul(q, Cm) >> 1) & mask) / length
    return rho, dens, omega


# ---------------------------------------------------------------- exact laws

def exact_laws() -> None:
    # C-1 on every family, m = 1..6 (the check sits inside observables)
    rng = random.Random(2390)
    fam = [(3, 1, list(range(1, 4001, 2)) + [rng.getrandbits(40) | 1 | (1 << 39) for _ in range(1500)]),
           (3, -1, list(range(3, 2001, 2))), (3, 5, [187, 347] + list(range(1, 1201, 2))),
           (3, 29, [3811, 7055] + list(range(1, 1201, 2))), (5, 1, list(range(1, 2001, 2)))]
    n = 0
    for q, c, xs in fam:
        for x in xs:
            for m in range(1, 7):
                observables(x, m, q, c)
                n += 1
    print("C-1 m-step law, m = 1..6, maps 3x+1, 3x-1, 3x+5, 3x+29, 5x+1: %d windows exact" % n, flush=True)

    # Lucas mask of sigma^m for q = 3
    for m in range(0, 200):
        mask = 0
        for j in range(m + 1):
            if j & m == j:
                mask |= 1 << j
        check(clpow(3, m) == mask, "Lucas mask m=%d" % m)
    check(clpow(3, 2) == 0b101 and clpow(3, 4) == 0b10001 and clpow(3, 8) == 0b100000001, "Frobenius masks")

    # C-2: sample-and-hold carries, Stage 237 orthogonality, and recovery of x by a prefix XOR
    for x in list(range(1, 6001, 2)) + [rng.getrandbits(40) | 1 for _ in range(2000)]:
        y = 3 * x + 1
        kappa = y ^ x ^ (x << 1)
        cj, word, prev = 1, 0, 0
        for j in range(y.bit_length() + 1):
            word |= cj << j
            bit = (x >> j) & 1
            if bit == prev:
                cj = bit
            prev = bit
        check(word == kappa, "sample-and-hold at x=%d" % x)
        check((x ^ (x << 1)) & ((kappa ^ (kappa << 1)) >> 1) == 0, "boundary-carry orthogonality at x=%d" % x)
        z, acc, rec = y ^ kappa, 0, 0  # z = sigma x, so x_j is the XOR of z_0..z_j
        for j in range(x.bit_length()):
            acc ^= (z >> j) & 1
            rec |= acc << j
        check(rec == x, "prefix-XOR recovery at x=%d" % x)
    print("C-2 sample-and-hold carries, orthogonality, prefix-XOR recovery: 5000 odd x exact", flush=True)

    # sigma-adic determinism: the j-th binomial bit-moment of X^{S_m} x_m, j < m, is that of C_m (mod 2)
    for x in range(1, 3001, 2):
        for m in (2, 3, 4):
            xs, ks, kap = window(x, m, 3, 1)
            S, Cm = 0, 0
            for i in range(m):
                Cm ^= clmul(clpow(3, m - 1 - i), kap[i] << S)
                S += ks[i]
            lhs = xs[m] << S
            for j in range(m):
                a = sum(math.comb(t, j) & 1 for t in range(lhs.bit_length()) if (lhs >> t) & 1) & 1
                b = sum(math.comb(t, j) & 1 for t in range(Cm.bit_length()) if (Cm >> t) & 1) & 1
                check(a == b, "moment parity x=%d m=%d j=%d" % (x, m, j))
    print("sigma-adic determinism (binomial bit-moment parities j < m): exact for odd x < 3000, m = 2, 3, 4", flush=True)

    # C-3 uniform transport, by exhaustion: n = 14, j = 4
    n_bits, j = 14, 4
    for q, c in ((3, 1), (3, 29), (5, 1)):
        for m in (1, 2, 3):
            counts: Dict[Tuple[Tuple[int, ...], int], int] = {}
            for x in range(1, 1 << n_bits, 2):
                xs, ks, _ = window(x, m, q, c)
                if sum(ks) <= n_bits - j:
                    key = (tuple(ks), xs[m] & ((1 << j) - 1))
                    counts[key] = counts.get(key, 0) + 1
            words = {k for k, _ in counts}
            for w in words:
                want = 1 << (n_bits - j - sum(w))
                for r in range(1, 1 << j, 2):
                    check(counts.get((w, r), 0) == want, "transport q=%d c=%d m=%d word=%s r=%d" % (q, c, m, w, r))
            check(len(words) > 5, "transport words")
    print("C-3 uniform transport: all odd x < 2^14, m = 1, 2, 3, maps 3x+1, 3x+29, 5x+1: every count exact", flush=True)


# ---------------------------------------------------------------- statistics

def mean_se(v: Sequence[float]) -> Tuple[float, float]:
    n = len(v)
    mu = sum(v) / n
    if n < 2:
        return mu, float("nan")
    return mu, math.sqrt(sum((t - mu) ** 2 for t in v) / (n - 1) / n)


def unit_means(units: List[List[int]], q: int, c: int, low: int) -> Dict[Tuple[int, str], List[float]]:
    out: Dict[Tuple[int, str], List[float]] = {(m, o): [] for m in MS for o in OBS}
    for xs in units:
        for m in MS:
            vals = [observables(x, m, q, c, low) for x in xs]
            for t, o in enumerate(OBS):
                out[(m, o)].append(sum(v[t] for v in vals) / len(vals))
    return out


def lcg_families() -> Tuple[List[List[int]], List[List[int]]]:
    """The same 100 open orbits and 50 synthetic walks as Stage 237 (same generator and seeds)."""
    opens, state = [], 987654321
    for _ in range(100):
        state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        x = ((1 << 39) + (state % (1 << 39))) | 1
        xs = []
        for _step in range(41):
            xs.append(x)
            y = 3 * x + 1
            x = y >> v2(y)
        opens.append(xs)
    syn, state = [], 2718281828
    for _ in range(50):
        xs = []
        for i in range(41):
            while True:
                state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                cand = ((1 << 39) + (state % (1 << 39))) | 1
                if cand % 3 == 0:
                    continue
                if i > 0 and math.gcd(xs[i - 1], cand) != 1:
                    continue
                if i == 40 and math.gcd(xs[0], cand) != 1:
                    continue
                xs.append(cand)
                break
        syn.append(xs)
    return opens, syn


def matched_control(x: int, m: int, q: int, c: int, rng: random.Random) -> int:
    """A random odd integer with the bit length of x and the same m-step valuation word (0 if x has no room)."""
    _, ks, _ = window(x, m, q, c)
    lowbits = sum(ks) + 1
    L = x.bit_length()
    if L < lowbits + 6:
        return 0
    for _ in range(200):
        y = (1 << (L - 1)) | (rng.getrandbits(L - 1 - lowbits) << lowbits) | (x & ((1 << lowbits) - 1))
        if y != x:
            _, ks2, _ = window(y, m, q, c)
            check(ks2 == ks, "control valuation word")
            return y
    return 0


def paired_z(units: List[Tuple[int, int, List[int]]], rng: random.Random, n_ctrl: int = 8) -> Tuple[Dict[Tuple[int, str], Tuple[float, float, float, int]], int]:
    """Per unit (q, c, vertices): mean over its vertices of observable(x) - mean observable(controls)."""
    diffs: Dict[Tuple[int, str], List[float]] = {(m, o): [] for m in MS for o in OBS}
    skipped = 0
    for q, c, xs in units:
        for m in MS:
            per_vertex: List[Tuple[float, float, float]] = []
            for x in xs:
                ctr = [matched_control(x, m, q, c, rng) for _ in range(n_ctrl)]
                ctr = [y for y in ctr if y]
                if len(ctr) < n_ctrl:
                    skipped += 1
                    continue
                ox = observables(x, m, q, c)
                oc = [observables(y, m, q, c) for y in ctr]
                per_vertex.append(tuple(ox[t] - sum(v[t] for v in oc) / len(oc) for t in range(3)))
            if per_vertex:
                for t, o in enumerate(OBS):
                    diffs[(m, o)].append(sum(v[t] for v in per_vertex) / len(per_vertex))
    res = {}
    for key, v in diffs.items():
        mu, se = mean_se(v) if v else (float("nan"), float("nan"))
        res[key] = (mu, se, mu / se if v and se and se > 0 else float("nan"), len(v))
    return res, skipped


def statistics() -> Tuple[float, int]:
    opens, syn = lcg_families()
    worst, gated = 0.0, 0

    print("\nA. open 40-bit 3x+1 orbits (100 x 41 vertices) against synthetic 40-bit walks (50 x 41), low 16 bits")
    mo, ms_ = unit_means(opens, 3, 1, 16), unit_means(syn, 3, 1, 16)
    print("   %-9s %10s %9s %10s %9s %7s" % ("m, obs", "open", "se", "synthetic", "se", "z"))
    for m in MS:
        for o in OBS:
            a, sa = mean_se(mo[(m, o)])
            b, sb = mean_se(ms_[(m, o)])
            z = (a - b) / math.sqrt(sa * sa + sb * sb)
            worst, gated = max(worst, abs(z)), gated + 1
            print("   m=%d %-5s %10.5f %9.5f %10.5f %9.5f %7.2f" % (m, o, a, sa, b, sb, z))

    print("\n   the same pair over all bits (lengths differ along an open orbit; shown for the record, not gated)")
    mo, ms_ = unit_means(opens, 3, 1, 0), unit_means(syn, 3, 1, 0)
    for m in MS:
        print("   m=%d  " % m + "   ".join("%s open %.4f syn %.4f" % (o, mean_se(mo[(m, o)])[0], mean_se(ms_[(m, o)])[0]) for o in OBS))

    rng = random.Random(239)
    census = s237.scan_primitive_cycles_no_cap(3, [c for c in range(-49, 50, 2)], 8000)
    crit = [(3, c, xs) for c, _xm, xs, ks in census if c == 29 and len(xs) == 41 and sum(ks) == 65]
    check(len(census) == 65 and sorted(u[2][0] for u in crit) == [3811, 7055], "census 65 and the (41, 65) 3x+29 cycles")
    vertex_units = [(3, 29, [x]) for u in crit for x in u[2]]
    five = s237.scan_primitive_cycles_no_cap(5, [1], 8000)
    check(sorted(xm for _c, xm, _xs, _ks in five) == [1, 13, 17], "5x+1 cycles 1, 13, 17")
    big = s237.build_58bit_rational_cycles(50)
    fams = [
        ("(41,65) 3x+29 cycles 3811, 7055 (unit = vertex)", vertex_units),
        ("65-cycle census 3x+c, |c| <= 49 (unit = cycle)", [(3, c, xs) for c, _xm, xs, _ks in census]),
        ("3x-1 and 3x+5 cycles of the census (unit = vertex)", [(3, c, [x]) for c, _xm, xs, _ks in census if c in (-1, 5) for x in xs]),
        ("50 exact 58-bit (41,65) 3x+c cycles (unit = cycle)", [(3, c, xs) for c, xs, _ks in big]),
    ]
    print("\nB. cycle vertices against 8 random vertices of the same bit length and the same valuation word (paired, all bits)")
    for label, units in fams:
        res, skipped = paired_z(units, rng)
        print("   %s   [%d (vertex, m) pairs too short for a control]" % (label, skipped))
        for m in MS:
            cells = []
            if res[(m, OBS[0])][3] < 2:
                print("      m=%d  no vertex long enough for a control" % m)
                continue
            for o in OBS:
                mu, se, z, n = res[(m, o)]
                worst, gated = max(worst, abs(z)), gated + 1
                cells.append("%s %+.4f (se %.4f, z %+.2f, n %d)" % (o, mu, se, z, n))
            print("      m=%d  " % m + "   ".join(cells))
    return worst, gated


def erfinv(p: float) -> float:
    lo, hi = 0.0, 6.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if math.erf(mid) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main() -> int:
    t0 = time.perf_counter()
    exact_laws()
    worst, gated = statistics()
    print("\nlargest |z| over the %d gated comparisons: %.2f   (the largest of %d independent standard normals has median %.2f)"
          % (gated, worst, gated, math.sqrt(2.0) * erfinv(0.5 ** (1.0 / gated))))
    if ERRORS == 0 and worst < 3.0:
        print("KILL_GATE_VERDICT: ITERATED_XOR_STATIONARY_COLLAPSE -- the m-step boundary-XOR law is the composition of "
              "one-step laws, open orbits match the synthetic 40-bit walks, and cycle vertices match valuation-matched "
              "random vertices; Open Ground #5 is killed in one stage.")
    elif ERRORS == 0:
        print("KILL_GATE_VERDICT: NOT_KILLED -- some |z| >= 3; see the table.")
    print("checks = %d   total_errors = %d   elapsed = %.1fs" % (CHECKS, ERRORS, time.perf_counter() - t0))
    return 1 if ERRORS else 0


if __name__ == "__main__":
    sys.exit(main())
