#!/usr/bin/env python3
"""Stage 222: the ternary baby lock (Erdos's conjecture on ternary digits of 2^n).

Erdos: for n > 8 the ternary expansion of 2^n contains a digit 2.  Known hits:
2^0 = 1, 2^2 = 11_3, 2^8 = 100111_3.  This lab checks, in the smallest problem
that carries the same lock as Collatz, the formulas derived on paper in
STAGE222_TERNARY_BABY_LOCK.md.  Nothing here proves either conjecture.

Notation: C = integers with ternary digits in {0,1}; Sigma = its 3-adic closure;
h(k) = (4^k - 1)/3 (base-4 repunit; an isometry of Z_3); C_K = C mod 3^K;
T_K = {k mod 3^K : h(k) mod 3^K in C_K} (the "log-Cantor set", size 2^K).

Experiments
  E0  audit of the Stage 221 carry laws on negative integers
  E1  dictionary identities (n even, h, Pascal row, triangular digit law, permutation)
  E2  the completed problem: s * 2^n in Sigma for s = +-1, |n| <= 5000
  E3  fixed points of h mod 3^K and the power tower 1, 4, 256, 4^256, ...
  E4  valuation ceiling V(L) = max v_p over nonzero digit-restricted integers, with siblings
  E5  Fourier decay of T_K, least element of T_K
  E6  depth records: position of the first digit 2 in 4^k, k <= 2*10^6
  E7  arithmetic of the Fourier method: delta from gamma, and its ceiling

Needs Python 3.9+ and numpy.
"""

import math
import time
from typing import List, Tuple

import numpy as np

ALPHA = math.log(2) / math.log(3)


def digits3(x: int) -> List[int]:
    out = []
    while x:
        x, r = divmod(x, 3)
        out.append(r)
    return out


def in_c(x: int) -> bool:
    """x >= 0 has ternary digits in {0,1}."""
    while x:
        x, r = divmod(x, 3)
        if r == 2:
            return False
    return True


def low_digits_ok(x: int, m: int) -> bool:
    """the m low ternary digits of x (0 <= x < 3^m) are in {0,1}."""
    for _ in range(m):
        x, r = divmod(x, 3)
        if r == 2:
            return False
    return True


def tern(x: int) -> str:
    return "".join(map(str, reversed(digits3(x)))) or "0"


# --------------------------------------------------------------------------- E0
def run_e0() -> int:
    """Audit of Stage 221: the 'Cooper-pair' carry laws of x + 2x + 1 hold on negative integers too."""
    print("E0  audit of Stage 221: carry laws of 3x+1 on negative odd x (two's complement)")
    errs = 0

    def laws(x: int) -> Tuple[bool, bool, bool, bool]:
        nbits = x.bit_length() + 6
        k, prev = [1], 0
        for j in range(nbits):
            b = (x >> j) & 1
            k.append((b + prev + k[-1]) >> 1)
            prev = b
        y = 3 * x + 1
        recon = all(((y >> j) & 1) == (((x >> j) & 1) ^ (((x >> (j - 1)) & 1) if j else 0) ^ k[j])
                    for j in range(nbits))
        w = "".join(map(str, k))
        return recon and max(k) <= 1, k[0] == 1 and k[1] == 1, "101" not in w, "010" not in w

    rng = np.random.default_rng(221)
    big = [-(int(v) | 1) - (1 << 63) for v in rng.integers(0, 2 ** 62, size=5000)]
    cyc = [-1, -5, -7, -17, -25, -37, -55, -41, -61, -91]
    for label, xs in (("negative odd -100001..-1", range(-100001, 0, 2)),
                      ("negative 64-bit odd", big),
                      ("odd members of the cycles -1, -5, -17", cyc)):
        fails = [0, 0, 0, 0]
        cnt = 0
        for x in xs:
            cnt += 1
            for i, ok in enumerate(laws(x)):
                fails[i] += not ok
        errs += sum(fails)
        print(f"  {label}: n={cnt}, fails (carry<=1, anchor, no 101, no 010) = {fails}")
    print("  so the laws hold on the orbits that do form nontrivial cycles; they cannot forbid a cycle")
    return errs


# --------------------------------------------------------------------------- E1
def run_e1() -> int:
    print("E1  dictionary identities")
    errs = 0
    hits = [n for n in range(0, 401) if in_c(2 ** n)]
    print(f"  n <= 400 with 2^n in C: {hits}")
    errs += hits != [0, 2, 8]
    # h(k) in C  <=>  4^k in C ; h(k) = 1 + 4 + ... + 4^(k-1)
    bad = 0
    for k in range(0, 201):
        h = (4 ** k - 1) // 3
        bad += in_c(h) != in_c(4 ** k)
        bad += h != sum(4 ** i for i in range(k))
        bad += 4 ** k != sum(math.comb(k, j) * 3 ** j for j in range(k + 1))
    print(f"  h(k) in C <=> 4^k in C, h = base-4 repunit, 4^k = sum C(k,j) 3^j (k <= 200): fails = {bad}")
    errs += bad
    # triangular digit law: digit_j(4^(r + c*3^(j-1))) - c is independent of c
    bad = 0
    for j in range(1, 8):
        step = 3 ** (j - 1)
        mod = 3 ** (j + 1)
        for r in range(step):
            vals = {((pow(4, r + c * step, mod) // 3 ** j) - c) % 3 for c in range(3)}
            bad += len(vals) != 1
    print(f"  digit_j(4^k) = k_(j-1) + phi_j(lower digits of k) mod 3 (j <= 7, all residues): fails = {bad}")
    errs += bad
    # E_K : k -> h(k) mod 3^K is a permutation of Z/3^K
    bad = 0
    for K in range(1, 10):
        n = 3 ** K
        seen = set()
        e = 0
        for _ in range(n):
            seen.add(e)
            e = (4 * e + 1) % n
        bad += len(seen) != n
    print(f"  E_K(k) = h(k) mod 3^K is a permutation (K <= 9): fails = {bad}")
    errs += bad
    return errs


# --------------------------------------------------------------------------- E2
def run_e2() -> int:
    print("E2  completed problem: s * 2^n in Sigma, s = +-1, -5000 <= n <= 5000")
    errs = 0
    m = 60
    mod = 3 ** m
    hits: List[str] = []
    undecided = 0
    for n in range(-5000, 5001):
        for s in (1, -1):
            if n >= 0:
                if s == -1:
                    continue  # a negative integer ends in ...2222, never in Sigma
                x = 2 ** n if n <= 95 else pow(2, n, mod)
                if n <= 95:
                    if in_c(x):
                        hits.append(f"+2^{n}")
                elif low_digits_ok(x, m):
                    if in_c(2 ** n):
                        hits.append(f"+2^{n}")
                continue
            x = (s * pow(2, n, mod)) % mod  # s / 2^|n| mod 3^m
            if not low_digits_ok(x, m):
                continue
            # survived 60 digits: decide exactly.  The expansion of s/2^j has
            # preperiod <= 1 and period P = ord(3 mod 2^j); check P + 2 digits.
            j = -n
            p = 1
            while pow(3, p, 2 ** j) != 1:
                p += 1
                if p > 4096:
                    break
            if p > 4096:
                undecided += 1
                continue
            big = 3 ** (p + 2)
            y = (s * pow(2, n, big)) % big
            if low_digits_ok(y, p + 2):
                hits.append(f"{'+' if s > 0 else '-'}2^{n}")
    print(f"  members of Sigma: {hits}   (undecided: {undecided})")
    errs += hits != ["-2^-3", "-2^-1", "+2^0", "+2^2", "+2^8"]
    errs += undecided
    # the four structured members come from the three Catalan solutions in 2 and 3
    checks = [
        (4, 3 + 1, "4 = 3 + 1            (4 - 3 = 1)"),
        (256, 3 ** 5 + 9 + 3 + 1, "256 = 3^5 + 9 + 3 + 1  (the accident)"),
    ]
    for lhs, rhs, label in checks:
        errs += lhs != rhs
        print(f"  {label}: {lhs == rhs}")
    # -1/2 = 1/(1-3) = ...1111 and -1/8 = 1/(1-9) = ...0101
    half = (-pow(2, -1, 3 ** 20)) % 3 ** 20
    eighth = (-pow(8, -1, 3 ** 20)) % 3 ** 20
    ok1 = half == (3 ** 20 - 1) // 2
    ok2 = eighth == (9 ** 10 - 1) // 8
    print(f"  -1/2 = ...1111 (3 - 2 = 1): {ok1};  -1/8 = ...0101 (9 - 8 = 1): {ok2}")
    errs += (not ok1) + (not ok2)
    # all five are powers of x* = -1/2 : (-1/2)^j for j = 1, 3, 0, -2, -8
    print("  as powers of x* = -1/2: exponents j = 1, 3 (3-adic side) and 0, -2, -8 (integer side)")
    return errs


# --------------------------------------------------------------------------- E3
def tower(i: int, m: int) -> int:
    """i-th power-tower iterate t_0 = 1, t_(i+1) = 4^(t_i), reduced mod 3^m."""
    if m == 0:
        return 0
    if i == 0:
        return 1 % 3 ** m
    return pow(4, tower(i - 1, m - 1), 3 ** m)  # 4 has order 3^(m-1) mod 3^m


def run_e3() -> int:
    print("E3  fixed points of h and the power tower")
    errs = 0
    for K in (4, 6, 8, 10):
        n = 3 ** K
        fixed = []
        e = 0
        for k in range(n):
            if e == k:
                fixed.append(k)
            e = (4 * e + 1) % n
        star = (n - 1) // 2
        ok = 0 in fixed and 1 in fixed and star in fixed
        errs += not ok
        print(f"  K={K}: modular fixed points of E_K: {len(fixed)}; contains 0, 1, (3^K-1)/2: {ok}")
    m = 40
    star = (3 ** m - 1) // 2
    depths = []
    for i in range(0, 13):
        t = tower(i, m)
        d = 0
        diff = (t - star) % 3 ** m
        while d < m and diff % 3 == 0:
            diff //= 3
            d += 1
        depths.append(d)
    print(f"  3-adic agreement of tower iterate t_i with -1/2 (digits), i = 0..12: {depths}")
    errs += any(depths[i] < i + 1 for i in range(13))
    print(f"  t_0, t_1, t_2 = 1, 4, 256 = {tern(1)}, {tern(4)}, {tern(256)} (base 3)")
    return errs


# --------------------------------------------------------------------------- E4
def sums(base: int, digs: Tuple[int, ...], lo: int, hi: int) -> np.ndarray:
    arr = np.zeros(1, dtype=np.uint64)
    for pos in range(lo, hi):
        w = base ** pos
        arr = np.concatenate([arr + np.uint64(d * w) for d in digs])
    return arr


def ceiling_table(base: int, digs: Tuple[int, ...], p: int, lmax: int):
    """V(L) = max v_p(m) over nonzero m < base^L with digits in digs."""
    rows = []
    v = 0
    for L in range(1, lmax + 1):
        h = L // 2
        a = sums(base, digs, 0, h)
        b = sums(base, digs, h, L)
        a_nz = a[a != 0]
        b_nz = b[b != 0]

        def witness(k: int):
            mod = np.uint64(p ** k)
            z = b_nz[b_nz % mod == 0]
            if z.size:
                return int(z.min())
            if a_nz.size == 0:
                return None
            ra = a_nz % mod
            rb = (mod - (b % mod)) % mod
            common, ia, ib = np.intersect1d(ra, rb, return_indices=True)
            if common.size == 0:
                return None
            return int(a_nz[ia[0]]) + int(b[ib[0]])

        w = witness(v) if v > 0 else 1
        while True:
            nxt = witness(v + 1)
            if nxt is None:
                break
            v += 1
            w = nxt
        rows.append((L, v, w))
    return rows


def sums2(lo: int, hi: int) -> np.ndarray:
    """subset sums of 3^lo .. 3^(hi-1), reduced mod 2^64 (index bit t <-> digit lo + t)."""
    arr = np.zeros(1, dtype=np.uint64)
    for pos in range(lo, hi):
        arr = np.concatenate([arr, arr + np.uint64(3 ** pos % 2 ** 64)])
    return arr


def from_index(i: int, lo: int) -> int:
    m, t = 0, 0
    while i:
        if i & 1:
            m += 3 ** (lo + t)
        i >>= 1
        t += 1
    return m


def target_table(lmax: int):
    """V(L) for b=3, D={0,1}, p=2, exact to L=46 (residues mod 2^k only need arithmetic mod 2^64)."""
    rows = []
    v, w = 0, 1
    for L in range(1, lmax + 1):
        h = L // 2
        a = sums2(0, h)
        b = sums2(h, L)

        def witness(k: int):
            mask = np.uint64(2 ** k - 1)
            zb = np.flatnonzero((b & mask) == 0)
            zb = zb[zb != 0]
            if zb.size:
                return from_index(int(zb[0]), h)
            ra = a[1:] & mask
            rb = (~b + np.uint64(1)) & mask
            common, ia, ib = np.intersect1d(ra, rb, return_indices=True)
            if common.size == 0:
                return None
            return from_index(int(ia[0]) + 1, 0) + from_index(int(ib[0]), h)

        while v < 62:
            nxt = witness(v + 1)
            if nxt is None:
                break
            v += 1
            w = nxt
        rows.append((L, v, w))
    return rows


def tail_counts(L: int, ks) -> List[Tuple[int, int]]:
    """N_k = #{nonzero m with L digits in {0,1} : 2^k | m}."""
    h = L // 2
    a = sums2(0, h)
    b = sums2(h, L)
    out = []
    for k in ks:
        mask = np.uint64(2 ** k - 1)
        ua, ca = np.unique(a & mask, return_counts=True)
        ub, cb = np.unique((~b + np.uint64(1)) & mask, return_counts=True)
        _, ia, ib = np.intersect1d(ua, ub, return_indices=True)
        out.append((k, int((ca[ia].astype(np.int64) * cb[ib].astype(np.int64)).sum()) - 1))
    return out


def run_e4() -> int:
    print("E4  valuation ceiling V(L) = max v_p(m), m nonzero with L digits from D in base b")
    errs = 0
    rows = target_table(46)
    print("  target case b=3, D={0,1}, p=2.  random model: V = L + O(1).  a power of 2 needs V = trivial.")
    print("   L   V  V-L  trivial  witness m = 2^V * u")
    prev = -1
    for L, v, w in rows:
        trivial = ((3 ** L - 1) // 2).bit_length() - 1
        if v != prev or L % 5 == 0 or L == rows[-1][0]:
            u = w >> v
            mark = "  <- m is a power of 2" if u == 1 else ""
            print(f"  {L:2d}  {v:2d}  {v - L:+3d}   {trivial:3d}     2^{v} * {u}{mark}")
        prev = v
        errs += (w % 2 ** v != 0) or not in_c(w) or w >= 3 ** L
    exc = [v - L for L, v, _ in rows]
    print(f"  excess V-L over L = 1..46: min {min(exc)}, max {max(exc)}, mean {sum(exc) / len(exc):+.2f};"
          f"  gap to the trivial ceiling at L=46: {((3 ** 46 - 1) // 2).bit_length() - 1 - rows[-1][1]}")
    print("  tail counts at L=40: N_k = #{m : 2^k | m} against the random value 2^(L-k)")
    tc = tail_counts(40, range(20, 41, 2))
    print("    k      N_k     2^(L-k)   ratio")
    for k, n in tc:
        print(f"   {k:2d}  {n:8d}  {2 ** (40 - k):8d}   {n / 2 ** (40 - k):.3f}")
    sib = [
        (4, (0, 1), 2, 16, "b=4 D={0,1} p=2  (dependent: 4 = 2^2)"),
        (3, (0, 1), 5, 34, "b=3 D={0,1} p=5"),
        (3, (0, 1), 7, 34, "b=3 D={0,1} p=7"),
        (5, (0, 1), 2, 26, "b=5 D={0,1} p=2"),
        (5, (0, 1, 2), 2, 18, "b=5 D={0,1,2} p=2"),
    ]
    print("  siblings:                            L    V   random L*log_p|D|   trivial log_p(max)")
    for base, digs, p, lmax, label in sib:
        r = ceiling_table(base, digs, p, lmax)
        L, v, w = r[-1]
        rnd = L * math.log(len(digs)) / math.log(p)
        triv = math.log(max(digs) * (base ** L - 1) // (base - 1)) / math.log(p)
        print(f"   {label:36s} {L:2d}  {v:3d}   {rnd:8.2f}          {triv:8.2f}")
        if base == 4:
            errs += v != 2 * (L - 1)  # 4^(L-1) saturates the trivial ceiling
    return errs


# --------------------------------------------------------------------------- E5
def build_e(K: int) -> np.ndarray:
    """e[k] = h(k) mod 3^K for 0 <= k < 3^K, by h(m + i) = 4^m h(i) + h(m)."""
    n = 3 ** K
    e = np.zeros(n, dtype=np.uint64)
    m, p4, hm = 1, 4 % n, 1 % n
    while m < n:
        cnt = min(m, n - m)
        e[m:m + cnt] = (np.uint64(p4) * e[:cnt] + np.uint64(hm)) % np.uint64(n)
        hm = (p4 * hm + hm) % n
        p4 = (p4 * p4) % n
        m *= 2
    return e


def random_tree_set(K: int, rng) -> np.ndarray:
    """a random set with the same shape as T_K: every node keeps 2 of its 3 children."""
    s = np.zeros(1, dtype=np.int64)
    for j in range(K):
        x = rng.integers(0, 3, size=s.size)
        w = 3 ** j
        s = np.concatenate([s + ((x + 1) % 3) * w, s + ((x + 2) % 3) * w])
    return s


def run_e5() -> Tuple[int, float]:
    print("E5  Fourier transform of T_K over frequencies xi with 3 !| xi (zero frequency normalised to 1)")
    errs = 0
    gamma_yu = (2 * ALPHA - 1) / 4
    print(f"  proved (Yu 2026): max << 3^(-gamma K), gamma = {gamma_yu:.4f};  square-root limit alpha/2 = {ALPHA / 2:.4f}")
    print("  columns in units of 2^(-K/2).  baseline: a random set keeping 2 of 3 children at every node")
    print("   K  least k>=5  1.5^K  -log3(max)/K   rms   median    max  | baseline: median   max  | max/baseline  top peaks xi/3^K")
    rng = np.random.default_rng(222)
    mask = np.array([1, 1, 0], dtype=np.int8)
    ratio_last = 0.0
    for K in range(1, 16):
        n = 3 ** K
        if K > 1:
            mask = np.concatenate([mask, mask, np.zeros(n // 3, dtype=np.int8)])
        if K < 4:
            continue
        e = build_e(K)
        if K <= 9:  # cross-check the doubling construction against the recurrence
            x, bad = 0, 0
            for k in range(n):
                bad += int(e[k]) != x
                x = (4 * x + 1) % n
            errs += bad
        ind = mask[e].astype(np.float64)
        size = int(ind.sum())
        errs += size != 2 ** K
        nz = np.flatnonzero(ind)
        least = int(nz[nz >= 5][0])
        xi = np.arange(n // 2 + 1)
        prim = (xi % 3) != 0
        unit = 2 ** (K / 2) / size
        fp = np.abs(np.fft.rfft(ind))[prim] * unit
        mx = float(fp.max())
        top = xi[prim][np.argsort(fp)[-3:][::-1]] / n
        bmed, bmax = [], []
        for _ in range(3 if K <= 13 else 1):
            r = np.zeros(n)
            r[random_tree_set(K, rng)] = 1.0
            fr = np.abs(np.fft.rfft(r))[prim] * unit
            bmed.append(float(np.median(fr)))
            bmax.append(float(fr.max()))
        bm, bx = sum(bmed) / len(bmed), sum(bmax) / len(bmax)
        gam = -math.log(mx / 2 ** (K / 2)) / math.log(3) / K
        ratio_last = mx / bx
        print(f"  {K:2d}  {least:8d}  {1.5 ** K:6.1f}    {gam:.4f}     {float(np.sqrt((fp ** 2).mean())):.3f}  "
              f"{float(np.median(fp)):.3f}   {mx:.3f}  |      {bm:.3f}     {bx:.3f}  |    {mx / bx:.2f}       "
              + " ".join(f"{t:.4f}" for t in top))
    return errs, ratio_last


# --------------------------------------------------------------------------- E6
def run_e6() -> int:
    print("E6  depth D(k) = position of the first digit 2 of 4^k (records, 5 <= k <= 2*10^6)")
    errs = 0
    m = 80
    mod = 3 ** m
    x = pow(4, 5, mod)
    best = -1
    recs = []
    for k in range(5, 2_000_001):
        y = x
        d = 0
        while d < m:
            y, r = divmod(y, 3)
            if r == 2:
                break
            d += 1
        if d > best:
            best = d
            recs.append((k, d))
        x = (4 * x) % mod
    errs += best >= m
    print("        k   D(k)   1+log_1.5(k) (random record)   1.26*k (Erdos needs D < this)")
    for k, d in recs:
        print(f"  {k:7d}   {d:3d}        {1 + math.log(k) / math.log(1.5):6.2f}                 {2 * ALPHA * k:10.1f}")
    return errs


# --------------------------------------------------------------------------- E7
def run_e7(ratio: float) -> int:
    print("E7  what pointwise Fourier decay 3^(-gamma K) gives for #{k <= N : 4^k in C} << N^(alpha - delta)")
    errs = 0

    def delta(g: float) -> float:
        return g * (1 - ALPHA) / (1 - g)

    g_yu = (2 * ALPHA - 1) / 4
    d_yu = delta(g_yu)
    closed = (2 * ALPHA - 1) * (1 - ALPHA) / (5 - 2 * ALPHA)
    errs += abs(d_yu - closed) > 1e-12 or abs(d_yu - 0.0258536438) > 1e-9
    print("   source                 gamma    exponent alpha-delta   horizon multiple K/log3(N) = 1/(1-gamma)")
    for label, g in (("Narkiewicz (none)", 0.0), ("Yu 2026 (proved)", g_yu),
                     ("square-root limit", ALPHA / 2)):
        print(f"   {label:20s}  {g:.4f}        {ALPHA - delta(g):.4f}                  {1 / (1 - g):.3f}")
    print(f"   delta(Yu) = {d_yu:.10f} (paper: 0.0258536438);  ceiling alpha/(2-alpha) = {ALPHA / (2 - ALPHA):.4f}")
    print(f"   measured at K=15: max |That| is {ratio:.2f} times that of a random set of the same tree shape")
    print("   finiteness needs K = 1.26 N digits, i.e. a horizon multiple that grows like N / log N")
    return errs


def main() -> int:
    t0 = time.time()
    errs = 0
    errs += run_e0()
    errs += run_e1()
    errs += run_e2()
    errs += run_e3()
    errs += run_e4()
    e5, gam = run_e5()
    errs += e5
    errs += run_e6()
    errs += run_e7(gam)
    print(f"\nStage 222 complete: total_errors={errs}, elapsed={time.time() - t0:.1f}s")
    return 0 if errs == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
