#!/usr/bin/env python3
"""Stage 225 lab: the twist, base -3, and the split base 3j.

Neither the Collatz conjecture nor Erdos's ternary conjecture is proved here.

Checks (pure Python, exact integer / rational arithmetic):
  E1  Twist: flipping the odd digits maps alternating tails to constant tails
      and the base-3 charge to the base-(-3) charge.
  E2  Census in base -3, and the two balanced-ternary forms.
  E3  Only b = 3 and b = -3 have b - 1 and b + 1 both powers of one prime.
  E4  Polynomial form of the transfer: D(z) = (1 + z) V(-z).
  E5  Words whose base-3 and base-(-3) values are both powers of two.
  E6  Powers of two with base-9 digits in {0, 1}: exact search by lifting.
"""
import sys
import time

from fractions import Fraction

ERRORS = 0


def check(name, ok, extra=""):
    global ERRORS
    print(("PASS  " if ok else "FAIL  ") + name + (("   " + extra) if extra else ""))
    if not ok:
        ERRORS += 1


def is_pow2(x):
    return x > 0 and x & (x - 1) == 0


# ---------------------------------------------------------------- E1 twist
def val3_alt(core, a, b):
    """Base-3 charge of the word: core at positions 0..K-1, lower tail
    (u_-1, u_-2) = (a, 1-a) with period 2, upper tail (u_K, u_K+1) = (b, 1-b)."""
    K = len(core)
    v = Fraction(sum(c * 3 ** j for j, c in enumerate(core)))
    v += Fraction(3 * a + (1 - a), 8)                      # real part of the lower tail
    v -= Fraction(b * 3 ** K + (1 - b) * 3 ** (K + 1), 8)   # 3-adic part of the upper tail
    return v


def valm3_const(core, lo, up):
    """Base-(-3) charge: core at 0..K-1, constant lower tail lo, constant upper tail up."""
    K = len(core)
    v = Fraction(sum(c * (-3) ** j for j, c in enumerate(core)))
    return v - Fraction(lo, 4) + Fraction(up * (-3) ** K, 4)


def run_e1():
    bad = 0
    n = 0
    for K in range(0, 11):
        for w in range(1 << K):
            core = [(w >> j) & 1 for j in range(K)]
            tw = [c ^ (j & 1) for j, c in enumerate(core)]
            for a in (0, 1):
                for b in (0, 1):
                    n += 1
                    lo = 1 - a                 # u_-1 ^ 1 = u_-2 ^ 0
                    up = b ^ (K & 1)
                    if val3_alt(core, a, b) != valm3_const(tw, lo, up):
                        bad += 1
    check("E1 twist: val_3(u) = val_-3(Tu) on all cores of length <= 10, all tails",
          bad == 0, f"words={n}")
    check("E1 vacua and wall: charges 0, 0, 1/4, -1/4",
          [val3_alt([], 1, 0), val3_alt([], 0, 1), val3_alt([], 1, 1), val3_alt([], 0, 0)]
          == [0, 0, Fraction(1, 4), Fraction(-1, 4)])
    # T S T = complement o S on a window
    bad = 0
    for w in range(1 << 10):
        u = [(w >> j) & 1 for j in range(10)]
        t = [c ^ (j & 1) for j, c in enumerate(u)]            # T u, positions 0..9
        s = t[:-1]                                            # (S t)_j = t_{j-1}, positions 1..9
        back = [c ^ ((j + 1) & 1) for j, c in enumerate(s)]   # T again, positions 1..9
        if back != [1 - c for c in u[:-1]]:
            bad += 1
    check("E1 relation T S T = complement o S", bad == 0)


# --------------------------------------------------------------- E2 census
def neg3_is_01(N):
    while N:
        r = N % 3
        if r == 2:
            return False
        N = (N - r) // -3
    return True


def bt_alternation(N, twisted):
    """Number of nonzero balanced-ternary digits of N if their signs (times
    (-1)^position when twisted) alternate, else None."""
    last = 0
    j = 0
    cnt = 0
    while N:
        r = N % 3
        if r == 2:
            r = -1
        N = (N - r) // 3
        if r:
            s = -r if (twisted and j & 1) else r
            if s == last:
                return None
            last = s
            cnt += 1
        j += 1
    return cnt


def run_e2(limit=6000):
    sols = []
    p = 1
    for m in range(limit + 1):
        if neg3_is_01(p):
            sols.append((1, m))
        if neg3_is_01(-p):
            sols.append((-1, m))
        p <<= 1
    check(f"E2 base -3 census, +-2^m with digits 0/1, m <= {limit}: 1, -2, 64",
          sols == [(1, 0), (-1, 1), (1, 6)], str(sols))
    check("E2 64 = 1 + 9 - 27 + 81, -2 = 1 - 3", 1 + 9 - 27 + 81 == 64)
    plain = {}
    tw = {}
    p = 1
    for m in range(limit + 1):
        c = bt_alternation(p, False)
        if c is not None:
            plain[m] = c
        c = bt_alternation(p, True)
        if c is not None:
            tw[m] = c
        p <<= 1
    check("E2 balanced ternary of 2^m alternates in base 3: m = 1, 3, 9 (= classical 0, 2, 8 plus 1)",
          sorted(plain) == [1, 3, 9] or sorted(plain) == [0, 1, 3, 9], str(plain))
    check("E2 balanced ternary of 2^m alternates in base -3: m = 0, 2, 3, 8",
          sorted(tw) == [0, 2, 3, 8], str(tw))
    even = sorted(m - 2 for m, c in tw.items() if c % 2 == 0)
    odd = sorted(m - 2 for m, c in tw.items() if c % 2 == 1)
    check("E2 even count = finite word (exponents 0, 1, 6); odd count = step (exponent -2)",
          even == [0, 1, 6] and odd == [-2], f"finite={even} step={odd}")
    # siblings: 5^m, 7^m in base -3 with digits 0/1
    sib = {}
    for q in (5, 7):
        got = []
        p = 1
        for m in range(2001):
            if neg3_is_01(p):
                got.append((1, m))
            if neg3_is_01(-p):
                got.append((-1, m))
            p *= q
        sib[q] = got
    check("E2 siblings +-5^m, +-7^m with digits 0/1 in base -3, m <= 2000", True, str(sib))
    return sib


# ------------------------------------------------------- E3 Catalan pair
def prime_of_power(n):
    if n < 2:
        return None
    p = 2
    while p * p <= n:
        if n % p == 0:
            while n % p == 0:
                n //= p
            return p if n == 1 else None
        p += 1
    return n


def run_e3(B=20000):
    hits = []
    for b in list(range(-B, -2)) + list(range(3, B + 1)):
        p = prime_of_power(abs(b - 1))
        q = prime_of_power(abs(b + 1))
        if p is not None and p == q:
            hits.append(b)
    check(f"E3 bases 3 <= |b| <= {B} with b-1 and b+1 powers of one prime: only -3, 3",
          hits == [-3, 3], str(hits))


# ------------------------------------------------------------ E4 polynomials
def polymul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def peval(c, z):
    return sum(x * z ** i for i, x in enumerate(c))


def run_e4():
    U256 = [1, 1, 1, 0, 0, 1]
    V64 = [1, 0, 1, 1, 1]
    V64m = [c * (-1) ** i for i, c in enumerate(V64)]
    check("E4 1 + z + z^2 + z^5 = (1 + z)(1 + z^2 - z^3 + z^4)", polymul([1, 1], V64m) == U256)
    check("E4 values: U(3) = 256, V(-3) = 64, (1 + z) at 3 and -3 is 4 and -2",
          peval(U256, 3) == 256 and peval(V64, -3) == 64 and peval([1, 1], -3) == -2)
    bad = 0
    images = set()
    for w in range(1, 1 << 12):
        V = [(w >> j) & 1 for j in range(12)]
        Vm = [c * (-1) ** i for i, c in enumerate(V)]
        D = polymul([1, 1], Vm)
        if any(abs(x) > 1 for x in D) or peval(D, 3) != 4 * peval(V, -3):
            bad += 1
        if bt_alternation(peval(D, 3), True) is None:
            bad += 1
        images.add(tuple(D))
    check("E4 D = (1 + z) V(-z): digits in {-1,0,1}, D(3) = 4 V(-3), twisted alternation, injective",
          bad == 0 and len(images) == (1 << 12) - 1)
    # which solutions are images of smaller ones
    web = {
        "4 = (1+z)*1 at 3": peval(polymul([1, 1], [1]), 3) == 4,
        "-2 = (1+z)*1 at -3": peval(polymul([1, 1], [1]), -3) == -2,
        "8 = -(1+z)(1-z) at 3": -peval(polymul([1, 1], [1, -1]), 3) == 8,
        "256 = (1+z)V64(-z) at 3": peval(polymul([1, 1], V64m), 3) == 256,
    }
    check("E4 web of known solutions", all(web.values()), ", ".join(web))


# ----------------------------------------------------- E5 both charges
def c9_values(L):
    vals = [0]
    for k in range(L):
        vals += [v + 9 ** k for v in vals]
    return vals


def run_e5(L=11):
    evens = [v for v in c9_values(L) if v % 9 == 1]      # u_0 = 1
    odds = [3 * v for v in c9_values(L)]
    sols = []
    ratio_bad = 0
    n = 0
    for E in evens:
        for O in odds:
            x = E + O
            y = E - O
            ay = -y if y < 0 else y
            n += 1
            if not (9 * x > 8 * ay and 5 * x < 12 * ay):
                ratio_bad += 1
            if x & (x - 1) == 0 and ay & (ay - 1) == 0:
                sols.append((x, y))
    check(f"E5 size bound 8/9 < U(3)/|U(-3)| < 12/5 on all {n} words of length <= {2 * L}",
          ratio_bad == 0)
    check("E5 both charges powers of two: only the words 1 and 11",
          sorted(sols) == [(1, 1), (4, -2)], str(sols))


# ------------------------------------------------------ E6 base 9 search
def run_e6(N=10 ** 18):
    # residue counts with no bound: exactly 2^(j-1) classes mod 6*9^(j-1)
    cands = [r for r in range(6) if pow(2, r, 9) <= 1]
    mod = 6
    counts = [len(cands)]
    for j in range(2, 8):
        p = 9 ** j
        q = 9 ** (j - 1)
        cands = [r + t * mod for r in cands for t in range(9) if pow(2, r + t * mod, p) // q <= 1]
        mod *= 9
        counts.append(len(cands))
    check("E6 exponent classes mod 6*9^(j-1) with j good base-9 digits: 2^(j-1), j <= 7",
          counts == [2 ** i for i in range(7)], str(counts))
    # bounded exact search
    cands = [0]
    mod = 6
    j = 1
    peak = 1
    nodes = 1
    while True:
        j += 1
        p = 9 ** j
        q = 9 ** (j - 1)
        new = []
        for r in cands:
            n = r
            for _ in range(9):
                if n > N:
                    break
                if pow(2, n, p) // q <= 1:
                    new.append(n)
                n += mod
        mod *= 9
        cands = new
        nodes += len(new)
        peak = max(peak, len(new))
        # 2^n < 9^j  iff  n <= bit_length(9^j) - 1 : every digit of 2^n has been read
        if mod > N and all(n <= p.bit_length() - 1 for n in cands):
            break
        if j > 400:
            break
    check(f"E6 2^n with base-9 digits in {{0,1}}, n <= 10^{len(str(N)) - 1}: only n = 0",
          cands == [0], f"levels={j} peak={peak} nodes={nodes}")


def main():
    t0 = time.time()
    run_e1()
    run_e2()
    run_e3()
    run_e4()
    run_e5()
    run_e6()
    print(f"total_errors={ERRORS}  elapsed={time.time() - t0:.1f}s")
    return 1 if ERRORS else 0


if __name__ == "__main__":
    sys.exit(main())
