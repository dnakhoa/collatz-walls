#!/usr/bin/env python3
"""Stage 223 lab: the ternary lock on the 3-adic solenoid.

Neither the Collatz conjecture nor Erdos's ternary conjecture is proved here.

A point of the solenoid Sol = (R x Z_3)/Z is written as a two-sided ternary
word  ...z2 z1 z0 . s1 s2 ...  (3-adic part z, real part s in [0,1]).
val(s, z) = s + z is defined on rational points.  Doubling is 2-to-1 on Sol
with kernel {0, tau}, tau = (1/2, -1/2) = ...111.111... .

  E1  the sheet q(n,m) = floor(2^n/3^m): digits, carries, base 6 (classical)
  E2  exclusion lemma on periodic words: c and c + tau both 0/1 only for 0, tau
  E3  torsion theorem: 2-power torsion with 0/1 digits has order 1, 2 or 8
  E4  census of dyadic points with 0/1 digits and val = +-2^n 3^a
  E5  siblings: other primes and another base

Pure Python, no third-party packages.  Exit code 0 iff total_errors == 0.
"""
import sys
import time
from math import comb

ERR = 0


def check(name, ok, detail=""):
    global ERR
    if not ok:
        ERR += 1
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))


def digits(x, base=3):
    out = []
    while x:
        out.append(x % base)
        x //= base
    return out  # least significant first


def in_c(x, base=3, maxd=1):
    while x:
        if x % base > maxd:
            return False
        x //= base
    return True


def c_list(P, base=3, maxd=1):
    """All integers below base^P with digits <= maxd."""
    out = [0]
    for i in range(P):
        p = base ** i
        out = [x + d * p for d in range(maxd + 1) for x in out]
    return out


def period_member(a, q, base=3, maxd=1):
    """True iff the purely periodic base-`base` expansion of a/q (gcd(q, base) = 1)
    uses only digits <= maxd.  Stops at the first larger digit."""
    r = a
    while True:
        r *= base
        if r // q > maxd:
            return False
        r %= q
        if r == a:
            return True


def v3(x):
    k = 0
    while x % 3 == 0:
        x //= 3
        k += 1
    return k


def run_e1():
    print("E1  the sheet q(n,m) = floor(2^n / 3^m)  (classical identities)")
    bad3 = bad6 = badc = bads = 0
    free = []
    for n in range(0, 301):
        x = 1 << n
        d = digits(x)
        L = len(d)
        carries = 0
        for m in range(0, L + 2):
            q = x // 3 ** m
            if q % 3 != (d[m] if m < L else 0):
                bad3 += 1
            c = (2 * x) // 3 ** m - 2 * q
            if c not in (0, 1):
                badc += 1
            carries += c
            if ((1 << (n + m)) // 6 ** m) % 6 != q % 6:
                bad6 += 1
        if carries != (2 * sum(d) - sum(digits(2 * x))) // 2:
            bads += 1
        if (carries == 0) != in_c(x):
            bads += 1
        if carries == 0:
            free.append(n)
    check("q mod 3 = ternary digit m of 2^n, n <= 300", bad3 == 0)
    check("q(n+1,m) - 2q(n,m) in {0,1} (carry = binary digit n+1 of 3^-m)", badc == 0)
    check("q mod 6 = base-6 digit m of 2^(n+m)", bad6 == 0)
    check("carry count = (2 s3(x) - s3(2x))/2 and zero iff 2^n in C", bads == 0)
    kum = sum(1 for n in range(0, 13)
              if v3(comb(1 << (n + 1), 1 << n)) !=
              (2 * sum(digits(1 << n)) - sum(digits(1 << (n + 1)))) // 2)
    check("Kummer: v3(C(2^(n+1), 2^n)) = carry count, n <= 12", kum == 0)
    check("carry-free rows n <= 300", free == [0, 2, 8], f"{free}")


def run_e2():
    print("E2  exclusion lemma on periodic words (period P <= 14)")
    bad = 0
    for P in range(1, 15):
        W = 3 ** P - 1
        R = W // 2
        both = [c for c in c_list(P) if in_c((c + R) % W)]
        if sorted(both) != [0, R]:
            bad += 1
    check("c and c + tau both in {0,1}^P only for c = 0 and c = tau", bad == 0)


def run_e3():
    print("E3  torsion theorem: a/2^j with ternary period in {0,1}")
    found = {}
    for j in range(1, 19):
        q = 1 << j
        mem = [a for a in range(1, q, 2) if period_member(a, q)]
        if mem:
            found[j] = mem
    check("members for j <= 18 are 1/2, 1/8, 3/8 only", found == {1: [1], 3: [1, 3]}, f"{found}")
    inv = all(pow(3, 1 << (j - 3), 1 << j) == 1 + (1 << (j - 1)) for j in range(4, 65))
    check("3^(2^(j-3)) = 1 + 2^(j-1) mod 2^j for 4 <= j <= 64", inv)
    check("j = 2: 3 = 1 + 2 mod 4;  j = 3: 5 is not a power of 3 mod 8",
          3 % 4 == 3 and 5 not in {pow(3, e, 8) for e in range(2)})
    bad = 0
    for P in range(1, 17):
        W = 3 ** P - 1
        O = W
        while O % 2 == 0:
            O //= 2
        got = sorted(c for c in c_list(P) if c % O == 0)
        want = {0, W // 2}
        if P % 2 == 0:
            want |= {W // 8, 3 * W // 8}
        if got != sorted(want):
            bad += 1
    check("0/1 words of length P <= 16 divisible by the odd part of 3^P - 1: "
          "only 0, 1..1, 01..01, 10..10", bad == 0)


def adic_word(p, q):
    """3-adic digits of p/q, q a power of 2, least significant first.
    Returns (transient, period), or None as soon as a digit 2 appears."""
    inv = 1 if q % 3 == 1 else 2
    seen = {}
    ds = []
    while True:
        if abs(p) <= q:  # from here p stays in [-q, q]
            if p in seen:
                k = seen[p]
                return ds[:k], ds[k:]
            seen[p] = len(ds)
        d = (p * inv) % 3
        if d == 2:
            return None
        ds.append(d)
        p = (p - d * q) // 3


RIGHT = {0: "00", 4: "11", 1: "01", 3: "10"}  # 8s -> one period of s, most significant first


def canonical(trans, per, s8):
    """Shift-invariant name (left tail, core, right tail) of the two-sided word.
    The left tail ends where period 2 first breaks (reading towards the right);
    the right tail starts where period 2 holds from there on."""
    per2 = per * 2 if len(per) == 1 else per
    lsb = trans + [per2[i % 2] for i in range(8)]
    S = "".join(str(d) for d in reversed(lsb)) + RIGHT[s8] * 6
    i = next(k for k in range(2, len(S)) if S[k] != S[k - 2])
    jr = len(S) - 2
    while jr > 0 and S[jr - 1] == S[jr + 1]:
        jr -= 1
    j = max(i, jr)
    return S[i - 2:i], S[i:j], S[j:j + 2]


def census(sign, nmin, nmax, amax):
    found = {}
    longper = 0
    for s8 in (0, 4, 1, 3):
        for n in range(nmin, nmax + 1):
            k = max(3, -n)
            q = 1 << k
            for a in range(0, (amax if s8 else 0) + 1):
                p = sign * 3 ** a * (1 << (n + k)) - s8 * (q >> 3)
                w = adic_word(p, q)
                if w is None:
                    continue
                if len(w[1]) > 2:
                    longper += 1
                    continue
                key = canonical(w[0], w[1], s8)
                if key not in found or (a, s8) < found[key][1:]:
                    found[key] = (n, a, s8)
    return found, longper


def flip(s):
    return s.translate(str.maketrans("01", "10"))


def run_e4(nmin=-40, nmax=6000, amax=20):
    print(f"E4  census: 0/1 two-sided words with val = +-2^n 3^a, {nmin} <= n <= {nmax}, a <= {amax}")
    plus, lp = census(+1, nmin, nmax, amax)
    minus, lm = census(-1, nmin, nmax, amax)
    check("every member has tails of period 1 or 2", lp == 0 and lm == 0)
    print("    left | core | right   width  val        real part")
    for key, (n, a, s8) in sorted(plus.items(), key=lambda kv: (kv[1][0], kv[1][1], kv[0])):
        l, c, r = key
        val = f"2^{n}" + (f"*3^{a}" if a else "")
        print(f"    ..{l} | {c or '-':>8} | {r}..   {len(c):>3}   {val:<10} {s8}/8")
    ns = sorted({v[0] for v in plus.values()})
    check("sign +: classes modulo shift", True, f"{len(plus)} classes, exponents n = {ns}")
    check("no member with n < -3 (depth bound)", min(ns) >= -3)
    check("no class with a right tail of ones has n >= 0",
          not any(k[2] == "11" and v[0] >= 0 for k, v in plus.items()))
    cl = sorted(n for (n, a, s8) in plus.values() if s8 == 0 and n >= 0)
    check("classical sector (tails 0, 0) is n = 0, 2, 8", cl == [0, 2, 8], f"{cl}")
    comp = {(flip(l), flip(c), flip(r)) for (l, c, r) in plus}
    check("sign - census = digit complement of sign + census", comp == set(minus),
          f"{len(minus)} classes")
    wmax = max(len(k[1]) for k in plus)
    check("largest core width", True, f"{wmax}")


def run_e5():
    print("E5  siblings")
    for p, jmax in ((5, 7), (7, 6)):
        mem = [(a, j) for j in range(1, jmax + 1) for a in range(1, p ** j)
               if a % p and period_member(a, p ** j)]
        check(f"base 3, digits 0/1: torsion of order {p}^j, j <= {jmax}", True,
              f"{len(mem)} points {mem[:4]}")
    mem = [(a, j) for j in range(1, 15) for a in range(1, 1 << j, 2)
           if period_member(a, 1 << j, 5, 2)]
    check("base 5, digits 0/1/2: torsion of order 2^j, j <= 14", True, f"{mem}")
    counts = []
    for P in range(1, 8):
        W = 5 ** P - 1
        R = W // 2
        counts.append(sum(1 for c in c_list(P, 5, 2) if in_c((c + R) % W, 5, 2)))
    check("base 5, digits 0/1/2: words c with c + tau also admissible, P = 1..7", True, f"{counts}")
    for p in (5, 7):
        hit = [n for n in range(0, 2001) if in_c(p ** n)]
        check(f"base 3, digits 0/1: n <= 2000 with {p}^n in C", True, f"{hit}")


def main():
    t0 = time.time()
    run_e1()
    run_e2()
    run_e3()
    run_e4()
    run_e5()
    print(f"total_errors={ERR}  elapsed={time.time() - t0:.1f}s")
    sys.exit(0 if ERR == 0 else 1)


if __name__ == "__main__":
    main()
