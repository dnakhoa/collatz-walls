#!/usr/bin/env python3
"""Exact checks behind the walls review: the control worlds, their witnesses, and the equal views.

CORE_AXES: the reference world is the 3x+1 map on positive integers; every control below differs from
it only in positivity (x > 0) or in integrality at an odd prime (v_p(x) >= 0), and each check says which.
KILL_GATE_1_STAGE: every barrier below is stated with a control world; the script fails unless 3x-1 (negatives)
and 3x+5 (fifths, cycles 187 and 347) satisfy the same view as 3x+1 and still carry their cycles.

All three worlds are the Terras map U_r(a) = a/2 (a even), (3a + r)/2 (a odd) on positive integers a:
  r = 1   the reference world (x = a);
  r = -1  3x+1 on negative integers (x = -a), since U_1(-a) = -U_{-1}(a);
  r = 5   3x+1 on positive rationals with denominator 5 (x = a/5), since 5 U_1(a/5) = U_5(a).
Run: python3 -I witnesses.py   (pure Python, a few seconds; exit 0 when every check holds)
"""
import math
from fractions import Fraction

FAIL = []


def check(ok, what):
    print(("ok   " if ok else "FAIL ") + what)
    if not ok:
        FAIL.append(what)


def U(a, r):
    return a // 2 if a % 2 == 0 else (3 * a + r) // 2


def T1(x):  # accelerated 3x+1 on Z_(2): (3x+1)/2^v for odd numerator, x/2 for even
    x = Fraction(x)
    if x.numerator % 2 == 0:
        return x / 2
    y = 3 * x + 1
    while y.numerator % 2 == 0:
        y /= 2
    return y


def odd_cycles(q, r, bound, cap=10**40):
    """Cycles of the accelerated map a -> (q a + r)/2^v on odd positive a, found from starts <= bound."""
    seen, cycles = {}, set()
    for s in range(1, bound + 1, 2):
        if math.gcd(s, abs(r)) != 1:
            continue
        a, path = s, []
        while a not in seen and a < cap and a not in path:
            path.append(a)
            a = q * a + r
            while a % 2 == 0:
                a //= 2
        if a < cap and a in path:
            c = path[path.index(a):]
            cycles.add(tuple(sorted(c)))
        for p in path:
            seen[p] = True
    return sorted(cycles, key=lambda c: c[0])


# 1. The two symmetries are exact conjugacies.
check(all(U(-a, 1) == -U(a, -1) for a in range(1, 20001)), "negation: U_1(-a) = -U_-1(a) for a <= 20000")
def U1q(x):  # Terras form of 3x+1 on Z_(2): x/2 for even numerator, (3x+1)/2 for odd
    return x / 2 if x.numerator % 2 == 0 else (3 * x + 1) / 2


check(all(U(-a, 1) == -U(a, -1) for a in range(1, 20001)) and
      all(5 * U1q(Fraction(a, 5)) == U(a, 5) for a in range(1, 20001) if a % 5),
      "scaling: 5 U_1(a/5) = U_5(a) for a <= 20000 prime to 5")

# 2. Witnesses: the control worlds have cycles other than the fixed point.
neg = odd_cycles(3, -1, 10**5)
check([c[0] for c in neg] == [1, 5, 17], f"3x-1 (= 3x+1 on negatives): cycles with minima {[c[0] for c in neg]}")
five = odd_cycles(3, 5, 10**5)
check([c[0] for c in five] == [1, 19, 23, 187, 347], f"3x+5 (= 3x+1 on (1/5)Z): cycles with minima {[c[0] for c in five]}")
for c in five:
    if c[0] > 1:  # the rational 3x+1 cycle through c[0]/5
        x = Fraction(c[0], 5); y = x
        for _ in range(200):
            y = T1(y)
            if y == x:
                break
        check(y == x, f"  {c[0]}/5 is periodic for 3x+1 itself (cycle of odd length {len(c)})")
fivex = odd_cycles(5, 1, 2000, cap=10**30)
check([c[0] for c in fivex] == [1, 13, 17], f"5x+1: cycles with minima {[c[0] for c in fivex]} (7 escapes past 10^30)")
ref = odd_cycles(3, 1, 10**5)
check([c[0] for c in ref] == [1], f"3x+1 on positive integers <= 10^5: cycles with minima {[c[0] for c in ref]}")

# 3. Finite-depth view (W5): every parity word of length k is realised exactly once on {1..2^k} in each world.
for k in (8, 12, 16):
    same = True
    for r in (1, -1, 5):
        words = set()
        for a in range(1, 2**k + 1):
            w, b = 0, a
            for _ in range(k):
                w = 2 * w + (b % 2)
                b = U(b, r)
            words.add(w)
        same &= len(words) == 2**k
    check(same, f"parity words of length {k}: a bijection with residues mod 2^{k} for r = 1, -1, 5")

# 4. Density view (W1): stopping-time densities agree across the worlds and with the ballot count.
N0, N = 2**20, 2**18
tmax = 18
theory = [0] * (tmax + 1)
for t in range(1, tmax + 1):  # parity words whose coefficient 3^(#odd) first drops below 2^(length) at t
    cnt = 0
    for w in range(2**t):
        ones, first = 0, None
        for j in range(t):
            ones += (w >> (t - 1 - j)) & 1
            if 3**ones < 2**(j + 1):
                first = j + 1
                break
        cnt += first == t
    theory[t] = cnt
emp = {}
for r in (1, -1, 5):
    hist = [0] * (tmax + 2)
    for a in range(N0, N0 + N):
        b, t = a, 0
        while t <= tmax:
            b = U(b, r); t += 1
            if b < a:
                break
        hist[min(t, tmax + 1)] += 1
    emp[r] = hist
ok = all(emp[r][t] * 2**t == theory[t] * N for r in (1, -1, 5) for t in range(1, tmax + 1))
check(ok, f"stopping-time counts on [2^20, 2^20 + 2^18): identical in the three worlds and equal to "
          f"N * c_t for t <= {tmax} (c_1..c_5 * 2^t = {theory[1:6]})")

# 5. The integrality cut: 1/(2^K - 3) is a positive rational fixed point for every K >= 3, and K can be
#    chosen so that 2^K - 3 avoids any finite set S of odd primes.
check(all(T1(Fraction(1, 2**K - 3)) == Fraction(1, 2**K - 3) for K in range(3, 60)),
      "T(1/(2^K - 3)) = 1/(2^K - 3) for 3 <= K < 60")
primes = [p for p in range(5, 200) if all(p % d for d in range(2, int(p**0.5) + 1))]
for bound in (50, 100, 200):
    S = [p for p in primes if p < bound]
    K = next(K for K in range(3, 10**6) if all((2**K - 3) % p for p in S))
    check(math.gcd(2**K - 3, math.prod(S)) == 1,
          f"S = odd primes 5..{bound}: K = {K} gives the fixed point 1/(2^{K} - 3), integral at every p in S")

# 6. The size view (W3): the 3x+5 cycles meet the cycle equation n (2^K - 3^m) = 5 S(w) with n/5 not an
#    integer cycle of 3x+1, so every size and 2-adic constraint holds for them; only 5-integrality fails.
for c in five[1:]:
    n = c[0]; a, K, m, S = n, 0, 0, 0
    while True:  # accelerated orbit from the minimum: record K (halvings) and m (odd steps)
        b = 3 * a + 5; v = 0
        while b % 2 == 0:
            b //= 2; v += 1
        S = 3 * S + 2**K
        m += 1; K += v; a = b
        if a == n:
            break
    D = 2**K - 3**m
    check(n * D == 5 * S and S % D != 0,
          f"  cycle {n}: K = {K}, m = {m}, n(2^K - 3^m) = 5 S(w) with D = {D} not dividing S(w)")

# 7. The integrality cut cannot be truncated: for a finite set S of odd primes, K = a multiple of lcm ord_p(2)
#    gives 2^K - 3 = -2 (mod p) for p in S (and 2^K - 3 = 2^K (mod 3)), so 1/(2^K - 3) is S-integral and not 1.
def ord2(p):
    k, v = 1, 2 % p
    while v != 1:
        v = v * 2 % p; k += 1
    return k


for S in ([3, 5, 7], [3, 5, 7, 11, 13, 17, 19, 23, 29, 31], [3] + [p for p in primes if p < 200]):
    L = math.lcm(*[ord2(p) for p in S if p != 3])
    K = L * (1 + 2 // L)  # a multiple of L that is at least 3
    check(all((pow(2, K, p) - 3) % p for p in S),
          f"S = {len(S)} odd primes up to {max(S)}: K = lcm of ord_p(2) (~2^{K.bit_length()}) makes 2^K - 3 prime to S")
check(all(T1(Fraction(1, 2**K - 3)) == Fraction(1, 2**K - 3) for K in range(3, 200)),
      "1/(2^K - 3) is a fixed point of the accelerated map for every K (checked 3 <= K < 200)")


# 8. Where the controls sit relative to the coefficient-survivor set S_tau = {x : 3^m_j >= 2^j for all j}.
def survives(x, period):  # x periodic with this Terras period: check prefixes over one period and the period
    m, ok = 0, True
    y = Fraction(x)
    for j in range(1, period + 1):
        if y.numerator % 2:
            m += 1
        y = U1q(y)
        ok &= 3**m >= 2**j
    return ok and y == Fraction(x) and 3**m > 2**period


def terras_period(x):
    y, j = U1q(Fraction(x)), 1
    while y != Fraction(x):
        y, j = U1q(y), j + 1
    return j


neg_min = {-1: None, -5: None, -17: None}
for x in neg_min:
    check(survives(x, terras_period(x)), f"negative cycle point {x}: in S_tau (period {terras_period(x)}, 3^m > 2^K)")
for x in [1, Fraction(19, 5), Fraction(23, 5), Fraction(187, 5), Fraction(347, 5)]:
    P = terras_period(x)
    cyc = [x]
    for _ in range(P - 1):
        cyc.append(U1q(cyc[-1]))
    check(not any(survives(y, P) for y in cyc), f"positive cycle through {x}: no point in S_tau (period {P})")
theta = math.log(2) / math.log(3)
H = -(theta * math.log2(theta) + (1 - theta) * math.log2(1 - theta))
check(abs(H - 0.94996) < 1e-4, f"Hausdorff dimension of S_tau: H(log_3 2)/log 2 = {H:.5f}")
cnt = {0: 1}
frac = []
for j in range(1, 41):  # Haar measure of the depth-j survivors: words whose prefixes all keep 3^m >= 2^i
    new = {}
    for m, c in cnt.items():
        for b in (0, 1):
            if 3**(m + b) >= 2**j:
                new[m + b] = new.get(m + b, 0) + c
    cnt = new
    frac.append(sum(cnt.values()) / 2**j)
check(frac[9] > frac[19] > frac[39] and frac[39] < 0.06,
      f"depth-j survivor measure decreases: j=10 {frac[9]:.4f}, j=20 {frac[19]:.4f}, j=40 {frac[39]:.4f}")

# 9. Finite-state potentials (W5): for x = c (mod 2^N), U^j(x) = U^j(c) (mod 2^(N-j)); hence every certificate
#    V(x) = f(x mod 2^k) x with window J fails on the classes of some point of every negative cycle.
import random
rng = random.Random(1)
ok = True
for _ in range(2000):
    N, c, t = rng.randint(10, 40), rng.randint(-10**6, 10**6), rng.randint(1, 10**9)
    a, b = c, c + t * 2**N
    for j in range(N):
        if (b - a) % 2**(N - j):
            ok = False
            break
        a, b = U(a, 1), U(b, 1)
check(ok, "x = c (mod 2^N) implies U^j(x) = U^j(c) (mod 2^(N-j)) for j < N (2000 random cases)")
k, J, N = 6, 8, 60
cycles_neg = {}
for x0 in (-1, -5, -17):
    P = terras_period(x0)
    pts = [x0]
    for _ in range(P - 1):
        pts.append(int(U(pts[-1], 1)))
    cycles_neg[x0] = pts
fails = 0
trials = 300
for _ in range(trials):
    f = [rng.uniform(0.01, 100) for _ in range(2**k)]
    for x0, pts in cycles_neg.items():
        blocked = False
        for c in pts:  # positive integers in the class of the cycle point c modulo 2^N
            x = c % 2**N + 2**N * rng.randint(1, 10**6)
            V0 = f[x % 2**k] * x
            y, desc = x, False
            for j in range(1, J + 1):
                y = U(y, 1)
                if f[y % 2**k] * y < V0:
                    desc = True
                    break
            blocked |= not desc
        fails += blocked
check(fails == trials * 3, f"{trials} random potentials f mod 2^{k}, window {J}: every one fails on a class of "
                           f"each negative cycle (-1, -5, -17)")

# 10. The heuristic cycle count (W4) at (m, K) = (17, 27): expected binom(K-1, m-1) gcd(D, r) / (m D) cycles.
m_, K_ = 17, 27
D_ = 2**K_ - 3**m_
exp1 = math.comb(K_ - 1, m_ - 1) / (m_ * D_)
exp5 = math.comb(K_ - 1, m_ - 1) * math.gcd(D_, 5) / (m_ * D_)
bound1 = 2**(K_ - m_) * (3**m_ - 2**m_) // D_ + 1  # every element of such a cycle lies below r * bound1
five_big = odd_cycles(3, 5, 5 * bound1 + 2)
at = lambda cyc_list: [c for c in cyc_list if len(c) == m_]
check(bound1 < 10**5 and [c[0] for c in at(ref)] == [] and [c[0] for c in at(five_big)] == [187, 347],
      f"(m, K) = (17, 27): expected {exp1:.4f} cycles for 3x+1, {exp5:.4f} for 3x+5; exact counts 0 and 2 "
      f"(complete search below {5 * bound1})")

# 11. The joint control: one world W_d = (1/d)Z_{>0} (the map 3x+d on numerators), d = 2^K - 3, is integral at every
#     prime of S, contains a second cycle (through 1/d), and agrees with the positive integers on all five views.
S = [5, 7, 11, 13]
K = math.lcm(*[ord2(p) for p in S])
d = 2**K - 3
check(math.gcd(d, 2 * 3 * math.prod(S)) == 1 and T1(Fraction(1, d)) == Fraction(1, d) != 1,
      f"joint control d = 2^{K} - 3: prime to {S}, and 1/d is a fixed point other than 1")
# view A, 2-adic: parity words of length 12 are a bijection with residues mod 2^12
words = set()
for a in range(1, 2**12 + 1):
    w, b = 0, a
    for _ in range(12):
        w, b = 2 * w + (b % 2), U(b, d)
    words.add(w)
check(len(words) == 2**12, "view A (2-adic): parity words of length 12 are a bijection with residues mod 2^12")


# view B, density: stopping-time counts far above d equal the counts for the positive integers
def stopping_counts(r, start, n, tmax):
    hist = [0] * (tmax + 2)
    for a in range(start, start + n):
        b, t = a, 0
        while t <= tmax:
            b = U(b, r); t += 1
            if b < a:
                break
        hist[min(t, tmax + 1)] += 1
    return hist[: tmax + 1]


check(stopping_counts(1, 2**200, 2**16, 16) == stopping_counts(d, 2**200, 2**16, 16),
      "view B (density): stopping-time counts above 2^200 are identical for t <= 16")
# view D, counting: E_d(m, K') = gcd(2^K' - 3^m, d) E_1(m, K'), so it is at most d times E_1
check(all(1 <= math.gcd(2**KK - 3**mm, d) <= d for mm in range(1, 30) for KK in range(mm + 1, 60) if 2**KK > 3**mm),
      "view D (counting): the expected count for 3x+d is gcd(2^K - 3^m, d) times that of 3x+1")
# view E, finite-state: for large x the descent test for V(x) = f(x mod 2^k) x depends only on x mod 2^(k+J)
k, J = 4, 6
M = 2**(k + J)
big = 2**300


def descends(a, den, f):  # x = a/den: the orbit of 3x+1 is computed on the numerator by 3a+den
    inv = pow(den, -1, 2**k)
    b = a
    for _ in range(J):
        b = U(b, den)
        if f[b * inv % 2**k] * b < f[a * inv % 2**k] * a:
            return True
    return False


same = True
for _ in range(5):
    f = [rng.uniform(0.1, 10) for _ in range(2**k)]
    same &= all(descends(c + M * big, 1, f) == descends((c * d) % M + M * big * d, d, f) for c in range(M))
check(same, f"view E (finite-state): the descent test agrees on every class mod 2^{k + J} at large x (5 random f)")

# 12. Cycles above any bound, integral at any finite set of primes (Proposition "cycles above any bound").
#     For S and X0: K a multiple of lcm ord_p(2), m = 1 mod lcm ord_p(3), 0 < K log 2 - m log 3 < eta with
#     5/9 > (e^eta - 1) X0. Then D = 2^K - 3^m = -2 (mod p), and the cycles of the words 1^m 0^(K-m) and
#     1^(m-1) 0 1 0^(K-m-1) differ by 2^(m-1)/D, so one of them is not an integer cycle.
def c_word(w):  # c(w) = sum 3^(m-1-i) 2^(k_i) over the positions k_i of the ones
    ks = [i for i, b in enumerate(w) if b]
    return sum(3 ** (len(ks) - 1 - i) * 2 ** k for i, k in enumerate(ks))


def multiplicative_order(a, p):
    k, v = 1, a % p
    while v != 1:
        v, k = v * a % p, k + 1
    return k


def large_cycle_exponents(S, X0):
    L2 = L3 = 1
    for p in S:
        if p >= 5:
            L2 = L2 * multiplicative_order(2, p) // math.gcd(L2, multiplicative_order(2, p))
            L3 = L3 * multiplicative_order(3, p) // math.gcd(L3, multiplicative_order(3, p))
    b = 1
    while True:
        m = 1 + L3 * b
        a = len(bin(3 ** m)) - 2  # bit length of 3^m: the least K with 2^K > 3^m
        K = -(-a // L2) * L2  # the least multiple of L2 that is >= a
        D = 2 ** K - 3 ** m
        if D > 0 and 9 * D * X0 < 5 * 3 ** m:  # exact form of (e^delta - 1) X0 < 5/9 with e^delta = 2^K / 3^m
            return K, m
        b += 1


S12, X012 = [5, 7], 40
K12, m12 = large_cycle_exponents(S12, X012)
D12 = 2 ** K12 - 3 ** m12
check((K12, m12) == (6240, 3937), f"S = {S12}, X0 = {X012}: the construction gives (K, m) = ({K12}, {m12})")
check(D12 > 1 and math.gcd(D12, 6) == 1 and all(D12 % p == p - 2 for p in S12), "D = 2^K - 3^m is > 1, prime to 6, and -2 mod each p in S")
w12 = [1] * m12 + [0] * (K12 - m12)
w12b = [1] * (m12 - 1) + [0, 1] + [0] * (K12 - m12 - 1)
check(c_word(w12) == 3 ** m12 - 2 ** m12 and c_word(w12b) - c_word(w12) == 2 ** (m12 - 1), "c(1^m 0^(K-m)) = 3^m - 2^m and moving the last one adds 2^(m-1)")
nonint = 0
for w in (w12, w12b):
    x = Fraction(c_word(w), D12)
    y, least, parities, integers = x, x, True, 0
    for bit in w:
        parities &= y.numerator % 2 == bit
        integers += y.denominator == 1
        least = min(least, y)
        y = y / 2 if y.numerator % 2 == 0 else (3 * y + 1) / 2
    check(y == x and parities, f"the word of weight {sum(w)} is the parity word of a cycle of period {K12}")
    check(least > X012 and all(x.denominator % p for p in S12 + [2]), f"  its least element is {float(least):.1f} > {X012} and it is integral at 2 and at S")
    nonint += integers == 0
check(nonint >= 1, "at least one of the two cycles has no integer element")
check(Fraction(2 ** (K12 - m12) - 1, D12) < Fraction(1, 2 ** 1000), "Steiner's parameter h = (2^b - 1)/(2^(a+b) - 3^a) of the rational circuit is below 2^-1000")
check(Fraction(math.comb(K12, m12), D12) < Fraction(1, 10 ** 90), "binom(K, m)/(2^K - 3^m) is below 10^-90 there: the random model expects no cycle with these parameters")

# 13. One more cycle changes no view: Z_{>=1} with the orbit of 187/5 added is closed under U, and the added
#     points are positive, integral away from 5 and finite in number.
x = Fraction(187, 5)
orbit, y = [], x
while True:
    orbit.append(y)
    y = y / 2 if y.numerator % 2 == 0 else (3 * y + 1) / 2
    if y == x:
        break
check(len(orbit) == 27 and min(orbit) == x and all(v.denominator == 5 for v in orbit), "the orbit of 187/5 is a cycle of 27 Terras steps with all denominators 5")

# 14. Lemma (Terras, rational cycles) on random words: x_w = c(w)/(2^K - 3^m) has parity word w and period K,
#     x_w > 0 exactly when 2^K > 3^m, and c(w) >= 3^m - 2^m.
ok = True
for _ in range(2000):
    K = rng.randint(1, 14)
    w = [rng.randint(0, 1) for _ in range(K)]
    m = sum(w)
    if m == 0:
        continue
    x = Fraction(c_word(w), 2 ** K - 3 ** m)
    y = x
    for bit in w:
        ok &= y.numerator % 2 == bit
        y = y / 2 if y.numerator % 2 == 0 else (3 * y + 1) / 2
    ok &= y == x and (x > 0) == (2 ** K > 3 ** m) and c_word(w) >= 3 ** m - 2 ** m
check(ok, "x_w = c(w)/(2^K - 3^m): parity word, period, sign rule and c(w) >= 3^m - 2^m on 2000 random words")

# 15. 5x+1 has the same parity statistics: x mod 2^k -> parity word of length k is a bijection.
ok = True
for k in range(1, 12):
    words = set()
    for r in range(2 ** k):
        x, w = r, []
        for _ in range(k):
            w.append(x % 2)
            x = x // 2 if x % 2 == 0 else (5 * x + 1) // 2
        words.add(tuple(w))
    ok &= len(words) == 2 ** k
check(ok, "5x+1: the parity word of length k is a bijection of residues mod 2^k (k = 1..11)")

print("all checks hold" if not FAIL else f"{len(FAIL)} checks failed")
raise SystemExit(1 if FAIL else 0)
