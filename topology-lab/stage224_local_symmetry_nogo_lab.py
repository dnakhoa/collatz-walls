#!/usr/bin/env python3
"""Stage 224 lab: no third local symmetry of the ternary lock.

Neither the Collatz conjecture nor Erdos's ternary conjecture is proved here.
Tests three ideas: a lattice split (A1), local rules acting on charge (A2),
and local laws of the 2D sheet (B).

  E1  A1: the split  u + Su = (u OR Su) + (u AND Su)  on {0,1}-words
  E2  A2: every local rule F on {0,1}^Z; modulus g(F) of its charge rule
  E3  A2: exact rules are shifts; carry-free products on subshifts
  E4  blindness of a fixed modulus
  E5  B: the 2D sheet as a tiling; 0/1 rows of every width occur
  E6  A1 on the alternating sector: transfer to balanced ternary and the grammar G

A local rule of window w is a truth table `rule` (an integer):
F(u)_i = f(u_i, ..., u_{i+w-1}), f(x) = bit x of rule, x = sum u_{i+t} 2^t.
Pure Python.  Exit code 0 iff total_errors == 0.
"""
import random
import sys
import time
from fractions import Fraction
from math import gcd

ERR = 0


def check(name, ok, detail=""):
    global ERR
    if not ok:
        ERR += 1
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))


def in_c(x, base=3, maxd=1):
    while x:
        if x % base > maxd:
            return False
        x //= base
    return True


def c_list(P, base=3, maxd=1):
    out = [0]
    for i in range(P):
        p = base ** i
        out = [x + d * p for d in range(maxd + 1) for x in out]
    return out


def v2(x):
    if x == 0:
        return -1
    return (x & -x).bit_length() - 1


# ---------- two-sided words with tails of period 2 ----------

def val_str(X):
    """Value of the two-sided word whose window is X (most significant first),
    continued with period 2 on both sides, with the point after the last char."""
    d = [int(ch) for ch in X]
    core = 0
    for x in d:
        core = 3 * core + x
    left = Fraction(d[1] + 3 * d[0], 1 - 9)
    right = Fraction(3 * d[-2] + d[-1], 8)
    return core + 3 ** len(d) * left + right


def split(W):
    """(u OR Su, u AND Su) as windows; their true value is 3 * val_str(window)."""
    a = "".join(max(W[i], W[i + 1]) for i in range(len(W) - 1))
    b = "".join(min(W[i], W[i + 1]) for i in range(len(W) - 1))
    return a, b


def run_e1():
    print("E1  A1: u + Su = (u OR Su) + (u AND Su)")
    words = [("00", "1", "00"), ("00", "11", "00"), ("00", "100111", "00"),
             ("01", "1", "10"), ("01", "10", "01"), ("01", "10111", "10")]
    bad = 0
    print("    left|core|right        val(OR)/val(u)   val(AND)/val(u)")
    for lt, core, rt in words:
        W = lt * 4 + core + rt * 4
        a, b = split(W)
        u, va, vb = val_str(W), 3 * val_str(a), 3 * val_str(b)
        if va + vb != 4 * u:
            bad += 1
        a2, b2 = "".join(map(max, a, b)), "".join(map(min, a, b))
        if (a2, b2) != (a, b):
            bad += 1
        print(f"    {lt}|{core:>6}|{rt}   {str(va / u):>18} {str(vb / u):>17}")
    check("identity and idempotence of the pair map on the six solitons", bad == 0)
    L = 14
    CL = c_list(L)
    bad = 0
    joint_and, joint_or = {}, {}
    for u in CL:
        s = 3 * u
        bits_u = [(u // 3 ** i) % 3 for i in range(L + 1)]
        bits_s = [(s // 3 ** i) % 3 for i in range(L + 1)]
        a = sum(max(x, y) * 3 ** i for i, (x, y) in enumerate(zip(bits_u, bits_s)))
        b = sum(min(x, y) * 3 ** i for i, (x, y) in enumerate(zip(bits_u, bits_s)))
        if a + b != 4 * u or not in_c(a) or not in_c(b):
            bad += 1
        joint_and[(u % 8, b % 8)] = joint_and.get((u % 8, b % 8), 0) + 1
        joint_or[(u % 8, a % 8)] = joint_or.get((u % 8, a % 8), 0) + 1
    check(f"identity on all {len(CL)} words of length {L}", bad == 0)
    for nm, J in (("AND", joint_and), ("OR", joint_or)):
        check(f"(val u, val {nm}) mod 8 takes all 64 pairs: no rule mod 8",
              len(J) == 64, f"cell counts {min(J.values())}..{max(J.values())}, mean {len(CL) / 64:.0f}")
    C5 = c_list(5, 5, 2)
    bad = 0
    for u in C5:
        du = [(u // 5 ** i) % 5 for i in range(5)]
        for v in C5:
            dv = [(v // 5 ** i) % 5 for i in range(5)]
            j = sum(max(x, y) * 5 ** i for i, (x, y) in enumerate(zip(du, dv)))
            m = sum(min(x, y) * 5 ** i for i, (x, y) in enumerate(zip(du, dv)))
            if j + m != u + v:
                bad += 1
    check("sibling base 5, digits 0/1/2: the same identity on all 59049 pairs", bad == 0)


# ---------- local rules ----------

def mobius(rule, w):
    c = [(rule >> x) & 1 for x in range(1 << w)]
    for t in range(w):
        for x in range(1 << w):
            if x >> t & 1:
                c[x] -= c[x ^ (1 << t)]
    return c


def modulus(rule, w):
    """g(F): the 3-free part of the gcd of the class coefficients
    C_[T] = sum_k c_{T+k} 3^{-k}, |T| >= 2.  0 means every class vanishes."""
    c = mobius(rule, w)
    cls = {}
    for T in range(1, 1 << w):
        if bin(T).count("1") < 2:
            continue
        k = (T & -T).bit_length() - 1
        cls[T >> k] = cls.get(T >> k, 0) + c[T] * 3 ** (w - 1 - k)
    g = 0
    for v in cls.values():
        g = gcd(g, v)
    while g and g % 3 == 0:
        g //= 3
    return g


def apply(rule, w, bits):
    """3^(w-1) * val(F(u)) for the finite word u with digits `bits` (position 0 first)."""
    pad = [0] * (w - 1) + bits + [0] * (w - 1)
    tot = 0
    for j in range(len(bits) + w - 1):
        x = 0
        for t in range(w):
            x |= pad[j + t] << t
        tot += ((rule >> x) & 1) * 3 ** j
    return tot


def brute_modulus(rule, w, L):
    P = sum(((rule >> (1 << t)) & 1) * 3 ** (w - 1 - t) for t in range(w))
    g = 0
    for m in range(1 << L):
        bits = [(m >> i) & 1 for i in range(L)]
        val = sum(b * 3 ** i for i, b in enumerate(bits))
        g = gcd(g, apply(rule, w, bits) - P * val)
    while g and g % 3 == 0:
        g //= 3
    return g


def run_e2():
    print("E2  A2: local rules F on {0,1}^Z with f(0..0) = 0")
    random.seed(224)
    for w, rules, nbrute in ((3, range(0, 1 << 8, 2), None),
                             (4, range(0, 1 << 16, 2), 400),
                             (5, None, 200)):
        if rules is None:
            rules = [random.getrandbits(32) & ~1 for _ in range(20000)]
        rules = list(rules)
        hist = {}
        exact = []
        for r in rules:
            g = modulus(r, w)
            hist[g] = hist.get(g, 0) + 1
            if g == 0:
                exact.append(r)
        test = rules if nbrute is None else random.sample(rules, nbrute)
        bad = sum(1 for r in test if brute_modulus(r, w, 8) != modulus(r, w))
        kind = "all" if w < 5 else "random"
        check(f"window {w}: formula for g(F) = brute force on words of length 8",
              bad == 0, f"{len(test)} rules tested")
        shifts = sorted(sum(1 << x for x in range(1 << w) if x >> t & 1) for t in range(w))
        check(f"window {w} ({kind} {len(rules)} rules): g = 0 only for the zero rule and the {w} shifts",
              sorted(exact) == sorted([0] + shifts) if w < 5 else set(exact) <= set([0] + shifts),
              f"g histogram {dict(sorted(hist.items()))}")
    # weak form: val F mod M is a function of val mod M
    L = 12
    words = [[(m >> i) & 1 for i in range(L)] for m in range(1 << L)]
    vals = [sum(b * 3 ** i for i, b in enumerate(bits)) for bits in words]
    bad = fun_v2 = 0
    for r in range(0, 256, 2):
        img = [apply(r, 3, bits) for bits in words]
        g = modulus(r, 3)
        for M in (2, 4, 8, 5, 13):
            table = {}
            is_fun = True
            for v, y in zip(vals, img):
                if table.setdefault(v % M, y % M) != y % M:
                    is_fun = False
                    break
            if is_fun != (g % M == 0):
                bad += 1
        tab = {}
        ok = True
        for v, y in zip(vals[1:], img[1:]):
            if tab.setdefault(v2(v), v2(y)) != v2(y):
                ok = False
                break
        if ok:
            fun_v2 += 1
    check("window 3: 'val F mod M is a function of val mod M' holds iff M | g(F), M in 2,4,8,5,13",
          bad == 0)
    check("window 3: rules where v2(val F) is a function of v2(val) (length <= 12)",
          True, f"{fun_v2} of 128 (zero rule and the three shifts are 4 of them)")


def run_e3():
    print("E3  exact rules")
    C7 = c_list(7)
    good = [p for p in C7 if p and all(in_c(p * (1 + 3 ** d)) for d in range(1, 9))]
    check("p in C, p(1 + 3^d) in C for d = 1..8  =>  p is a power of 3",
          good == [3 ** j for j in range(7)], f"{good}")
    bad = 0
    for u in c_list(12):
        free = all(not ((u // 3 ** i) % 3 and (u // 3 ** (i + 1)) % 3) for i in range(12))
        if in_c(4 * u) != free:
            bad += 1
    check("4u in C iff u has no two adjacent ones (length 12)", bad == 0)


def run_e4():
    print("E4  blindness: C_L covers every residue mod M")
    out = {}
    for M in (2, 4, 8, 16, 32, 64, 5, 7, 13, 26, 80):
        seen = {0}
        L = 0
        while len(seen) < M and L < 400:
            p = pow(3, L, M)
            seen |= {(x + p) % M for x in seen}
            L += 1
        out[M] = L if len(seen) == M else None
    check("least L with C_L onto Z/M", all(v is not None for v in out.values()), f"{out}")


def run_e5():
    print("E5  B: the sheet as a tiling")
    tiles = {(a, c): divmod(2 * a + c, 3)[::-1] for a in range(3) for c in range(2)}
    check("tile (a, c) -> (a', c') with 2a + c = 3c' + a' is a bijection of 6 states",
          len(set(tiles.values())) == 6)
    bad = 0
    for n in range(0, 201):
        x = 1 << n
        m = 0
        while 3 ** m <= 4 * x:
            a = (x // 3 ** m) % 3
            c = (2 * x) // 3 ** m - 2 * (x // 3 ** m)
            a2 = (2 * x // 3 ** m) % 3
            c2 = (2 * x) // 3 ** (m + 1) - 2 * (x // 3 ** (m + 1))
            if tiles[(a, c)] != (a2, c2):
                bad += 1
            m += 1
    check("the sheet of 2^n obeys the tile rule, n <= 200", bad == 0)
    # below every 0/1 row of width 8 there are valid patches of any height
    Lw, H = 8, 6
    bad = 0
    npatch = set()
    for w in c_list(Lw):
        row = [(w // 3 ** i) % 3 for i in range(Lw)]
        for choice in range(1 << H):
            cur = row
            sig = []
            for h in range(H):
                rho = (choice >> h) & 1
                prev = [0] * Lw
                for m in range(Lw - 1, -1, -1):  # halve, most significant first
                    t = 3 * rho + cur[m]
                    prev[m], rho_out = divmod(t, 2)
                    if tiles[(prev[m], rho_out)] != (cur[m], rho):
                        bad += 1
                    rho = rho_out
                cur = prev
                sig.append(tuple(cur))
            npatch.add((w, tuple(sig)))
    check(f"every 0/1 row of width {Lw} sits on top of 2^{H} valid patches of height {H}",
          bad == 0 and len(npatch) == (1 << Lw) * (1 << H), f"{len(npatch)} patches")
    check("infinite 0/1 rows are valid: (a,c) = (1,0) -> (2,0) and (1,1) -> (0,1)",
          tiles[(1, 0)] == (2, 0) and tiles[(1, 1)] == (0, 1))

# ---------- the transfer d = u + Su - tau on the alternating sector ----------

def in_g(d):
    """Parity grammar G on a word over {-1,0,1}: consecutive nonzero digits of
    equal sign are separated by an even number of zeros, of opposite sign by an odd number."""
    last = None
    for i, x in enumerate(d):
        if x:
            if last is not None and ((i - last[0] - 1) % 2 == 0) != (x == last[1]):
                return False
            last = (i, x)
    return True


def bt_scan(x):
    """(digits all in {0,1}, digits obey G) for the balanced ternary expansion of x,
    read from the low end, stopping as soon as both fail."""
    plain = gram = True
    last = None
    i = 0
    while x and (plain or gram):
        r = x % 3
        if r == 2:
            r = -1
            plain = False
        if r:
            if last is not None and ((i - last[0] - 1) % 2 == 0) != (r == last[1]):
                gram = False
            last = (i, r)
        x = (x - r) // 3
        i += 1
    return plain, gram


def run_e6(mmax=6000):
    print("E6  A1 on the alternating sector: d = u + Su - tau")
    n = 12
    images = {}
    bad = 0
    for m in range(1 << n):
        X = format(m, f"0{n}b")
        alt = {"0": "1", "1": "0"}
        # two alternating digits on each side of the core
        W = X[0] + alt[X[0]] + X + alt[X[-1]] + X[-1]
        d = [int(W[i]) + int(W[i + 1]) - 1 for i in range(len(W) - 1)]
        if any(x not in (-1, 0, 1) for x in d) or not in_g(d[::-1]) or any(d[:2] + d[-2:]):
            bad += 1
        vd = 3 * sum(x * 3 ** (len(d) - 1 - i) for i, x in enumerate(d))
        if vd != 4 * val_str(W):
            bad += 1
        images.setdefault(tuple(d[2:-2]), []).append(X)
    check(f"u -> d lands in G with val(d) = 4 val(u), all {1 << n} cores of length {n}", bad == 0)
    two = [k for k, v in images.items() if len(v) > 1]
    check("u -> d is injective except that both vacua go to d = 0",
          len(images) == (1 << n) - 1 and two == [tuple([0] * (n - 1))])
    ng = 0
    for t in range(3 ** (n - 1)):
        d = [(t // 3 ** i) % 3 - 1 for i in range(n - 1)]
        if in_g(d):
            ng += 1
    check(f"onto: G has {(1 << n) - 1} words of length {n - 1}", ng == (1 << n) - 1, f"{ng}")
    plain, gram = [], []
    for m in range(0, mmax + 1):
        p, g = bt_scan(1 << m)
        if p:
            plain.append(m)
        if g:
            gram.append(m)
    check(f"balanced ternary of 2^m has no digit -1, m <= {mmax}", plain == [0, 2, 8], f"{plain}")
    check(f"balanced ternary of 2^m obeys G, m <= {mmax}", gram == [0, 2, 3, 8],
          f"{gram}; minus 2 gives the Stage 223 alternating census -2, 0, 1, 6")
    sib = {}
    for p in (5, 7):
        sib[p] = [m for m in range(0, 2001) if bt_scan(p ** m)[1]]
    check("siblings: balanced ternary of 5^m, 7^m obeying G, m <= 2000", True, f"{sib}")


def main():
    t0 = time.time()
    run_e1()
    run_e2()
    run_e3()
    run_e4()
    run_e5()
    run_e6()
    print(f"total_errors={ERR}  elapsed={time.time() - t0:.1f}s")
    sys.exit(0 if ERR == 0 else 1)


if __name__ == "__main__":
    main()
