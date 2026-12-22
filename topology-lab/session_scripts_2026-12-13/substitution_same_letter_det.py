"""Rules 1->s1, 0->s0 with BOTH blocks beginning with 1 (fixed point from 1 only), each block containing both... at least
s1 containing 0 and s0 containing 1 (primitive), blocks up to MAXLEN.  The transport step of ledger Section 119 needs
det A(Omega^j alpha) != 0 for every j >= 0, alpha = (2/3, 2).  Here A(0) is singular, so this is not automatic.
For each rule: is det A identically zero as a polynomial; for j = 0..J is det A(Omega^j alpha) zero (exact rationals);
is the fixed point eventually periodic (40000 letters, 30 repetitions).  Prints counts and examples.
usage: substitution_same_letter_det.py MAXLEN J"""
import sys, itertools
from fractions import Fraction as Fr
from collections import Counter
MAXLEN, J = int(sys.argv[1]), int(sys.argv[2])
def Qpoly(block):                  # dicts {(i,j): coef} for ones part and zeros part
    q1, q0 = Counter(), Counter(); i = j = 0
    for ch in block:
        if ch == "1": q1[(i, j)] += 1; i += 1
        else: q0[(i, j)] += 1; j += 1
    return q1, q0
def mul(p, q):
    r = Counter()
    for (a, b), c in p.items():
        for (d, e), f in q.items(): r[(a + d, b + e)] += c * f
    return r
def ev(p, z1, z2): return sum(c * z1 ** a * z2 ** b for (a, b), c in p.items())
def ev_periodic(w):
    n = len(w); tail = w[n // 4:]
    for p in range(1, n // 40 + 1):
        if tail[p:] == tail[:-p]: return True
    return False
words = ["".join(x) for k in range(1, MAXLEN + 1) for x in itertools.product("01", repeat=k)]
tot = ident = 0; zero_at = Counter(); per = 0; ex = []; per_nonident = 0
for s1 in words:
    if s1[0] != "1" or "0" not in s1: continue
    for s0 in words:
        if s0[0] != "1": continue
        tot += 1
        Q11, Q01 = Qpoly(s1); Q10, Q00 = Qpoly(s0)
        det = mul(Q11, Q00); 
        for k, c in mul(Q10, Q01).items(): det[k] -= c
        det = {k: c for k, c in det.items() if c}
        w = "1"
        while len(w) < 40000: w = "".join(s1 if c == "1" else s0 for c in w)
        p = ev_periodic(w[:40000]); per += p
        if not det:
            ident += 1
            if not p and len(ex) < 4: ex.append(("identically zero, not periodic", s1, s0))
            continue
        if p: per_nonident += 1
        a1, z1 = s1.count("1"), s1.count("0"); a0, z0 = s0.count("1"), s0.count("0")
        o = [1, 0, 0, 1]             # exponents: z1-coordinate = alpha1^o0 alpha2^o1, z2-coordinate = alpha1^o2 alpha2^o3
        for j in range(J + 1):
            c1 = Fr(2, 3) ** o[0] * Fr(2) ** o[1]; c2 = Fr(2, 3) ** o[2] * Fr(2) ** o[3]
            if ev(det, c1, c2) == 0:
                zero_at[j] += 1
                if len(ex) < 8: ex.append(("zero at level", j, s1, s0, "periodic" if p else "not periodic"))
            o = [a1 * o[0] + z1 * o[2], a1 * o[1] + z1 * o[3], a0 * o[0] + z0 * o[2], a0 * o[1] + z0 * o[3]]
print("rules", tot, "| det identically zero", ident, "| eventually periodic", per, "(of which det not identically zero:", per_nonident, ")")
print("zeros of det A(Omega^j alpha) by level j:", dict(zero_at))
for e in ex: print("  ", e)
