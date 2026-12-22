#!/usr/bin/env python3
"""Independent checker for rule-removal certificates by matrix interpretations.

Shares no code with rewrite_termination.py.  Usage:

    python3 rewrite_check.py CERT.json [--samples N] [--seed S]

A certificate claims SN(R / S) (S may be empty) for a string rewriting system
and lists rounds.  Each round gives a matrix interpretation of every symbol,
the set of R-rules still present, the subset it removes, and whether it works
on the reversed system (SN(R/S) iff SN(R^rev/S^rev)).  The checker verifies:

 1. the rules are the ones the named system should have (the Collatz rules
    are re-derived here from the digit arithmetic, not copied);
 2. the rounds chain: round k+1 starts from round k's remaining set minus the
    removed rules, the first round starts from all of R, the last leaves none;
 3. the interpretation is admissible:
      natural: entries in N, (M_a)_{11} >= 1;
      arctic : entries in N or -inf (null), v_a = all -inf, (M_a)_{11} finite;
 4. exact inequalities.  Composite maps are obtained by evaluating the string
    as a function on the zero vector and on unit vectors (not by multiplying
    matrices), then
      natural weak:   M_l >= M_r, v_l >= v_r;  strict: also (v_l)_1 > (v_r)_1
      arctic  weak:   M_l >= M_r;  strict: M_l >> M_r (x > y, or both -inf)
    every remaining rule of R and every rule of S must be weak, every removed
    rule strict;
 5. a semantic test independent of the criteria: random rewrite steps
    p l q -> p r q inside random contexts, evaluated at random points of the
    domain (N^d, or N x A^(d-1) for arctic) by applying the symbol maps one by
    one; weak rules must give >= and removed rules a strict decrease in the
    algebra's order (natural: first component > and the rest >=; arctic: >>
    in every component).
Exit status 0 iff everything passes.
"""

import json
import random
import sys

NEG = None  # arctic -infinity


# ---- expected systems, derived independently --------------------------------

def collatz_rules(minus_one=False):
    bins = {"f": 0, "t": 1}
    ters = {"0": 0, "1": 1, "2": 2}
    tname = {v: k for k, v in ters.items()}
    bname = {v: k for k, v in bins.items()}
    out = []
    # dynamic: x |-> 2x  becomes x;  x |-> 2x+1 becomes (3(2x+1) +- 1)/2 = 3x + c
    out.append(("f>", ">"))
    c = (3 * 1 + (-1 if minus_one else 1)) // 2      # value at x = 0 gives the digit
    out.append(("t>", tname[c] + ">"))
    # binary digit b then ternary digit t: 6x + 3b + t = ternary t' then binary b'
    for b in "ft":
        for t in "012":
            n = 3 * bins[b] + ters[t]
            out.append((b + t, tname[n // 2] + bname[n % 2]))
    # left end: '<' is the constant 1, so '<' t has value 3 + t, rewritten in binary
    for t in "012":
        n = 3 + ters[t]
        out.append(("<" + t, "<" + "".join(bname[int(ch)] for ch in bin(n)[3:])))
    return out


def expected_system(cert):
    name = cert["system"]
    C = collatz_rules()
    dyn = [r for r in C if r[0].endswith(">")]
    left = [r for r in C if r[0].startswith("<")]
    table = {
        "collatz": (C, []),
        "collatz_3nm1": (collatz_rules(minus_one=True), []),
        "collatz_minus_B": ([r for r in C if r not in left], []),
        "collatz_minus_DT": ([r for r in C if r not in dyn], []),
        "ex216_rel": ([("aa", "aba")], [("b", "bb")]),
        "swap": ([("ab", "ba")], []),
        "z086": ([("aa", "bc"), ("bb", "ac"), ("cc", "ab")], []),
        "swap_both": ([("ab", "ba"), ("ba", "ab")], []),
    }
    if name.startswith("collatz_minus_r"):
        lo = tuple(cert.get("left_out", ()))
        if lo not in C:
            raise Fail("left_out %r is not a Collatz rule" % (lo,))
        return [r for r in C if r != lo], [], "Collatz system without %s -> %s" % lo
    if name not in table:
        raise Fail("unknown system name %r" % name)
    R, S = table[name]
    return R, S, name


class Fail(Exception):
    pass


# ---- semantics -------------------------------------------------------------

def apply_nat(I, a, x):
    M, v = I[a]["M"], I[a]["v"]
    return [sum(M[i][j] * x[j] for j in range(len(x))) + v[i] for i in range(len(x))]


def amax(vals):
    best = NEG
    for z in vals:
        if z is not NEG and (best is NEG or z > best):
            best = z
    return best


def apply_arc(I, a, x):
    M = I[a]["M"]
    d = len(x)
    return [amax([M[i][j] + x[j] for j in range(d) if M[i][j] is not NEG and x[j] is not NEG])
            for i in range(d)]


def run(kind, I, s, x):
    f = apply_nat if kind == "natural" else apply_arc
    for a in reversed(s):          # [s1 ... sn](x) = [s1]([s2](...[sn](x)))
        x = f(I, a, x)
    return x


def composite(kind, I, s, d):
    if kind == "natural":
        v = run(kind, I, s, [0] * d)
        cols = []
        for j in range(d):
            e = [1 if k == j else 0 for k in range(d)]
            y = run(kind, I, s, e)
            cols.append([y[i] - v[i] for i in range(d)])
        M = [[cols[j][i] for j in range(d)] for i in range(d)]
        return M, v
    cols = []
    for j in range(d):
        e = [0 if k == j else NEG for k in range(d)]
        cols.append(run(kind, I, s, e))
    return [[cols[j][i] for j in range(d)] for i in range(d)], [NEG] * d


def a_ge(x, y):
    return y is NEG or (x is not NEG and x >= y)


def a_gg(x, y):
    return (x is NEG and y is NEG) or (x is not NEG and (y is NEG or x > y))


def criteria(kind, I, l, r, d):
    Ml, vl = composite(kind, I, l, d)
    Mr, vr = composite(kind, I, r, d)
    if kind == "natural":
        weak = all(Ml[i][j] >= Mr[i][j] for i in range(d) for j in range(d)) and \
            all(vl[i] >= vr[i] for i in range(d))
        return weak, weak and vl[0] > vr[0]
    weak = all(a_ge(Ml[i][j], Mr[i][j]) for i in range(d) for j in range(d))
    strict = all(a_gg(Ml[i][j], Mr[i][j]) for i in range(d) for j in range(d))
    return weak, strict


def check_interp(kind, I, alphabet, d):
    for a in alphabet:
        if a not in I:
            raise Fail("symbol %r not interpreted" % a)
        M, v = I[a]["M"], I[a]["v"]
        if len(M) != d or any(len(row) != d for row in M) or len(v) != d:
            raise Fail("bad shape for %r" % a)
        if kind == "natural":
            for z in [e for row in M for e in row] + v:
                if not (isinstance(z, int) and not isinstance(z, bool) and z >= 0):
                    raise Fail("natural entry %r of %r not in N" % (z, a))
            if M[0][0] < 1:
                raise Fail("(M_%s)_11 = %d < 1" % (a, M[0][0]))
        elif kind == "arctic":
            for z in [e for row in M for e in row]:
                if not (z is NEG or (isinstance(z, int) and not isinstance(z, bool) and z >= 0)):
                    raise Fail("arctic entry %r of %r not in N u {-inf}" % (z, a))
            if any(z is not NEG for z in v):
                raise Fail("arctic vector of %r must be all -inf" % a)
            if M[0][0] is NEG:
                raise Fail("(M_%s)_11 = -inf" % a)
        else:
            raise Fail("unknown kind %r" % kind)


def semantic(kind, I, alphabet, d, weak_rules, strict_rules, rng, samples):
    pool = [(l, r, False) for l, r in weak_rules] + [(l, r, True) for l, r in strict_rules]
    for n in range(samples):
        l, r, st = pool[n % len(pool)] if n < len(pool) else rng.choice(pool)
        p = "".join(rng.choice(alphabet) for _ in range(rng.randint(0, 5)))
        q = "".join(rng.choice(alphabet) for _ in range(rng.randint(0, 5)))
        hi = rng.choice([3, 30, 1000])
        if kind == "natural":
            x = [rng.randint(0, hi) for _ in range(d)]
        else:
            x = [rng.randint(0, hi)] + [NEG if rng.random() < 0.3 else rng.randint(0, hi)
                                        for _ in range(d - 1)]
        L = run(kind, I, p + l + q, x)
        R = run(kind, I, p + r + q, x)
        if kind == "natural":
            ok = all(L[i] >= R[i] for i in range(d)) and (not st or L[0] > R[0])
        else:
            if L[0] is NEG:
                raise Fail("arctic first component left the domain")
            ok = all(a_ge(L[i], R[i]) for i in range(d)) and \
                (not st or all(a_gg(L[i], R[i]) for i in range(d)))
        if not ok:
            raise Fail("semantic test failed: %r [%s] %r, x=%r: %r vs %r" % (p, l + "->" + r, q, x, L, R))


def check(cert, samples, seed):
    if cert.get("format") != "srs-matrix-rule-removal/1":
        raise Fail("unknown format")
    R_exp, S_exp, label = expected_system(cert)
    R = [tuple(x) for x in cert["rules"]]
    S = [tuple(x) for x in cert.get("relative_rules", [])]
    if sorted(R) != sorted(R_exp) or sorted(S) != sorted(S_exp):
        raise Fail("rules do not match the named system %s" % cert["system"])
    if len(set(R)) != len(R):
        raise Fail("duplicate rules")
    alphabet = sorted(set("".join(l + r for l, r in R + S)))
    rng = random.Random(seed)
    remaining = set(range(len(R)))
    for k, rd in enumerate(cert["rounds"]):
        kind, d = rd["kind"], rd["dim"]
        if set(rd["remaining"]) != remaining:
            raise Fail("round %d: remaining set does not chain" % k)
        removed = set(rd["removed"])
        if not removed or not removed <= remaining:
            raise Fail("round %d: removed set empty or not inside remaining" % k)
        I = rd["interpretation"]
        check_interp(kind, I, alphabet, d)
        rev = bool(rd["reversed"])
        o = (lambda w: w[::-1]) if rev else (lambda w: w)
        weak_rules, strict_rules = [], []
        for i in sorted(remaining):
            l, r = o(R[i][0]), o(R[i][1])
            w, s = criteria(kind, I, l, r, d)
            if not w:
                raise Fail("round %d: rule %s -> %s not weakly decreasing" % (k, R[i][0], R[i][1]))
            if i in removed:
                if not s:
                    raise Fail("round %d: removed rule %s -> %s not strict" % (k, R[i][0], R[i][1]))
                strict_rules.append((l, r))
            else:
                weak_rules.append((l, r))
        for l0, r0 in S:
            l, r = o(l0), o(r0)
            if not criteria(kind, I, l, r, d)[0]:
                raise Fail("round %d: relative rule %s -> %s not weak" % (k, l0, r0))
            weak_rules.append((l, r))
        semantic(kind, I, alphabet, d, weak_rules, strict_rules, rng, samples)
        remaining -= removed
    if remaining:
        raise Fail("rules left after the last round: %s" % sorted(remaining))
    return label


def main():
    args = sys.argv[1:]
    samples, seed = 3000, 12345
    if "--samples" in args:
        i = args.index("--samples")
        samples = int(args[i + 1])
        del args[i:i + 2]
    if "--seed" in args:
        i = args.index("--seed")
        seed = int(args[i + 1])
        del args[i:i + 2]
    bad = 0
    for path in args:
        with open(path) as f:
            cert = json.load(f)
        try:
            label = check(cert, samples, seed)
            kinds = sorted(set("%s d=%d%s" % (r["kind"], r["dim"], " rev" if r["reversed"] else "")
                               for r in cert["rounds"]))
            print("ACCEPTED %s: %s; %d rounds (%s); %d semantic samples per round" % (
                path.split("/")[-1], label, len(cert["rounds"]), ", ".join(kinds), samples))
        except Fail as e:
            bad += 1
            print("REJECTED %s: %s" % (path.split("/")[-1], e))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
