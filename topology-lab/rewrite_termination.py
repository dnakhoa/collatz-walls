#!/usr/bin/env python3
"""Termination of string rewriting systems by matrix interpretations, via SAT.

Feasibility probe on the mixed binary-ternary Collatz rewriting system of
Yolcu, Aaronson and Heule ("An Automated Approach to the Collatz Conjecture",
arXiv:2105.14697, Section 3.2, system T).  This tool does NOT prove the Collatz
conjecture and never claims to.  It searches for rule-removal proofs built from

  * natural matrix interpretations (Endrullis-Waldmann-Zantema 2008):
      [a](x) = M_a x + v_a over N^d, (M_a)_{11} >= 1,
      l -> r weak   iff  M_l >= M_r and v_l >= v_r entrywise,
      l -> r strict iff  weak and (v_l)_1 > (v_r)_1;
  * arctic matrix interpretations (Koprowski-Waldmann 2009), in the form the
    paper above states for relative termination (Section 2.3.2): entries in
    {-inf} u N, v_a = all -inf, (M_a)_{11} finite,
      l -> r weak   iff  M_l >= M_r entrywise (-inf >= -inf),
      l -> r strict iff  M_l >> M_r entrywise (x >> y iff x > y or x = y = -inf).

Composition convention.  A string s = s1 s2 ... sn is interpreted as the
function composition [s] = [s1] o [s2] o ... o [sn], so M_s = M_s1 M_s2 ... M_sn
and v_s = [s1]( ... [sn](0)).  For a rewrite step p l q -> p r q we then have
[p l q](x) = [p]([l]([q](x))): the right context q only changes the argument,
and the left context p is a monotone map applied outside.  Both conventions
(this one or the reversed product) are sound if used consistently; mixing them
is not.  The independent checker re-tests this semantically on random contexts.

A round may also be run on the reversed system (SN(R/S) iff SN(R^rev/S^rev)).
Kind 'mixed' tries an arctic interpretation first in every round and falls back
to a natural one of the same (d, b).  Pure arctic proofs cannot remove rules
such as f0 -> 0f or t2 -> 2t: with (M_a)_11 finite and v_a = -inf, the first
component of [s](x) is at most c|s| + x_1, every strict step lowers it by at
least 1 and weak steps never raise it, so a removed rule is applied O(|s|)
times, while f^n 0^n needs n^2 applications of f0 -> 0f.

Encoding sizes: d = dimension, b = bits per entry (natural entries 0..2^b-1;
arctic entries -inf or 0..2^b-1).  Status per SAT call: SAT, UNSAT (no
interpretation of that size exists), TIMEOUT.

All arithmetic in the CNF is exact: every adder widens by one bit and every
product has the sum of the operand widths, so no overflow can occur.

Subcommands:
  simtest            rewriting simulation tests (Collatz trajectories, 3n-1 cycle)
  prove SYSTEM ...   one rule-removal attempt at fixed (kind, d, b)
  l0 | l1 | l2 | l3  the ladder stages
"""

import argparse
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
CERT_DIR = os.path.join(HERE, "rewrite_certs")
KISSAT = "/opt/homebrew/bin/kissat"
CADICAL = "/opt/homebrew/bin/cadical"
SCRATCH = os.environ.get("SRS_SCRATCH", os.path.join(tempfile.gettempdir(), "srs26"))
SOLVER_OPTS = []   # extra solver options, e.g. --phase=false (negative branching)

# --------------------------------------------------------------------------
# Systems.  '<' and '>' are the left and right end markers.
# --------------------------------------------------------------------------

COLLATZ_RULES = [
    ("f>", ">"), ("t>", "2>"),                       # D_T, dynamic
    ("f0", "0f"), ("f1", "0t"), ("f2", "1f"),        # A, auxiliary
    ("t0", "1t"), ("t1", "2f"), ("t2", "2t"),
    ("<0", "<t"), ("<1", "<ff"), ("<2", "<ft"),      # B, left end
]
DYNAMIC = {0, 1}
LEFT_END = {8, 9, 10}

THREE_N_MINUS_ONE_RULES = [("f>", ">"), ("t>", "1>")] + COLLATZ_RULES[2:]


def all_systems():
    s = {
        "collatz": dict(rules=COLLATZ_RULES, relative=[]),
        "collatz_3nm1": dict(rules=THREE_N_MINUS_ONE_RULES, relative=[]),
        "collatz_minus_B": dict(rules=[r for i, r in enumerate(COLLATZ_RULES) if i not in LEFT_END], relative=[]),
        "collatz_minus_DT": dict(rules=[r for i, r in enumerate(COLLATZ_RULES) if i not in DYNAMIC], relative=[]),
        # Example 2.16 of the paper: SN({aa -> aba} / {b -> bb}).
        "ex216_rel": dict(rules=[("aa", "aba")], relative=[("b", "bb")]),
        "swap": dict(rules=[("ab", "ba")], relative=[]),
        # Zantema's system (TPDB z086).
        "z086": dict(rules=[("aa", "bc"), ("bb", "ac"), ("cc", "ab")], relative=[]),
        # A non-terminating textbook control: ab -> ba, ba -> ab.
        "swap_both": dict(rules=[("ab", "ba"), ("ba", "ab")], relative=[]),
    }
    for k in range(len(COLLATZ_RULES)):
        s["collatz_minus_r%02d" % k] = dict(
            rules=[r for i, r in enumerate(COLLATZ_RULES) if i != k], relative=[],
            left_out=list(COLLATZ_RULES[k]))
    return s


# --------------------------------------------------------------------------
# Arithmetic meaning and simulation tests.
# --------------------------------------------------------------------------

DIGIT = {"f": (2, 0), "t": (2, 1), "0": (3, 0), "1": (3, 1), "2": (3, 2)}
TERNARY = set("012")


def value(s):
    """Value of '<' w '>' : start from 1, apply the digit maps left to right."""
    assert s[0] == "<" and s[-1] == ">", s
    x = 1
    for c in s[1:-1]:
        m, a = DIGIT[c]
        x = m * x + a
    return x


def canonical(n):
    return "<" + "".join("f" if b == "0" else "t" for b in bin(n)[3:]) + ">"


def T(n):
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def T3m1(n):
    return n // 2 if n % 2 == 0 else (3 * n - 1) // 2


def trajectory(n):
    out = [n]
    while n != 1:
        n = T(n)
        out.append(n)
    return out


def redexes(s, rules):
    out = []
    for k, (l, r) in enumerate(rules):
        i = s.find(l)
        while i >= 0:
            out.append((i, k))
            i = s.find(l, i + 1)
    return out


def strategy_run(n, rules, max_steps=10 ** 6):
    """Rewrite canonical(n) with the 'push the ternary digit left' strategy.

    Returns (final string, list of strings that contain no ternary digit, in
    the order visited, consecutive duplicates removed, steps, cycled flag)."""
    table = dict(rules)
    s = list(canonical(n))
    pure = ["".join(s)]
    seen = {pure[0]}
    p = None
    steps = 0
    while steps < max_steps:
        if p is not None:
            lhs = s[p - 1] + s[p]
            rhs = table[lhs]
            s[p - 1:p + 1] = list(rhs)
            if lhs[0] == "<":
                p = None
            else:
                assert rhs[0] in TERNARY and rhs[1] not in TERNARY
                p -= 1
        else:
            lhs = s[-2] + s[-1]
            if lhs not in table:
                break
            rhs = table[lhs]
            s[-2:] = list(rhs)
            if rhs[0] in TERNARY:
                p = len(s) - 2
        steps += 1
        if p is None:
            st = "".join(s)
            if st in seen:
                pure.append(st)
                return st, pure, steps, True
            seen.add(st)
            pure.append(st)
    st = "".join(s)
    assert not redexes(st, rules), "strategy stopped at a non-normal form " + st
    return st, pure, steps, False


def random_run(n, rules, dyn, step_fn, rng, max_steps=10 ** 6):
    """Apply a uniformly random redex at every step; check the value law."""
    s = canonical(n)
    vals = [n]
    for _ in range(max_steps):
        red = redexes(s, rules)
        if not red:
            return s, vals
        i, k = rng.choice(red)
        l, r = rules[k]
        s2 = s[:i] + r + s[i + len(l):]
        v, v2 = value(s), value(s2)
        if k in dyn:
            assert v2 == step_fn(v), (s, s2)
        else:
            assert v2 == v, (s, s2)
        if v2 != vals[-1]:
            vals.append(v2)
        s = s2
    raise RuntimeError("random run did not stop")


def simtest(nmax=10 ** 5, nrand=3000, seed=1):
    t0 = time.time()
    # Each auxiliary rule preserves the represented function; dynamic rules apply T.
    for l, r in COLLATZ_RULES[2:8]:
        for x in range(50):
            fl, fr = x, x
            for c in l:
                fl = DIGIT[c][0] * fl + DIGIT[c][1]
            for c in r:
                fr = DIGIT[c][0] * fr + DIGIT[c][1]
            assert fl == fr, (l, r)
    for l, r in COLLATZ_RULES[8:]:
        assert value(l + ">") == value(r + ">"), (l, r)
    # deterministic strategy: canonical strings visited == T-trajectory
    total_steps = 0
    for n in range(1, nmax + 1):
        final, pure, steps, cyc = strategy_run(n, COLLATZ_RULES)
        assert not cyc and final == "<>", n
        traj = trajectory(n)
        assert pure == [canonical(v) for v in traj], n
        total_steps += steps
    print("deterministic strategy: n = 1..%d, all canonical strings visited reproduce the "
          "T-trajectory and end at '<>' (%d rewrite steps in total)" % (nmax, total_steps))
    rng = random.Random(seed)
    dyn = DYNAMIC
    for n in range(1, nrand + 1):
        final, vals = random_run(n, COLLATZ_RULES, dyn, T, rng)
        assert final == "<>" and vals == trajectory(n), n
    print("random strategy: n = 1..%d, every step preserves the value (aux) or applies T "
          "(dynamic); value sequence == T-trajectory; normal form '<>'" % nrand)
    # 3n-1 negative control: a cycle 5 -> 7 -> 10 -> 5 exists.
    final, pure, steps, cyc = strategy_run(5, THREE_N_MINUS_ONE_RULES)
    assert cyc, "expected a cycle for 3n-1 from 5"
    vals = [value(p) for p in pure]
    print("3n-1 system from 5: strategy revisits %s after %d steps; values %s "
          "(so the 3n-1 system is non-terminating)" % (pure[-1], steps, vals))
    for n in range(1, 2000):
        s = canonical(n)
        for i, k in redexes(s, THREE_N_MINUS_ONE_RULES):
            l, r = THREE_N_MINUS_ONE_RULES[k]
            s2 = s[:i] + r + s[i + len(l):]
            assert value(s2) == (T3m1(value(s)) if k in DYNAMIC else value(s))
    print("simtest done in %.1fs" % (time.time() - t0))


# --------------------------------------------------------------------------
# CNF construction with Tseitin gates and constant folding.
# Literal 1 is the constant TRUE, -1 the constant FALSE.
# Bit vectors are lists of literals, least significant bit first.
# --------------------------------------------------------------------------

TT, FF = 1, -1


def trim(v):
    v = list(v)
    while v and v[-1] == FF:
        v.pop()
    return v


class CNF:
    def __init__(self, path):
        self.path = path
        self.body = open(path + ".body", "w")
        self.nv = 1
        self.ncl = 0
        self.cache = {}
        self.clause([TT])

    def var(self):
        self.nv += 1
        return self.nv

    def vars(self, n):
        return [self.var() for _ in range(n)]

    def clause(self, lits):
        self.body.write(" ".join(map(str, lits)) + " 0\n")
        self.ncl += 1

    def AND(self, a, b):
        if a == FF or b == FF or a == -b:
            return FF
        if a == TT:
            return b
        if b == TT or a == b:
            return a
        key = ("a", min(a, b), max(a, b))
        x = self.cache.get(key)
        if x is None:
            x = self.var()
            self.clause([-x, a])
            self.clause([-x, b])
            self.clause([x, -a, -b])
            self.cache[key] = x
        return x

    def OR(self, a, b):
        return -self.AND(-a, -b)

    def XOR(self, a, b):
        if a == FF:
            return b
        if a == TT:
            return -b
        if b == FF:
            return a
        if b == TT:
            return -a
        if a == b:
            return FF
        if a == -b:
            return TT
        sign = 1
        if a < 0:
            a, sign = -a, -sign
        if b < 0:
            b, sign = -b, -sign
        key = ("x", min(a, b), max(a, b))
        x = self.cache.get(key)
        if x is None:
            x = self.var()
            self.clause([-x, a, b])
            self.clause([-x, -a, -b])
            self.clause([x, -a, b])
            self.clause([x, a, -b])
            self.cache[key] = x
        return sign * x

    def MUX(self, s, a, b):
        """s ? a : b"""
        if s == TT or a == b:
            return a
        if s == FF:
            return b
        return self.OR(self.AND(s, a), self.AND(-s, b))

    def ANDN(self, lits):
        r = TT
        for l in lits:
            r = self.AND(r, l)
        return r

    def ORN(self, lits):
        r = FF
        for l in lits:
            r = self.OR(r, l)
        return r

    # exact unsigned arithmetic
    def add(self, A, B):
        n = max(len(A), len(B))
        A = list(A) + [FF] * (n - len(A))
        B = list(B) + [FF] * (n - len(B))
        c = FF
        out = []
        for a, b in zip(A, B):
            t = self.XOR(a, b)
            out.append(self.XOR(t, c))
            c = self.OR(self.AND(a, b), self.AND(t, c))
        out.append(c)
        return trim(out)

    def mul(self, A, B):
        acc = []
        for i, bb in enumerate(B):
            if bb == FF:
                continue
            part = trim([FF] * i + [self.AND(a, bb) for a in A])
            acc = self.add(acc, part) if acc else part
        return trim(acc)

    def sum(self, vs):
        vs = [trim(v) for v in vs]
        vs = [v for v in vs if v]
        if not vs:
            return []
        while len(vs) > 1:
            nxt = [self.add(vs[i], vs[i + 1]) for i in range(0, len(vs) - 1, 2)]
            if len(vs) % 2:
                nxt.append(vs[-1])
            vs = nxt
        return vs[0]

    def _cmp(self, A, B, start):
        n = max(len(A), len(B))
        A = list(A) + [FF] * (n - len(A))
        B = list(B) + [FF] * (n - len(B))
        r = start
        for a, b in zip(A, B):     # LSB to MSB: higher bits override
            r = self.OR(self.AND(a, -b), self.AND(-self.XOR(a, b), r))
        return r

    def ge(self, A, B):
        return self._cmp(A, B, TT)

    def gt(self, A, B):
        return self._cmp(A, B, FF)

    def finish(self):
        self.body.close()
        with open(self.path, "w") as out:
            out.write("p cnf %d %d\n" % (self.nv, self.ncl))
            with open(self.path + ".body") as inp:
                shutil.copyfileobj(inp, out, 1 << 20)
        os.remove(self.path + ".body")


def bits_value(bits, model):
    x = 0
    for i, l in enumerate(bits):
        if lit_true(l, model):
            x |= 1 << i
    return x


def lit_true(l, model):
    if l == TT:
        return True
    if l == FF:
        return False
    v = model.get(abs(l))
    if v is None:
        raise RuntimeError("model has no value for variable %d" % abs(l))
    return v if l > 0 else not v


# --------------------------------------------------------------------------
# Encoders.
# --------------------------------------------------------------------------

class NaturalEncoder:
    kind = "natural"

    def __init__(self, cnf, alphabet, d, b):
        self.c, self.d, self.b = cnf, d, b
        self.base = {}
        for a in alphabet:
            M = [[cnf.vars(b) for _ in range(d)] for _ in range(d)]
            v = [cnf.vars(b) for _ in range(d)]
            cnf.clause(M[0][0])            # (M_a)_{11} >= 1
            self.base[a] = (M, v)
        self.memo = {}

    def interp(self, s):
        if s in self.memo:
            return self.memo[s]
        c, d = self.c, self.d
        if s == "":
            res = ([[[TT] if i == j else [] for j in range(d)] for i in range(d)], [[] for _ in range(d)])
        elif len(s) == 1:
            res = self.base[s]
        else:
            Ma, va = self.base[s[0]]
            Mr, vr = self.interp(s[1:])
            M = [[c.sum([c.mul(Ma[i][k], Mr[k][j]) for k in range(d)]) for j in range(d)] for i in range(d)]
            v = [c.sum([c.mul(Ma[i][k], vr[k]) for k in range(d)] + [va[i]]) for i in range(d)]
            res = (M, v)
        self.memo[s] = res
        return res

    def weak(self, l, r):
        c, d = self.c, self.d
        Ml, vl = self.interp(l)
        Mr, vr = self.interp(r)
        lits = [c.ge(Ml[i][j], Mr[i][j]) for i in range(d) for j in range(d)]
        lits += [c.ge(vl[i], vr[i]) for i in range(d)]
        return c.ANDN(lits)

    def strict(self, l, r):
        vl = self.interp(l)[1]
        vr = self.interp(r)[1]
        return self.c.AND(self.weak(l, r), self.c.gt(vl[0], vr[0]))

    def decode(self, model):
        out = {}
        for a, (M, v) in self.base.items():
            out[a] = {"M": [[bits_value(e, model) for e in row] for row in M],
                      "v": [bits_value(e, model) for e in v]}
        return out

    def crosscheck(self, model, interp):
        """Compare every circuit output with exact Python arithmetic."""
        for s, (M, v) in self.memo.items():
            eM, ev = nat_eval(interp, s, self.d)
            gM = [[bits_value(e, model) for e in row] for row in M]
            gv = [bits_value(e, model) for e in v]
            if gM != eM or gv != ev:
                raise RuntimeError("circuit/exact mismatch on %r: %r %r vs %r %r" % (s, gM, gv, eM, ev))


class ArcticEncoder:
    kind = "arctic"

    def __init__(self, cnf, alphabet, d, b):
        self.c, self.d, self.b = cnf, d, b
        self.base = {}
        for a in alphabet:
            M = []
            for i in range(d):
                row = []
                for j in range(d):
                    fin = cnf.var()
                    bits = cnf.vars(b)
                    for x in bits:
                        cnf.clause([fin, -x])      # -inf entries carry value bits 0
                    row.append((fin, bits))
                M.append(row)
            cnf.clause([M[0][0][0]])               # (M_a)_{11} finite (>= 0)
            self.base[a] = M
        self.memo = {}

    def amax(self, x, y):
        c = self.c
        f1, v1 = x
        f2, v2 = y
        fin = c.OR(f1, f2)
        pick1 = c.AND(f1, c.OR(-f2, c.ge(v1, v2)))
        n = max(len(v1), len(v2))
        a = list(v1) + [FF] * (n - len(v1))
        b = list(v2) + [FF] * (n - len(v2))
        return (fin, trim([c.MUX(pick1, a[i], b[i]) for i in range(n)]))

    def interp(self, s):
        if s in self.memo:
            return self.memo[s]
        c, d = self.c, self.d
        if s == "":
            res = [[(TT, []) if i == j else (FF, []) for j in range(d)] for i in range(d)]
        elif len(s) == 1:
            res = self.base[s]
        else:
            A = self.base[s[0]]
            B = self.interp(s[1:])
            res = []
            for i in range(d):
                row = []
                for j in range(d):
                    acc = None
                    for k in range(d):
                        fa, va = A[i][k]
                        fb, vb = B[k][j]
                        t = (c.AND(fa, fb), c.add(va, vb))
                        if t[0] == FF:
                            continue
                        acc = t if acc is None else self.amax(acc, t)
                    row.append(acc if acc is not None else (FF, []))
                res.append(row)
        self.memo[s] = res
        return res

    def weak(self, l, r):
        c, d = self.c, self.d
        Ml, Mr = self.interp(l), self.interp(r)
        lits = []
        for i in range(d):
            for j in range(d):
                (fa, va), (fb, vb) = Ml[i][j], Mr[i][j]
                lits.append(c.OR(-fb, c.AND(fa, c.ge(va, vb))))
        return c.ANDN(lits)

    def strict(self, l, r):
        c, d = self.c, self.d
        Ml, Mr = self.interp(l), self.interp(r)
        lits = []
        for i in range(d):
            for j in range(d):
                (fa, va), (fb, vb) = Ml[i][j], Mr[i][j]
                lits.append(c.OR(c.AND(-fa, -fb), c.AND(fa, c.OR(-fb, c.gt(va, vb)))))
        return c.ANDN(lits)

    def decode(self, model):
        out = {}
        for a, M in self.base.items():
            out[a] = {"M": [[bits_value(e[1], model) if lit_true(e[0], model) else None for e in row]
                            for row in M],
                      "v": [None] * self.d}
        return out

    def crosscheck(self, model, interp):
        for s, M in self.memo.items():
            eM = arc_eval(interp, s, self.d)
            gM = [[bits_value(e[1], model) if lit_true(e[0], model) else None for e in row] for row in M]
            if gM != eM:
                raise RuntimeError("arctic circuit/exact mismatch on %r: %r vs %r" % (s, gM, eM))


# exact evaluation (encoder side; the checker has its own, separate code)

def nat_eval(interp, s, d):
    M = [[1 if i == j else 0 for j in range(d)] for i in range(d)]
    v = [0] * d
    for a in reversed(s):
        A, va = interp[a]["M"], interp[a]["v"]
        M = [[sum(A[i][k] * M[k][j] for k in range(d)) for j in range(d)] for i in range(d)]
        v = [sum(A[i][k] * v[k] for k in range(d)) + va[i] for i in range(d)]
    return M, v


def _amax(x, y):
    if x is None:
        return y
    if y is None:
        return x
    return max(x, y)


def arc_eval(interp, s, d):
    M = [[0 if i == j else None for j in range(d)] for i in range(d)]
    for a in reversed(s):
        A = interp[a]["M"]
        N = []
        for i in range(d):
            row = []
            for j in range(d):
                acc = None
                for k in range(d):
                    if A[i][k] is not None and M[k][j] is not None:
                        acc = _amax(acc, A[i][k] + M[k][j])
                row.append(acc)
            N.append(row)
        M = N
    return M


def rule_status(kind, interp, l, r, d):
    """(weak, strict) computed exactly."""
    if kind == "natural":
        Ml, vl = nat_eval(interp, l, d)
        Mr, vr = nat_eval(interp, r, d)
        weak = all(Ml[i][j] >= Mr[i][j] for i in range(d) for j in range(d)) and \
            all(vl[i] >= vr[i] for i in range(d))
        return weak, weak and vl[0] > vr[0]
    Ml, Mr = arc_eval(interp, l, d), arc_eval(interp, r, d)

    def ge(x, y):
        return y is None or (x is not None and x >= y)

    def gg(x, y):
        return (x is None and y is None) or (x is not None and (y is None or x > y))
    weak = all(ge(Ml[i][j], Mr[i][j]) for i in range(d) for j in range(d))
    strict = all(gg(Ml[i][j], Mr[i][j]) for i in range(d) for j in range(d))
    return weak, strict


# --------------------------------------------------------------------------
# Solver and rule-removal loop.
# --------------------------------------------------------------------------

LOG_PATH = None
SOLVER_SECONDS = [0.0]


def log_event(ev):
    if LOG_PATH:
        with open(LOG_PATH, "a") as f:
            f.write(json.dumps(ev) + "\n")


def run_solver(path, timeout, solver="kissat"):
    if solver == "kissat":
        cmd = [KISSAT, "-q", "--time=%d" % timeout] + SOLVER_OPTS + [path]
    else:
        cmd = [CADICAL, "-q", "-t", str(timeout)] + SOLVER_OPTS + [path]
    t0 = time.time()
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                           universal_newlines=True, timeout=timeout + 20)
        rc, out = p.returncode, p.stdout
    except subprocess.TimeoutExpired:
        rc, out = None, ""
    dt = time.time() - t0
    SOLVER_SECONDS[0] += dt
    if rc == 10:
        model = {}
        for line in out.splitlines():
            if line.startswith("v "):
                for tok in line[2:].split():
                    x = int(tok)
                    if x:
                        model[abs(x)] = x > 0
        return "SAT", model, dt
    if rc == 20:
        return "UNSAT", None, dt
    return "TIMEOUT", None, dt


def alphabet_of(rules):
    return sorted(set("".join(l + r for l, r in rules)))


def solve_round(R, S, alphabet, kind, d, b, rev, timeout, tag, solver="kissat", keep_cnf=False):
    """One rule-removal round: all of R and S weak, at least one of R strict.

    R, S: lists of (l, r) in the ORIGINAL orientation.  Returns a dict."""
    os.makedirs(os.path.join(SCRATCH, "cnf"), exist_ok=True)
    path = os.path.join(SCRATCH, "cnf", tag + ".cnf")
    Ro = [(l[::-1], r[::-1]) for l, r in R] if rev else list(R)
    So = [(l[::-1], r[::-1]) for l, r in S] if rev else list(S)
    t0 = time.time()
    cnf = CNF(path)
    enc = (NaturalEncoder if kind == "natural" else ArcticEncoder)(cnf, alphabet, d, b)
    strict_lits = []
    for l, r in Ro:
        cnf.clause([enc.weak(l, r)])
        strict_lits.append(enc.strict(l, r))
    for l, r in So:
        cnf.clause([enc.weak(l, r)])
    cnf.clause(strict_lits)
    cnf.finish()
    gen = time.time() - t0
    size = os.path.getsize(path)
    status, model, dt = run_solver(path, timeout, solver)
    res = dict(tag=tag, kind=kind, d=d, b=b, reversed=rev, status=status, solve_s=round(dt, 3),
               solver_opts=" ".join(SOLVER_OPTS),
               gen_s=round(gen, 3), nvars=cnf.nv, nclauses=cnf.ncl, cnf_bytes=size, solver=solver,
               timeout=timeout, n_rules=len(R))
    if status == "SAT":
        interp = enc.decode(model)
        enc.crosscheck(model, interp)
        strict = []
        for k, (l, r) in enumerate(Ro):
            w, s = rule_status(kind, interp, l, r, d)
            if not w:
                raise RuntimeError("encoding bug: rule %r not weak under decoded interpretation" % ((l, r),))
            if s:
                strict.append(k)
        for l, r in So:
            if not rule_status(kind, interp, l, r, d)[0]:
                raise RuntimeError("encoding bug: relative rule not weak")
        if not strict:
            raise RuntimeError("encoding bug: no strict rule under decoded interpretation")
        if kind == "natural" and any(interp[a]["M"][0][0] < 1 for a in interp):
            raise RuntimeError("encoding bug: top-left entry 0")
        res["interp"] = interp
        res["strict"] = strict
    if not keep_cnf:
        os.remove(path)
    log_event({k: v for k, v in res.items() if k != "interp"})
    return res


def prove_fixed(name, kind, d, b, timeout, orientations=(False, True), solver="kissat",
                round_cache=None, verbose=True):
    """Rule-removal loop at fixed (kind, d, b).  Returns (certificate or None, info)."""
    sysd = all_systems()[name]
    rules, rel = sysd["rules"], sysd["relative"]
    alphabet = alphabet_of(rules + rel)
    remaining = list(range(len(rules)))
    rounds = []
    calls = []
    # 'mixed': every round tries an arctic interpretation first, then a natural one,
    # both at the same (d, b).  The certificate records the kind of each round.
    attempts = [(k, rev) for k in (["arctic", "natural"] if kind == "mixed" else [kind])
                for rev in orientations]
    while remaining:
        found = None
        for rkind, rev in attempts:
            key = (name, rkind, d, b, rev, tuple(remaining))
            if round_cache is not None and key in round_cache and \
                    (round_cache[key]["status"] != "TIMEOUT" or round_cache[key]["timeout"] >= timeout):
                res = round_cache[key]
            else:
                tag = "%s_%s_d%d_b%d_%s_%s" % (name, rkind, d, b, "rev" if rev else "fwd",
                                              "-".join(map(str, remaining)))
                res = solve_round([rules[k] for k in remaining], rel, alphabet, rkind, d, b, rev,
                                  timeout, tag, solver)
                if round_cache is not None:
                    round_cache[key] = res
                if verbose:
                    print("   %-14s %-7s d=%d b=%d %s remaining=%s -> %s %.2fs (%d vars, %d clauses)" % (
                        name, rkind, d, b, "rev" if rev else "fwd", remaining, res["status"],
                        res["solve_s"], res["nvars"], res["nclauses"]), flush=True)
            calls.append(dict(kind=rkind, rev=rev, remaining=list(remaining), status=res["status"],
                              solve_s=res["solve_s"]))
            if res["status"] == "SAT":
                found = res
                break
        if found is None:
            return None, dict(remaining=remaining, calls=calls)
        removed = [remaining[k] for k in found["strict"]]
        rounds.append(dict(kind=found["kind"], dim=d, bits=b, reversed=found["reversed"],
                           remaining=list(remaining), removed=removed,
                           interpretation=found["interp"], solve_s=found["solve_s"]))
        remaining = [k for k in remaining if k not in removed]
    cert = {
        "format": "srs-matrix-rule-removal/1",
        "system": name,
        "rules": [list(r) for r in rules],
        "relative_rules": [list(r) for r in rel],
        "alphabet": alphabet,
        "composition": "[s1 s2 ... sn] = [s1] o [s2] o ... o [sn]; M_s = M_s1 ... M_sn",
        "claim": "SN(rules / relative_rules)" if rel else "SN(rules)",
        "rounds": rounds,
    }
    if "left_out" in sysd:
        cert["left_out"] = sysd["left_out"]
    return cert, dict(remaining=[], calls=calls)


def run_checker(path):
    p = subprocess.run([sys.executable, os.path.join(HERE, "rewrite_check.py"), path],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode == 0, p.stdout.strip().splitlines()[-1] if p.stdout.strip() else ""


def save_cert(cert, fname):
    os.makedirs(CERT_DIR, exist_ok=True)
    path = os.path.join(CERT_DIR, fname)
    with open(path, "w") as f:
        json.dump(cert, f, separators=(",", ":"))
        f.write("\n")
    ok, last = run_checker(path)
    if not ok:
        os.rename(path, path + ".REJECTED")
    return path, ok, last


SIZES = [(d, b) for d in range(1, 6) for b in range(1, 5)]


def sweep(name, kind, timeout, budget, orientations=(False, True), cache=None, sizes=SIZES,
          skip_b_after_timeout=True):
    """Try sizes (smallest d, then b); first full proof wins."""
    t_start = SOLVER_SECONDS[0]
    tried = []
    timed_out_d = set()
    for d, b in sizes:
        if SOLVER_SECONDS[0] - t_start > budget:
            tried.append(dict(d=d, b=b, result="not tried (budget)"))
            continue
        if skip_b_after_timeout and d in timed_out_d:
            tried.append(dict(d=d, b=b, result="skipped (smaller b timed out)"))
            continue
        t0 = SOLVER_SECONDS[0]
        cert, info = prove_fixed(name, kind, d, b, timeout, orientations, round_cache=cache)
        spent = SOLVER_SECONDS[0] - t0
        if cert is not None:
            total = sum(r["solve_s"] for r in cert["rounds"])
            fname = "%s__%s_d%d_b%d.json" % (name, kind, d, b)
            path, ok, last = save_cert(cert, fname)
            tried.append(dict(d=d, b=b, result="certificate", rounds=len(cert["rounds"]),
                              proof_solve_s=round(total, 2), file=os.path.basename(path),
                              checker_ok=ok, checker=last))
            print("  ==> %s %s d=%d b=%d: certificate, %d rounds, %.2fs; checker %s: %s" % (
                name, kind, d, b, len(cert["rounds"]), total, "ACCEPTED" if ok else "REJECTED", last),
                flush=True)
            if ok:
                return tried
            continue
        sts = [c["status"] for c in info["calls"] if c["remaining"] == info["remaining"]]
        res = "TIMEOUT" if "TIMEOUT" in sts else "UNSAT"
        if res == "TIMEOUT":
            timed_out_d.add(d)
        tried.append(dict(d=d, b=b, result="stalled", stalled_at=info["remaining"],
                          stall_status=sts, spent_s=round(spent, 2)))
    return tried


def save_summary(stage, data):
    os.makedirs(CERT_DIR, exist_ok=True)
    path = os.path.join(CERT_DIR, "summary_%s.json" % stage)
    with open(path, "w") as f:
        json.dump(data, f, indent=1)
        f.write("\n")
    print("summary written to", path)


L0_POSITIVE = ["swap:natural", "swap:arctic", "ex216_rel:natural", "ex216_rel:arctic",
               "collatz_minus_B:natural", "collatz_minus_DT:natural", "z086:natural", "z086:arctic"]
L0_NEGATIVE = ["swap_both:natural", "swap_both:arctic", "collatz_3nm1:natural",
               "collatz_3nm1:arctic", "collatz_3nm1:mixed"]


def stage_l0(args):
    """Positive sanity systems, full size sweep; negative controls, d <= neg_dmax, b <= neg_bmax,
    every size tried (a certificate for a negative control would be a soundness bug)."""
    out = {}
    cache = {}
    specs = args.only or (L0_POSITIVE + L0_NEGATIVE)
    for spec in specs:
        name, kind = spec.split(":")
        neg = spec in L0_NEGATIVE
        print("L0", "negative control" if neg else "", name, kind, flush=True)
        if neg:
            sizes = [(d, b) for d in range(1, args.neg_dmax + 1) for b in range(1, args.neg_bmax + 1)]
            out[spec] = sweep(name, kind, args.timeout, args.budget, cache=cache, sizes=sizes,
                              skip_b_after_timeout=False)
        else:
            out[spec] = sweep(name, kind, args.timeout, args.budget, cache=cache)
        save_summary("L0" + args.suffix, out)


def stage_l1(args):
    out = {}
    names = ["collatz_minus_r%02d" % k for k in range(11)] if not args.only else args.only
    kinds = args.kinds.split(",")
    for name in names:
        for kind in kinds:
            print("L1", name, all_systems()[name]["left_out"], kind, flush=True)
            out["%s/%s" % (name, kind)] = sweep(name, kind, args.timeout, args.budget, cache={})
            save_summary("L1" + args.suffix, out)


def stage_l2(args):
    """Full system: first round only (any rule strict).  If it is UNSAT/TIMEOUT
    for every size, the stalled core is the full system."""
    out = {}
    sysd = all_systems()["collatz"]
    rules = sysd["rules"]
    alphabet = alphabet_of(rules)
    for kind in args.kinds.split(","):
        for rev in (False, True):
            res = []
            skip_d = set()
            for d, b in SIZES:
                if d > args.dmax:
                    continue
                if d in skip_d:
                    res.append(dict(d=d, b=b, status="skipped (smaller b timed out)"))
                    continue
                tag = "collatz_L2_%s_d%d_b%d_%s" % (kind, d, b, "rev" if rev else "fwd")
                r = solve_round(rules, [], alphabet, kind, d, b, rev, args.timeout, tag)
                print("   L2 %-7s %s d=%d b=%d -> %s %.2fs (%d vars, %d clauses)" % (
                    kind, "rev" if rev else "fwd", d, b, r["status"], r["solve_s"], r["nvars"],
                    r["nclauses"]), flush=True)
                entry = dict(d=d, b=b, status=r["status"], solve_s=r["solve_s"], nvars=r["nvars"],
                             nclauses=r["nclauses"])
                if r["status"] == "SAT":
                    entry["strict"] = [rules[k] for k in r["strict"]]
                    with open(os.path.join(SCRATCH, "L2_SAT_%s.json" % tag), "w") as f:
                        json.dump(r["interp"], f)
                if r["status"] == "TIMEOUT":
                    skip_d.add(d)
                res.append(entry)
                save_summary("L2" + args.suffix, out)
            out["%s/%s" % (kind, "rev" if rev else "fwd")] = res
            save_summary("L2" + args.suffix, out)


def stage_l3(args):
    """Longer limits on selected sizes for the full system's first round."""
    out = {}
    rules = COLLATZ_RULES
    alphabet = alphabet_of(rules)
    for spec in args.sizes.split(","):
        kind, d, b, o = spec.split(":")
        d, b, rev = int(d), int(b), (o == "rev")
        tag = "collatz_L3_%s_d%d_b%d_%s" % (kind, d, b, o)
        r = solve_round(rules, [], alphabet, kind, d, b, rev, args.timeout, tag, solver=args.solver)
        print("   L3 %s -> %s %.2fs (%d vars, %d clauses)" % (spec, r["status"], r["solve_s"],
                                                           r["nvars"], r["nclauses"]), flush=True)
        out[spec] = dict(status=r["status"], solve_s=r["solve_s"], timeout=args.timeout,
                         solver=args.solver, nvars=r["nvars"], nclauses=r["nclauses"])
        if r["status"] == "SAT":
            out[spec]["strict"] = [rules[k] for k in r["strict"]]
        save_summary("L3" + args.suffix, out)


def main():
    global LOG_PATH, SCRATCH
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["simtest", "prove", "l0", "l1", "l2", "l3"])
    ap.add_argument("system", nargs="?")
    ap.add_argument("--kind", default="natural")
    ap.add_argument("--kinds", default="natural,arctic")
    ap.add_argument("--d", type=int, default=2)
    ap.add_argument("--b", type=int, default=2)
    ap.add_argument("--dmax", type=int, default=5)
    ap.add_argument("--timeout", type=int, default=20)
    ap.add_argument("--budget", type=float, default=300.0, help="solver seconds per sweep")
    ap.add_argument("--neg-dmax", type=int, default=3)
    ap.add_argument("--neg-bmax", type=int, default=2)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--sizes", default="")
    ap.add_argument("--solver", default="kissat")
    ap.add_argument("--solver-opts", default="", help="space-separated extra solver options")
    ap.add_argument("--suffix", default="")
    ap.add_argument("--nmax", type=int, default=10 ** 5)
    ap.add_argument("--scratch", default=SCRATCH)
    args = ap.parse_args()
    SCRATCH = args.scratch
    SOLVER_OPTS[:] = args.solver_opts.split()
    os.makedirs(SCRATCH, exist_ok=True)
    LOG_PATH = os.path.join(SCRATCH, "solver_calls.jsonl")
    t0 = time.time()
    if args.stage == "simtest":
        simtest(args.nmax)
    elif args.stage == "prove":
        t0s = SOLVER_SECONDS[0]
        cert, info = prove_fixed(args.system, args.kind, args.d, args.b, args.timeout)
        entry = dict(system=args.system, kind=args.kind, d=args.d, b=args.b, timeout=args.timeout,
                     solver_opts=args.solver_opts, solver_s=round(SOLVER_SECONDS[0] - t0s, 2))
        if cert:
            path, ok, last = save_cert(cert, "%s__%s_d%d_b%d.json" % (args.system, args.kind, args.d, args.b))
            print(path, "checker:", "ACCEPTED" if ok else "REJECTED", last)
            entry.update(result="certificate", rounds=len(cert["rounds"]), file=os.path.basename(path),
                         checker_ok=ok, checker=last)
        else:
            print("not found; stalled at", info["remaining"], info["calls"][-2:])
            entry.update(result="stalled", stalled_at=info["remaining"], last_calls=info["calls"][-4:])
        spath = os.path.join(CERT_DIR, "summary_extra.json")
        prev = json.load(open(spath)) if os.path.exists(spath) else []
        prev.append(entry)
        with open(spath, "w") as f:
            json.dump(prev, f, indent=1)
            f.write("\n")
    elif args.stage == "l0":
        stage_l0(args)
    elif args.stage == "l1":
        stage_l1(args)
    elif args.stage == "l2":
        stage_l2(args)
    elif args.stage == "l3":
        stage_l3(args)
    print("solver seconds this run: %.1f; wall %.1fs" % (SOLVER_SECONDS[0], time.time() - t0))


if __name__ == "__main__":
    main()
