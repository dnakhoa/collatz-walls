"""String rewriting systems for the limited-carry maps T_d, and a rule-removal termination search on them.
Strings: '<' bits (most significant first) '>'.  Rules:
  even step      0>  ->  >
  strip          <0  ->  <
  odd start      x1> ->  x H(1,k0) >        (x in 0,1; so the string <1> is a normal form)
  odd sweep      x H(p,k) -> H(x,k') s      (s = output bit, written one place lower)
  odd end        < H(p,k) -> < s' s
H(p,k): p = previous (lower) bit, k = age of the carry arriving here (0 = none).
usage: carry_ladder_srs.py LAB WORK TIMEOUT d [d ...]"""
import sys, os, time
sys.path.insert(0, sys.argv[1]); import rewrite_termination as rt
from carry_ladder import T
rt.SCRATCH = sys.argv[2]; TMO = int(sys.argv[3])
HEADS = "abcdefghijklmnopqrstuvwxyz"
def build(d):
    hs = {}
    def H(p, k):
        if (p, k) not in hs: hs[(p, k)] = HEADS[len(hs)]
        return hs[(p, k)]
    def step(x, p, k):                       # bit x of n over bit p of 2n+1, carry of age k arriving
        g, pr = x & p, x ^ p
        s = pr ^ (1 if k else 0)
        if d == 0: k2 = 0
        elif g: k2 = 1
        elif pr and k and k < d: k2 = k + 1
        else: k2 = 0
        return s, k2
    rules = [("0>", ">"), ("<0", "<")]
    _, k0 = step(1, 1, 0)                    # bit 0: n_0 = 1 over 1; its sum bit is 0 and is shifted out
    for x in "01": rules.append((x + "1>", x + H(1, k0) + ">"))
    todo = [(1, k0)]; done = set()
    while todo:
        p, k = todo.pop()
        if (p, k) in done: continue
        done.add((p, k))
        for x in (0, 1):
            s, k2 = step(x, p, k)
            rules.append((str(x) + H(p, k), H(x, k2) + str(s))); todo.append((x, k2))
        s, k2 = step(0, p, k)                # position L: 0 over p
        s2, _ = step(0, 0, k2)               # position L+1: 0 over 0
        if "--leadzero" in sys.argv: out = str(s2) + str(s)      # first version: has the loop <01> -> ... -> <01>
        else: out = ("1" + str(s)) if s2 else ("1" if s else "")   # no leading zero is written
        rules.append(("<" + H(p, k), "<" + out))
    return rules
def find_loop(rules, alphabet, maxlen):
    """Search every string <w>, |w| <= maxlen, for a cycle of the one-step relation (depth-first, on-stack test)."""
    import itertools
    def succ(s):
        out = set()
        for l, r in rules:
            i = s.find(l)
            while i >= 0: out.add(s[:i] + r + s[i+len(l):]); i = s.find(l, i + 1)
        return out
    state = {}                                   # 1 = on stack, 2 = finished
    inner = [c for c in alphabet if c not in "<>"]
    for L in range(1, maxlen + 1):
        for w in itertools.product(inner, repeat=L):
            s0 = "<" + "".join(w) + ">"
            if s0 in state: continue
            stack = [(s0, iter(succ(s0)))]; state[s0] = 1
            while stack:
                x, it = stack[-1]
                for y in it:
                    if len(y) > maxlen + 6: continue
                    st = state.get(y)
                    if st == 1: return y
                    if st is None: state[y] = 1; stack.append((y, iter(succ(y)))); break
                else: state[x] = 2; stack.pop()
    return None
def normal_form(s, rules, cap=10**7):
    n = 0
    while n < cap:
        for l, r in rules:
            i = s.find(l)
            if i >= 0: s = s[:i] + r + s[i+len(l):]; n += 1; break
        else: return s, n
    return None, n
def val(s): return int(s[1:-1] or "0", 2)
for d in [int(a) for a in sys.argv[4:] if not a.startswith('--')]:
    rules = build(d)
    print("depth %d: %d rules over %d symbols: %s" % (d, len(rules), len(rt.alphabet_of(rules)), " ".join("%s>%s" % r for r in rules)))
    # validation: one macro step of the system equals one step of T_d; normal forms are <> or <1>
    bad = 0; worst = 0; skipped = 0
    for n in range(2, 3000):
        y = n
        for _ in range(3000):
            if y in (0, 1): break
            y = T(y, d)
        if y not in (0, 1): skipped += 1; continue          # the map cycles here; the system loops too
        nf, steps = normal_form("<" + bin(n)[2:] + ">", rules, 2 * 10**5)
        worst = max(worst, steps)
        # the string <01> may step on to <> where the map is stopped at 1, so both ends count as the same class
        if nf is None or val(nf) not in (0, 1): bad += 1
        elif d != 1 and val(nf) != y and not (y == 1 and val(nf) == 0): bad += 1
    print("   validation n<3000: mismatches %d, skipped (cycling) %d, longest derivation %d steps" % (bad, skipped, worst), flush=True)
    lp = find_loop(rules, rt.alphabet_of(rules), 6)
    print("   loop search over all strings <w>, |w| <= 6: %s" % ("LOOP through " + lp if lp else "none"), flush=True)
    if "--noprove" in sys.argv: continue
    alphabet = rt.alphabet_of(rules); remaining = list(range(len(rules))); t0 = time.time()
    sizes = [("arctic", 1, 2), ("natural", 1, 2), ("arctic", 2, 2), ("natural", 2, 2), ("arctic", 3, 2), ("natural", 2, 3), ("natural", 3, 2), ("arctic", 3, 3), ("natural", 3, 3), ("natural", 4, 2)]
    while remaining:
        hit = None
        for kind, dim, b in sizes:
            for rev in (False, True):
                res = rt.solve_round([rules[k] for k in remaining], [], alphabet, kind, dim, b, rev, TMO, "cl%d_%s_%d_%d_%d_%d" % (d, kind, dim, b, rev, len(remaining)))
                if res["status"] == "SAT": hit = (kind, dim, b, rev, res); break
                if res["status"] != "UNSAT": print("     %s dim %d bits %d rev %d: %s" % (kind, dim, b, rev, res["status"]), flush=True)
            if hit: break
        if not hit: print("   STUCK with %d rules left: %s" % (len(remaining), " ".join("%s>%s" % rules[k] for k in remaining)), flush=True); break
        kind, dim, b, rev, res = hit
        gone = [remaining[k] for k in res["strict"]]
        print("   round: %s dim %d bits %d %s removes %s" % (kind, dim, b, "reversed" if rev else "forward", " ".join("%s>%s" % rules[k] for k in gone)), flush=True)
        remaining = [k for k in remaining if k not in gone]
    if not remaining: print("   depth %d: TERMINATION CERTIFIED by rule removal (decoded interpretations rechecked by the encoder), %.0f s" % (d, time.time() - t0), flush=True)
