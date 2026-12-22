"""Lemma S at every scale of the fixed point w of a primitive binary substitution sigma (not necessarily uniform).
Weights: l = (l1, l0) the left Perron eigenvector of the incidence matrix, so |sigma^n(v)| ~ lam^n l(v); rho = frequency of 1.
A factor u^e at position j of w (matched word m = u^e, prefix p = w[0:j]) gives at scale n a repetition of period lam^n l(u),
matched length lam^n l(m), with rho lam^n l(u) ones, at a place where the orbit has g lam^n l(p) bits, g = rho log2(3) - 1.
An integer orbit therefore requires   l(m) - l(u) <= 0.585 rho l(u) + g l(p)   for every such factor (errors are o(lam^n)).
Part 1 (grid): longest prefix starting with 1 that obeys the inequality, for rho and t = l0/l1 on a fixed grid.
Part 2: enumerate all primitive substitutions with images of length <= MAXLEN whose fixed point starts with 1 and is
        not eventually periodic by inspection of a violation: report those with NO violation in the first N letters.
usage: substitution_weighted_lemma.py DEPTH MAXLEN N"""
import sys, math, itertools
LG = math.log2(3)
def ok_ext(w, rho, l1, l0):
    g = rho * LG - 1; n = len(w)
    pre = [0.0]
    for c in w: pre.append(pre[-1] + (l1 if c == "1" else l0))
    for p in range(1, n):
        m = 0
        while n - 1 - m - p >= 0 and w[n - 1 - m] == w[n - 1 - m - p]: m += 1
        for mm in range(1, m + 1):
            j = n - mm - p                           # repetition occupies [j, n): period p, matched p + mm
            lu = pre[j + p] - pre[j]; lm = pre[n] - pre[j]
            if lm - lu - (LG - 1) * rho * lu - g * pre[j] > 1e-9: return False
    return True
def longest(rho, t, depth, cap=200000):
    best = 0; stack = ["1"]; nodes = 0
    while stack and nodes < cap:
        w = stack.pop(); nodes += 1
        best = max(best, len(w))
        if len(w) >= depth: return depth
        for c in "01":
            if ok_ext(w + c, rho, 1.0, t): stack.append(w + c)
    return best
DEPTH = int(sys.argv[1]); MAXLEN = int(sys.argv[2]); N = int(sys.argv[3])
ts = (0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0)
print("rows rho, columns t = l0/l1 in", ts, "; entry = longest admissible prefix (cap %d)" % DEPTH)
for rho100 in (64, 68, 72, 76, 80, 84, 88, 92, 96):
    print("rho %.2f: " % (rho100 / 100) + "  ".join("%3d" % longest(rho100 / 100, t, DEPTH) for t in ts))
# Part 2
def perron(a, b, c, d):          # matrix rows: image of 1 has a ones, c zeros; image of 0 has b ones, d zeros
    tr = a + d; det = a * d - b * c; lam = (tr + math.sqrt(tr * tr - 4 * det)) / 2
    # right eigenvector (freq of 1, freq of 0) of [[a, b],[c, d]] acting on column counts
    f1 = b; f0 = lam - a
    if abs(f1) + abs(f0) < 1e-12: f1, f0 = lam - d, c
    rho = f1 / (f1 + f0)
    # left eigenvector (l1, l0): l1 = (a l1 + c l0)/lam
    l1 = c; l0 = lam - a
    if abs(l1) + abs(l0) < 1e-12: l1, l0 = lam - d, b
    return lam, rho, l1, l0
surv = []; tested = 0
words = ["".join(x) for k in range(1, MAXLEN + 1) for x in itertools.product("01", repeat=k)]
for s1 in words:
    if s1[0] != "1" or len(s1) < 2: continue
    for s0 in words:
        a, c = s1.count("1"), s1.count("0"); b, d = s0.count("1"), s0.count("0")
        if b == 0 or c == 0: continue                      # primitive needs both letters to produce the other
        lam, rho, l1, l0 = perron(a, b, c, d)
        if rho * LG - 1 <= 0 or l1 <= 0 or l0 <= 0: continue   # only growing words
        w = "1"
        while len(w) < N: w = "".join(s1 if ch == "1" else s0 for ch in w)
        w = w[:N]; tested += 1
        good = True
        for n in range(2, N + 1):
            if not ok_ext(w[:n], rho, l1, l0): good = False; break
        if good: surv.append((s1, s0, round(rho, 3), round(l0 / l1, 3)))
print("growing primitive substitutions tested: %d; with no violation in the first %d letters: %d" % (tested, N, len(surv)))
for x in surv[:25]: print("  survivor 1->%s 0->%s rho=%s t=%s" % x)
