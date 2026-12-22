"""All growing primitive binary substitutions with images of length <= MAXLEN (s1 begins with 1): the position at which the
weighted inequality of Section 105 is first violated in the fixed point, with a histogram and the latest cases.
usage: substitution_first_violation.py MAXLEN N"""
import sys, math, itertools, collections
LG = math.log2(3)
def first_violation(w, rho, l1, l0):
    g = rho * LG - 1; pre = [0.0]
    for c in w: pre.append(pre[-1] + (l1 if c == "1" else l0))
    n = len(w)
    for end in range(2, n + 1):
        for p in range(1, end):
            if w[end - 1] != w[end - 1 - p]: continue
            m = 1
            while end - 1 - m - p >= 0 and w[end - 1 - m] == w[end - 1 - m - p]: m += 1
            j = end - m - p
            if (pre[end] - pre[j]) - (pre[j + p] - pre[j]) * (1 + (LG - 1) * rho) - g * pre[j] > 1e-9: return end
    return None
MAXLEN, N = int(sys.argv[1]), int(sys.argv[2])
words = ["".join(x) for k in range(1, MAXLEN + 1) for x in itertools.product("01", repeat=k)]
hist = collections.Counter(); late = []; tested = 0; surv = []
for s1 in words:
    if s1[0] != "1" or len(s1) < 2: continue
    a, c = s1.count("1"), s1.count("0")
    if c == 0: continue
    for s0 in words:
        b, d = s0.count("1"), s0.count("0")
        if b == 0: continue
        tr = a + d; lam = (tr + math.sqrt(tr * tr - 4 * (a * d - b * c))) / 2
        rho = b / (b + lam - a); l1, l0 = c, lam - a
        if rho * LG - 1 <= 0: continue
        w = "1"
        while len(w) < N: w = "".join(s1 if ch == "1" else s0 for ch in w)
        v = first_violation(w[:N], rho, l1, l0); tested += 1
        if v is None: surv.append((s1, s0, round(rho, 4), round(l0 / l1, 4)))
        else:
            hist[v] += 1
            if v >= 9: late.append((v, s1, s0, round(rho, 3), round(l0 / l1, 3)))
print("tested", tested, "| survivors:", len(surv), surv[:10])
print("first violation position -> count:", sorted(hist.items()))
late.sort(reverse=True)
for x in late[:12]: print("  late:", x)
