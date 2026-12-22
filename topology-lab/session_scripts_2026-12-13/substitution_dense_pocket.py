"""Dense substitutions: images of length <= MAXLEN with at most Z zeros each (so that the frequency of 1 can exceed 0.88).
For each growing primitive one whose fixed point starts with 1, test the weighted inequality of Section 105 on the first N letters.
Reports the number tested, the number in the pocket (rho >= 0.88), and every survivor with its first violation-free length.
usage: substitution_dense_pocket.py MAXLEN Z N"""
import sys, math, itertools
LG = math.log2(3)
def first_violation(w, rho, l1, l0):
    g = rho * LG - 1; pre = [0.0]
    for c in w: pre.append(pre[-1] + (l1 if c == "1" else l0))
    n = len(w)
    for end in range(2, n + 1):
        for p in range(1, end):
            m = 0
            while end - 1 - m - p >= 0 and w[end - 1 - m] == w[end - 1 - m - p]: m += 1
            if m == 0: continue
            j = end - m - p                       # longest repetition of period p ending at `end`
            lu = pre[j + p] - pre[j]; lm = pre[end] - pre[j]
            if lm - lu - (LG - 1) * rho * lu - g * pre[j] > 1e-9: return end, j, p, m
    return None
def perron(a, b, c, d):
    tr = a + d; det = a * d - b * c; lam = (tr + math.sqrt(tr * tr - 4 * det)) / 2
    f1, f0 = b, lam - a
    l1, l0 = c, lam - a
    return lam, f1 / (f1 + f0), l1, l0
MAXLEN, Z, N = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
words = []
for k in range(2, MAXLEN + 1):
    for z in range(0, Z + 1):
        for pos in itertools.combinations(range(k), z):
            words.append("".join("0" if i in pos else "1" for i in range(k)))
tested = pocket = 0; surv = []; latest = (0, None)
for s1 in words:
    if s1[0] != "1" or "0" not in s1: continue
    for s0 in words + ["1", "0", "10", "01"]:
        a, c = s1.count("1"), s1.count("0"); b, d = s0.count("1"), s0.count("0")
        if b == 0: continue
        lam, rho, l1, l0 = perron(a, b, c, d)
        if rho * LG - 1 <= 0 or l0 <= 0: continue
        w = "1"
        while len(w) < N: w = "".join(s1 if ch == "1" else s0 for ch in w)
        w = w[:N]; tested += 1; pocket += rho >= 0.88
        v = first_violation(w, rho, l1, l0)
        if v is None: surv.append((s1, s0, rho, l0 / l1))
        elif v[0] > latest[0]: latest = (v[0], (s1, s0, round(rho, 3), round(l0 / l1, 3), v))
print("tested %d growing primitive substitutions (images <= %d letters, <= %d zeros), %d with rho >= 0.88" % (tested, MAXLEN, Z, pocket))
print("survivors (no violation in %d letters): %d" % (N, len(surv)))
for x in surv[:20]: print("   1->%s 0->%s rho=%.3f t=%.3f" % x)
print("latest first violation:", latest)
