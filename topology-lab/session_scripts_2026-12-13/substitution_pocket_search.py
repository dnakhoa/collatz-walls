"""Targeted search of the pocket of Section 105 (density of ones >= 0.88, weight ratio l0/l1 below about 0.8), which needs
long images at weight ratio exactly 1/2 (there |s1| >= 17); near 1/2 shorter rules also lie in it (ledger Section 117).
Only fixed points beginning with 1 are tested; Section 117 lists rules whose fixed point beginning with 0 survives.
Candidates: s1 = 1 0 0 then runs of ones of slowly growing length separated by single zeros; s0 = runs of ones separated by
single zeros (possibly ending or starting with a zero).  For each candidate the TRUE rho and l0/l1 are computed from the
incidence matrix and the weighted inequality is tested on the first N letters of the fixed point.
Reports how many candidates land in the pocket and the largest first-violation position, with the best cases.
usage: substitution_pocket_search.py TRIALS N SEED"""
import sys, math, random
LG = math.log2(3)
def first_violation(w, rho, l1, l0):
    g = rho * LG - 1; pre = [0.0]
    for c in w: pre.append(pre[-1] + (l1 if c == "1" else l0))
    for end in range(2, len(w) + 1):
        for p in range(1, end):
            if w[end - 1] != w[end - 1 - p]: continue
            m = 1
            while end - 1 - m - p >= 0 and w[end - 1 - m] == w[end - 1 - m - p]: m += 1
            j = end - m - p
            if (pre[end] - pre[j]) - (pre[j + p] - pre[j]) * (1 + (LG - 1) * rho) - g * pre[j] > 1e-9: return end, j, p, m
    return None
TR, N, SEED = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); random.seed(SEED)
inpocket = 0; best = (0, None); surv = []
for _ in range(TR):
    f = random.uniform(1.05, 1.6); r = random.uniform(1.0, 2.5); nz = random.randint(2, 9)
    s1 = "100"
    for i in range(nz - 2 + 1):
        s1 += "1" * max(1, int(r)) + ("0" if i < nz - 2 else ""); r *= f
    if random.random() < 0.5: s1 += "0"
    k = random.randint(1, 6); R = random.randint(1, 30)
    s0 = "0".join("1" * max(1, int(R * random.uniform(0.5, 1.5))) for _ in range(k))
    if random.random() < 0.5: s0 = "0" + s0
    if random.random() < 0.3: s0 = s0 + "0"
    a, c = s1.count("1"), s1.count("0"); b, d = s0.count("1"), s0.count("0")
    tr = a + d; lam = (tr + math.sqrt(tr * tr - 4 * (a * d - b * c))) / 2
    rho = b / (b + lam - a); l1, l0 = c, lam - a
    if rho * LG - 1 <= 0: continue
    if rho >= 0.86 and l0 / l1 <= 0.9: inpocket += 1
    w = "1"
    while len(w) < N: w = "".join(s1 if ch == "1" else s0 for ch in w)
    v = first_violation(w[:N], rho, l1, l0)
    if v is None: surv.append((s1, s0, round(rho, 4), round(l0 / l1, 4)))
    elif v[0] > best[0]: best = (v[0], (s1, s0, round(rho, 3), round(l0 / l1, 3), v))
print("candidates %d, in the pocket %d, survivors to %d letters: %d" % (TR, inpocket, N, len(surv)))
for x in surv[:6]: print("  SURVIVOR 1->%s 0->%s rho=%s t=%s" % x)
print("latest first violation:", best)
