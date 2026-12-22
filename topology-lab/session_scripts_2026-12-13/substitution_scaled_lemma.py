"""Scale-invariant form of Lemma S for the fixed point w of a binary morphism 1 -> s1, 0 -> s0 (length L, h ones each).
If w has a factor u^e (e real, e|u| integer) at position j, then sigma^n(u)^e sits at position L^n j, has period L^n |u| and
rho L^n |u| ones (rho = h/L), and the orbit point there has (g j) L^n + O(1) bits, g = rho log2(3) - 1.
Lemma S (integers) is violated for large n as soon as      (e - 1)|u| > 0.585 rho |u| + g j        [margin_int > 0]
its rational form (Theorem B) as soon as                    e |u| > log2(3) |u| + g j               [margin_rat > 0]
Part 1: for each morphism, the best margins over all factors of the first N letters.
Part 2: backtracking over prefixes: longest binary word starting with 1 in which no factor has margin_int > 0, per rho.
usage: substitution_scaled_lemma.py N DEPTH s1 s0 [s1 s0 ...]"""
import sys, math
LG = math.log2(3)
def margins(w, rho, upto=None):
    g = rho * LG - 1; n = len(w); bi = (-9, 0, 0, 0); br = (-9, 0, 0, 0)
    for j in range(n if upto is None else upto):
        for p in range(1, (n - j) // 1):
            if j + p >= n: break
            m = p
            while j + m < n and w[j + m] == w[j + m - p]: m += 1
            if j + m == n and upto is None: continue          # match cut by the window: skip
            mi = (m - p) - (LG - 1) * rho * p - g * j
            mr = m - LG * p - g * j
            if mi > bi[0]: bi = (mi, j, p, m)
            if mr > br[0]: br = (mr, j, p, m)
    return bi, br
N = int(sys.argv[1]); DEPTH = int(sys.argv[2]); a = sys.argv[3:]
for s1, s0 in zip(a[0::2], a[1::2]):
    L = len(s1); h = s1.count("1"); rho = h / L; w = "1"
    while len(w) < N: w = "".join(s1 if c == "1" else s0 for c in w)
    bi, br = margins(w[:N], rho)
    print("1->%s 0->%s rho=%.3f g=%.3f | integer margin %.2f (pos %d, period %d, matched %d) | rational margin %.2f (pos %d, period %d, matched %d)"
          % (s1, s0, rho, rho * LG - 1, bi[0], bi[1], bi[2], bi[3], br[0], br[1], br[2], br[3]))
# Part 2
def ok_ext(w, rho, rational):
    """all repetitions ending at the last letter obey the inequality (earlier ones were checked before)"""
    g = rho * LG - 1; n = len(w)
    for p in range(1, n):
        m = 0
        while n - 1 - m - p >= 0 and w[n - 1 - m] == w[n - 1 - m - p]: m += 1
        if m == 0: continue
        for mm in range(1, m + 1):                 # repetition of period p occupying [n-mm-p, n)
            j = n - mm - p
            val = (mm - (LG - 1) * rho * p - g * j) if not rational else (mm + p - LG * p - g * j)
            if val > 1e-9: return False
    return True
for rational in (False, True):
    out = []
    for rho100 in (64, 70, 75, 80, 84, 86, 88, 90, 92, 94, 96, 98):
        rho = rho100 / 100; best = 0; stack = ["1"]; nodes = 0
        while stack and nodes < 400000:
            w = stack.pop(); nodes += 1
            if len(w) > best: best = len(w)
            if len(w) >= DEPTH: break
            for c in "01":
                if ok_ext(w + c, rho, rational): stack.append(w + c)
        out.append("%.2f:%s" % (rho, (">=%d" % DEPTH) if best >= DEPTH else str(best)))
    print(("rational" if rational else "integer ") + " form, longest admissible prefix by rho: " + "  ".join(out))
