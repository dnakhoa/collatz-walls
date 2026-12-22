"""Map A = x^3+x+1, B = x^2+1 of poly_drift_maps.py.  (1) Random starts: branch frequencies and mean degree
change (the drift).  (2) The orbit of x^7+x^6+x^4+x^2+1: run lengths of the branch word and degree, to N steps."""
import sys, random
from itertools import groupby
def mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
A, B = 11, 5; a = A & 3; b = mul(B, 3) & 3
def T(f):
    if f & 1 == 0: return f >> 1, "E"
    if f & 3 == 1: return (mul(f, A) ^ a) >> 2, "A"
    return (mul(f, B) ^ b) >> 2, "B"
random.seed(3); cnt = {"E": 0, "A": 0, "B": 0}; fell = 0; trials = 60; L = 600
for _ in range(trials):
    f = random.getrandbits(L) | (1 << L) | 1; x = f
    for k in range(L // 2):                       # the first L/2 steps read only the random low coefficients
        x, c = T(x); cnt[c] += 1
    for k in range(40000):
        if x.bit_length() < L // 2: fell += 1; break
        if x.bit_length() > 3 * L: break
        x, c = T(x)
tot = sum(cnt.values())
print("random starts of degree %d: frequencies E %.4f A %.4f B %.4f; drift %+.4f per step; %d of %d fell below half their degree"
      % (L, cnt["E"]/tot, cnt["A"]/tot, cnt["B"]/tot, (cnt["A"] - cnt["E"])/tot, fell, trials))
N = int(sys.argv[1]); x = 213; w = []; degs = []
for k in range(N):
    degs.append(x.bit_length() - 1); x, c = T(x); w.append(c)
runs = [(c, len(list(g))) for c, g in groupby(w)]
print("orbit of 213: %d steps, E %d, A %d, B %d, final degree %d" % (N, w.count("E"), w.count("A"), w.count("B"), x.bit_length() - 1))
print("runs:", " ".join("%s%d" % r for r in runs[:70]))
nonpow = [r for r in runs[8:-1] if r[1] & (r[1] - 1)]
print("runs after the first 8 that are not a power of two:", len(nonpow), nonpow[:10])
pos = 0; marks = []
for c, l in runs:
    if l >= 256: marks.append((pos, c, l, degs[pos]))
    pos += l
print("long runs (start step, branch, length, degree at start):", marks[:24])
