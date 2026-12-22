# Parameters fixed before running: 200 random primitive (rule, coding) pairs, seed 20261213,
# d,l in {2,3,4}; N=800 letters; rational reconstruction with |num|,|den| < 2^390, den odd;
# verification over 2400 letters by exact orbit simulation; eventual periodicity: period <= 400,
# preperiod <= 800, checked on the first 2400 letters.
import random, sys
from fractions import Fraction
N, BOUND, VER, PMAX, PREMAX = 800, 1 << 390, 2400, 400, 800

def is_primitive(M):
    d = len(M); P = [row[:] for row in M]
    for _ in range((d-1)**2 + 2):
        if all(P[i][j] > 0 for i in range(d) for j in range(d)): return True
        P = [[sum(P[i][k]*M[k][j] for k in range(d)) for j in range(d)] for i in range(d)]
    return False

def gen(rng):
    while True:
        d = rng.choice([2,3,4]); l = rng.choice([2,3,4])
        sig = []
        for a in range(d):
            w = [rng.randrange(d) for _ in range(l)]
            if a == 0: w[0] = 0
            sig.append(w)
        M = [[sig[a].count(b) for b in range(d)] for a in range(d)]
        if not is_primitive(M): continue
        pi = [rng.randrange(2) for _ in range(d)]
        if len(set(pi)) < 2: continue
        return d, l, sig, pi

def word(sig, pi, n):
    u = [0]
    while len(u) < n:
        u = [b for a in u for b in sig[a]]
    return [pi[a] for a in u[:n]]

def evper(w):
    n = len(w)
    for p in range(1, PMAX+1):
        s = n - p  # find minimal s with w[i]==w[i+p] for all i in [s, n-p)
        i = n - p - 1
        while i >= 0 and w[i] == w[i+p]: i -= 1
        s = i + 1
        if s <= PREMAX: return p, s
    return None

def value_mod(w, q, r, N):
    mod = 1 << N; qi = pow(q, -1, mod); x = 0; h = 0; p2 = 1
    for i in range(N):
        if w[i]:
            x = (x - r * p2 * pow(qi, h+1, mod)) % mod
            h += 1
        p2 = (p2 * 2) % mod
    return x

def ratrec(x, N, B):
    r0, r1, s0, s1 = 1 << N, x, 0, 1
    while r1 >= B:
        qq = r0 // r1
        r0, r1 = r1, r0 - qq*r1
        s0, s1 = s1, s0 - qq*s1
    a, b = r1, s1
    if b == 0 or abs(b) >= B or b % 2 == 0: return None
    if b < 0: a, b = -a, -b
    return Fraction(a, b)

def verify(z, w, q, r):
    x = z
    for i in range(len(w)):
        par = x.numerator % 2
        if par != w[i]: return i
        x = x/2 if par == 0 else (q*x + r)/2
    return None

rng = random.Random(20261213)
cases = [gen(rng) for _ in range(200)]
for (q, r) in [(5, 1), (3, -1)]:
    stats = dict(per=0, aper=0, per_rat=0, per_norat=0, aper_rat=0, aper_cand=0)
    notes = []
    for idx, (d, l, sig, pi) in enumerate(cases):
        w = word(sig, pi, VER)
        ep = evper(w)
        x = value_mod(w, q, r, N)
        z = ratrec(x, N, BOUND)
        ok = False
        if z is not None:
            fail = verify(z, w, q, r)
            ok = fail is None
        if ep:
            stats['per'] += 1
            if ok: stats['per_rat'] += 1
            else: stats['per_norat'] += 1; notes.append(('per_norat', idx, ep, sig, pi))
        else:
            stats['aper'] += 1
            if z is not None: stats['aper_cand'] += 1; notes.append(('aper_cand', idx, fail if z else None))
            if ok: stats['aper_rat'] += 1; notes.append(('APER_RAT', idx, sig, pi, z))
    print((q, r), stats)
    for nt in notes[:10]: print('  ', nt)
