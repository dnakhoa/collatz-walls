"""Scratch checks for GENERATION_CHAIN.md (not kept in the repo)."""
from fractions import Fraction as Fr
from itertools import product
from collections import defaultdict
import random, sys

def orbit_data(n, J):
    y, k, c = n, 0, 0
    par = []
    for j in range(J):
        if y & 1:
            par.append(1); y, c, k = (3*y+1)>>1, 3*c + (1<<j), k+1
        else:
            par.append(0); y >>= 1
    return y, k, c, par

def sigma_mod(b, M):
    mod = 3**M; s = 0; A = 0
    for i, bi in enumerate(b):
        A += bi
        s = (s + pow(3, i, mod) * pow(2, -A, mod)) % mod
    return s, A

def compositions_upto(k, T):
    # all b in Z_{>=1}^k with sum <= T
    if k == 0:
        yield (); return
    def rec(prefix, rem, left):
        if left == 0:
            yield tuple(prefix); return
        for g in range(1, rem - (left-1) + 1):
            yield from rec(prefix+[g], rem-g, left-1)
    yield from rec([], T, k)

def mu(k, M, T):
    """mu_{k,M}(x,t) = P(sigma_b = x mod 3^M, A(b) = t) for t <= T, exact."""
    d = defaultdict(Fr)
    for b in compositions_upto(k, T):
        x, A = sigma_mod(b, M)
        d[(x, A)] += Fr(1, 2**A)
    return d

ok_all = True
def report(name, ok, detail=""):
    global ok_all
    ok_all &= ok
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")

# A. affine formula, exactness, and X = sigma_b (dictionary) exhaustively
for J in (8, 12):
    bad = 0
    for n in range(1 << J):
        y, k, c, par = orbit_data(n, J)
        if (1 << J)*y != 3**k*n + c or not (0 <= y < 3**k): bad += 1; continue
        odd = [t for t in range(J) if par[t]]
        if k == 0: continue
        r = [J - t for t in odd]           # r_i = J - t_i
        b = [r[k-1]] + [r[k-j] - r[k-j+1] for j in range(2, k+1)]
        M = k + 3
        X = c * pow(1 << J, -1, 3**M) % 3**M
        s, A = sigma_mod(b, M)
        if s != X or A != J - odd[0] or X % 3**k != y: bad += 1
    report(f"A. affine formula, 0<=T^J n<3^k, X = sigma_b, A(b)=J-z  (J={J}, all n)", bad == 0)

# B. dictionary weight: P(K=k, X mod 3^{k+a}=x) = sum_t w(t) mu_{k,k+a}(x,t), exact, J=12, a=2
J, a = 12, 2
lhs = defaultdict(Fr)
for n in range(1 << J):
    y, k, c, par = orbit_data(n, J)
    M = k + a
    X = c * pow(1 << J, -1, 3**M) % 3**M
    lhs[(k, X)] += Fr(1, 2**J)
bad = 0; cells = 0
for k in range(0, J+1):
    m = mu(k, k+a, J)
    rhs = defaultdict(Fr)
    for (x, t), p in m.items():
        rhs[x] += Fr(1, 2**(J-t)) * p
    keys = set(x for (kk, x) in lhs if kk == k) | set(rhs)
    for x in keys:
        cells += 1
        if lhs.get((k, x), 0) != rhs.get(x, 0): bad += 1
report(f"B. dictionary with weight w(t)=2^-(J-t)1[t<=J], incl. k=0 (J={J}, a={a})", bad == 0, f"{cells} cells, {bad} mismatches")

# C. L1 identity: P(K=k, T^J n = x mod 3^M) = sum_t w(t) sum_u P^(M)(x,u) nu_{k-M}(t-u)
from math import comb
def nu(s, v):
    if s == 0: return Fr(1) if v == 0 else Fr(0)
    if v < s: return Fr(0)
    return Fr(comb(v-1, s-1), 2**v)
for J, M in ((12, 2), (12, 3), (14, 2), (14, 3)):
    lhs = defaultdict(Fr)
    for n in range(1 << J):
        y, k, c, par = orbit_data(n, J)
        if k >= M: lhs[(k, y % 3**M)] += Fr(1, 2**J)
    PM = mu(M, M, J)
    bad = 0; maxdiff = 0
    for k in range(M, J+1):
        for x in range(3**M):
            r = Fr(0)
            for (xx, u), p in PM.items():
                if xx != x: continue
                for t in range(u, J+1):
                    r += Fr(1, 2**(J-t)) * p * nu(k-M, t-u)
            if r != lhs.get((k, x), 0): bad += 1
    report(f"C. L1 low-digit identity (J={J}, M={M}, all k>=M, all x)", bad == 0, f"{bad} mismatches")

# D. one-gap step and deconvolution identity E_k f = E_{k+1} Rf, exact with random f
random.seed(1)
bad = 0
for trial in range(40):
    k = random.randint(1, 4); a = random.randint(1, 3); Tm = k + 6
    Mod = 3**(k+a)
    f = {}
    def F(x, t):
        if t > Tm or t < 0: return 0
        if (x, t) not in f: f[(x, t)] = Fr(random.randint(-5, 5), random.randint(1, 4))
        return f[(x, t)]
    mk = mu(k, k+a, Tm)
    Ek = sum(p * F(x, t) for (x, t), p in mk.items())
    mk1 = mu(k+1, k+a, Tm+1)
    def R(y, t):
        sh = pow(3, k, Mod) * pow(2, -t, Mod) % Mod
        return 2*F((y - sh) % Mod, t-1) - F((y - sh) % Mod, t)
    Ek1 = sum(p * R(x, t) for (x, t), p in mk1.items())
    if Ek != Ek1: bad += 1
report("D. deconvolution identity E_k f = E_(k+1) Rf (40 random f, exact)", bad == 0, f"{bad} failures")

# E. R commutes with fibre averaging (m0 <= k), and sup|Rf| <= 3 sup|f|
bad = 0
for trial in range(20):
    k = random.randint(1, 3); a = random.randint(1, 2); m0 = random.randint(1, k)
    Mod = 3**(k+a); Tm = 6
    f = {(x, t): Fr(random.randint(-3, 3)) for x in range(Mod) for t in range(Tm+2)}
    def avg(g):
        out = {}
        for (x, t) in g:
            fib = [y for y in range(Mod) if (y - x) % 3**m0 == 0]
            out[(x, t)] = sum(g[(y, t)] for y in fib) / len(fib)
        return out
    def Rop(g):
        out = {}
        for x in range(Mod):
            for t in range(1, Tm+2):
                sh = pow(3, k, Mod) * pow(2, -t, Mod) % Mod
                out[(x, t)] = 2*g.get(((x-sh) % Mod, t-1), 0) - g.get(((x-sh) % Mod, t), 0)
        return out
    A1 = Rop(avg(f)); A2 = avg(Rop(f))
    if any(A1[key] != A2[key] for key in A1): bad += 1
    if max(abs(v) for v in Rop(f).values()) > 3*max(abs(v) for v in f.values()): bad += 1
report("E. R commutes with fibre averaging; |Rf| <= 3|f| (20 random f)", bad == 0)

# F. numbers: D_k(a) (t truncated at T, tail mass reported) and the ratio D_k(a)/D_{k+1}(a-1)
def Dka(k, a, m0, T):
    m = mu(k, k+a, T); Mod = 3**(k+a)
    tot = Fr(0)
    byt = defaultdict(dict)
    for (x, t), p in m.items(): byt[t][x] = p
    for t, row in byt.items():
        fib = defaultdict(Fr)
        for x, p in row.items(): fib[x % 3**m0] += p
        for x in range(Mod):
            tot += abs(row.get(x, 0) - fib[x % 3**m0] / 3**(k+a-m0))
    tail = 1 - sum(m.values())
    return float(tot), float(tail)
print("F. D_k(a) at m0=1 (t truncated at T=k+a+14; tail mass = neglected mass):")
for k, a in ((1, 1), (2, 1), (1, 2), (2, 2), (3, 1)):
    T = k + a + 14
    d1, t1 = Dka(k, a, 1, T)
    d2, t2 = Dka(k+1, a-1, 1, T)
    print(f"   k={k} a={a}: D_k(a)={d1:.4f} (tail {t1:.1e}), D_(k+1)(a-1)={d2:.4f} (tail {t2:.1e}), ratio {d1/d2:.3f} <= 3: {d1 <= 3*d2 + 2*t1}")

# G. tenth-look LHS for n < 2^J, m0 = k: sum_alpha sum_y |P(K=k,n=alpha,T^J n=y) - 3^-a P(K=k,T^J n=y)|
for J, a in ((14, 1), (14, 2), (16, 2)):
    cnt = defaultdict(int); cnt2 = defaultdict(int)
    for n in range(1 << J):
        y, k, c, par = orbit_data(n, J)
        cnt[(k, n % 3**a, y)] += 1; cnt2[(k, y)] += 1
    per_k = defaultdict(float)
    for (k, al, y), v in list(cnt.items()):
        pass
    for (k, y), v in cnt2.items():
        for al in range(3**a):
            per_k[k] += abs(cnt.get((k, al, y), 0) - v / 3**a) / 2**J
    tot = sum(per_k.values()); cen = sum(per_k[k] for k in per_k if abs(k - J/2) <= 1)
    print(f"G. J={J} a={a}: summed over k of the tenth-look LHS (m0=k) = {tot:.4f}; at the 3 central k: {cen:.4f}")

# H. L5: progression of step 3^m, length L, reduced mod 2^j: TV <= 2^j/(4L)
bad = 0
for trial in range(300):
    m = random.randint(1, 4); j = random.randint(1, 8); L = random.randint(1, 3000); c = random.randint(0, 10**6)
    cnt = defaultdict(int)
    for q in range(L): cnt[(c + 3**m*q) % 2**j] += 1
    tv = 0.5*sum(abs(cnt.get(x, 0)/L - 1/2**j) for x in range(2**j))
    if tv > 2**j/(4*L) + 1e-12: bad += 1
report("H. L5 progression bound TV <= 2^j/(4L) (300 random cases)", bad == 0)

# I. c_t/(3^{K_t}N) = sum over odd s<t of 2^s/(3^{K_s+1} N)  (exact)
bad = 0
for trial in range(2000):
    N = random.randint(1, 10**12); t = random.randint(1, 60)
    y, K, c = N, 0, 0; acc = Fr(0)
    for s in range(t):
        if y & 1:
            acc += Fr(2**s, 3**(K+1) * N); y, c, K = (3*y+1)//2, 3*c + 2**s, K+1
        else: y //= 2
    if Fr(c, 3**K * N) != acc or 2**t * y != 3**K*N + c: bad += 1
report("I. c_t/(3^K_t N) = sum_s 2^s/(3^(K_s+1) N), 2^t T^t N = 3^K_t N + c_t (2000 cases)", bad == 0)
print("ALL PASS" if ok_all else "SOME FAILED")
