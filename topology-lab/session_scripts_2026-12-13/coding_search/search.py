# Refutation search for Section 162 item 4 / Section 163.
# Fixed before running: N=1200 bits, reconstruction bound 2^(N/2-10), verification 3N letters,
# eventual-periodicity window: period p<=400 holding on [N/2, 3N).
import random, sys
from fractions import Fraction
N = 1200
BOUND = 1 << (N // 2 - 10)
V = 3 * N
MOD = 1 << N

def primitive(M, d):
    # boolean matrix power
    B = [[1 if M[i][j] else 0 for j in range(d)] for i in range(d)]
    P = [row[:] for row in B]
    for _ in range(d * d + 2):
        if all(all(x for x in row) for row in P):
            return True
        P = [[1 if any(P[i][k] and B[k][j] for k in range(d)) else 0 for j in range(d)] for i in range(d)]
    return all(all(x for x in row) for row in P)

def fixed_word(sig, n):
    u = [0]
    i = 0
    while len(u) < n:
        u.extend(sig[u[i]][1:] if i == 0 else sig[u[i]])
        i += 1
    return u[:n]

def xi_mod(w):
    inv3 = pow(3, -1, MOD)
    s = 0; h = 0; p3 = 1  # p3 = 3^{-h}
    for i in range(N):
        if w[i]:
            s = (s + (1 << i) * p3) % MOD
            h += 1; p3 = p3 * inv3 % MOD
    return (-s * inv3) % MOD

def gauss(x):
    # lattice {(b,a): a = b x mod 2^N}
    v1 = (1, x); v2 = (0, MOD)
    def n2(v): return v[0] * v[0] + v[1] * v[1]
    if n2(v1) > n2(v2): v1, v2 = v2, v1
    while True:
        dot = v1[0] * v2[0] + v1[1] * v2[1]
        m = (2 * dot + n2(v1)) // (2 * n2(v1))
        v2 = (v2[0] - m * v1[0], v2[1] - m * v1[1])
        if n2(v2) >= n2(v1):
            return v1
        v1, v2 = v2, v1

def parity_seq(x, n):
    out = []
    for _ in range(n):
        num, den = x.numerator, x.denominator
        b = num & 1
        out.append(b)
        x = (3 * x + 1) / 2 if b else x / 2
    return out

def ev_periodic(w, start, maxp=400):
    for p in range(1, maxp + 1):
        if all(w[i] == w[i + p] for i in range(start, len(w) - p)):
            return p
    return 0

def run_case(sig, pi):
    u = fixed_word(sig, V)
    w = [pi[a] for a in u]
    x = xi_mod(w)
    b, a = gauss(x)
    per = ev_periodic(w, N // 2)
    cand = None
    if b != 0 and max(abs(a), abs(b)) < BOUND and b % 2 == 1:
        cand = Fraction(a, b)
    ok = False
    if cand is not None:
        ok = parity_seq(cand, V) == w
    bits = max(abs(a).bit_length(), abs(b).bit_length())
    return per, cand, ok, bits

def main(seed=1, per_pair=40):
    rng = random.Random(seed)
    rows = []
    for d in (2, 3, 4):
        for l in (2, 3, 4):
            got = 0; tries = 0
            while got < per_pair and tries < 100000:
                tries += 1
                sig = [[rng.randrange(d) for _ in range(l)] for _ in range(d)]
                sig[0][0] = 0
                M = [[sig[a].count(b) for b in range(d)] for a in range(d)]
                if not primitive(M, d):
                    continue
                pi = [rng.randrange(2) for _ in range(d)]
                if len(set(pi)) == 1:
                    continue
                got += 1
                rows.append(('rand', d, l, sig, pi) + run_case(sig, pi))
    # constructed: codings likely eventually periodic
    cons = []
    # all-equal images (u periodic)
    for d in (2, 3, 4):
        for l in (2, 3, 4):
            for _ in range(3):
                img = [rng.randrange(d) for _ in range(l)]
                img[0] = 0
                if len(set(img)) < d:
                    img = list(range(d)) + [rng.randrange(d) for _ in range(l - d)] if l >= d else img
                sig = [img[:] for _ in range(d)]
                M = [[sig[a].count(b) for b in range(d)] for a in range(d)]
                if not primitive(M, d):
                    continue
                pi = [rng.randrange(2) for _ in range(d)]
                if len(set(pi)) == 1: pi[0] ^= 1
                cons.append((sig, pi))
    # period-doubling 0->01,1->00 coded identity (aperiodic, Toeplitz) and its 3-letter refinements
    cons.append(([[0, 1], [0, 0]], [1, 0]))
    cons.append(([[0, 1], [0, 0]], [0, 1]))
    # Thue-Morse on 4 letters coded to periodic: 0->01, 1->23? build sigma whose coding is (01)^inf
    cons.append(([[0, 1], [2, 1], [0, 3], [2, 3]], [0, 1, 0, 1]))
    cons.append(([[0, 1, 2], [0, 1, 2], [0, 1, 2]], [1, 0, 0]))
    cons.append(([[0, 1, 2], [1, 2, 0], [2, 0, 1]], [1, 1, 0]))  # sigma_1 of the file
    for sig, pi in cons:
        rows.append(('cons', len(sig), len(sig[0]), sig, pi) + run_case(sig, pi))
    return rows

if __name__ == '__main__':
    rows = main(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    tot = len(rows)
    per_rat = sum(1 for r in rows if r[5] and r[7])
    per_norat = [r for r in rows if r[5] and not r[7]]
    aper_rat = [r for r in rows if not r[5] and r[6] is not None]
    aper_norat = sum(1 for r in rows if not r[5] and r[6] is None)
    cand_fail = [r for r in rows if r[6] is not None and not r[7]]
    print('cases', tot, 'rand', sum(1 for r in rows if r[0] == 'rand'), 'cons', sum(1 for r in rows if r[0] == 'cons'))
    print('ev.periodic & rational verified', per_rat)
    print('ev.periodic & no verified rational', len(per_norat))
    for r in per_norat: print('   ', r[:5], 'period', r[5], 'cand', r[6], 'bits', r[8])
    print('aperiodic & candidate found', len(aper_rat))
    for r in aper_rat: print('   ', r[:5], r[6], r[7])
    print('aperiodic & no candidate', aper_norat)
    print('candidates failing verification', len(cand_fail))
    ap = [r[8] for r in rows if not r[5]]
    print('aperiodic shortest-vector bits: min', min(ap), 'max', max(ap), '(bound', N // 2 - 10, ', generic ~', N // 2, ')')
    for r in rows:
        if r[5] and r[7]:
            pass
    print('examples periodic rationals:', [(r[3], r[4], str(r[6])) for r in rows if r[5] and r[7]][:6])
