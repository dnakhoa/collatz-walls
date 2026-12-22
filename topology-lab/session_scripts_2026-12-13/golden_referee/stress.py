"""Independent referee check of OPEN_BARRIER Section 179 (golden rotation, one arc).
Exact model: alpha ~ A/M with M = 2^128 (continued fraction agrees with golden far beyond q=10^5),
all points are integer residues mod M, so orbit coincidences are exact in the model.
w_i = 1 iff t_i = (i*A - U) mod M lies in the arc from 0 to TH (length TH), with closure flags cl, cr.
usage: python3 -I stress.py MODE [args]
"""
import sys, random, math
M = 1 << 128
s5 = math.isqrt(5 * M * M)          # floor(sqrt5 * M)
A = (s5 - M) // 2                   # floor(alpha*M)
F = [1, 2]
while F[-1] < 300000: F.append(F[-1] + F[-2])
C_WORST = math.log2(3)

def word(U, TH, cl, cr, N):
    bits = []
    t = (-U) % M
    for i in range(N):
        ins = (0 < t < TH) or (cl and t == 0) or (cr and t == TH)
        bits.append('1' if ins else '0')
        t += A
        if t >= M: t -= M
    return int(''.join(reversed(bits)), 2)

def mism(W, q, Q):
    X = (W ^ (W >> q)) & ((1 << Q) - 1)
    out = []
    while X:
        low = X & -X
        out.append(low.bit_length() - 1)
        X ^= low
    return out

def violates(b, q, Q, c, slack=1.0, add=0):
    if len(b) >= 3: return 'r>=3'
    bb = [-1] + b + [Q]
    for j in range(len(bb) - 1):
        s = bb[j] + 1; L = bb[j + 1] - bb[j] - 1
        if L > (c - 1) * (s + q) * slack + add:
            return 'stretch%d' % j
    return None

def tpos(i, U):
    return (i * A - U) % M

def run_case(U, TH, cl, cr, kmin, kmax, c=C_WORST):
    N = F[kmax + 1] + F[kmax] + 2
    W = word(U, TH, cl, cr, N)
    viol = 0; viol_slack = 0; r3 = 0; rows = []
    for k in range(kmin, kmax + 1):
        q, Q = F[k], F[k + 1]
        b = mism(W, q, Q)
        v = violates(b, q, Q, c)
        if v == 'r>=3': r3 += 1
        if v: viol += 1
        if violates(b, q, Q, c, 1.03, 3): viol_slack += 1
        rows.append((k, q, b, v))
    return viol, viol_slack, r3, rows

def attribute(b, U, TH, q):
    # which endpoint each mismatch belongs to: t_i near 0 (endpoint U) or near TH
    res = []
    for i in b:
        t = tpos(i, U)
        d0 = min(t, M - t); d1 = min(abs(t - TH), M - abs(t - TH))
        res.append('e' if d0 < d1 else 'f')
    return res

if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'random':
        seed, n, kmax = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
        rnd = random.Random(seed)
        kmin = 7  # q = 34
        worst = None; hist = {}; r3tot = 0; minslack = 10**9
        for case in range(n):
            U = rnd.randrange(M)
            u = rnd.random()
            if case % 10 == 0: th = rnd.choice([0.001, 0.01, 0.99, 0.999, 0.9999]) * rnd.uniform(0.99, 1.0)
            else: th = rnd.uniform(0.0, 1.0)
            TH = int(th * M) or 1
            cl, cr = rnd.random() < 0.5, rnd.random() < 0.5
            viol, vs, r3, rows = run_case(U, TH, cl, cr, kmin, kmax)
            r3tot += r3
            hist[viol] = hist.get(viol, 0) + 1
            minslack = min(minslack, vs)
            if worst is None or viol < worst[0]: worst = (viol, case, th, [(k, len(b), v) for k, q, b, v in rows])
        print('levels per case', kmax - kmin + 1, 'q from', F[kmin], 'to', F[kmax])
        print('hist of #violating levels:', dict(sorted(hist.items())))
        print('r>=3 levels total:', r3tot, ' min violating levels with 3% slack+3:', minslack)
        print('worst case:', worst[:3]); print(worst[3])
