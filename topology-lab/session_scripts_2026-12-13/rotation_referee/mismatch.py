"""Referee check of Sections 176 item 2 and 177 item 5 (rotation codings).
Exact-ish integer arithmetic: points are integers mod M = 2^256 approximating the circle.
Test list fixed before running (see CONFIGS)."""
from decimal import Decimal, getcontext
getcontext().prec = 100
M = 1 << 256

def dec_alpha(name):
    if name == 'golden': return (Decimal(5).sqrt() - 1) / 2
    if name == 'sqrt2-1': return Decimal(2).sqrt() - 1
    if name == 'e-2': return Decimal(1).exp() - 2
    if name == 'a10': return Decimal(26).sqrt() - 5   # [0;10,10,...]
    raise ValueError

def cf_convergents(x, qmax):
    # denominators q_k of x in (0,1)
    qs = [1]  # q_0 = 1 (a_0 = 0)
    qprev, q = 0, 1
    y = x
    while True:
        y = 1 / y
        a = int(y); y = y - a
        qprev, q = q, a * q + qprev
        qs.append(q)
        if q > qmax: break
    return qs

def toint(d): return int((d % 1) * M) % M

def member(x, intervals):
    # intervals: list of (lo, hi, lo_closed, hi_closed) as ints on circle; arc from lo going up to hi (may wrap)
    for lo, hi, lc, hc in intervals:
        L = (hi - lo) % M
        t = (x - lo) % M
        if t == 0:
            if lc: return True
            continue
        if t < L: return True
        if t == L and hc: return True
    return False

def run(alpha_name, beta_spec, A_spec, label, qmax=12000, detail=False):
    al = dec_alpha(alpha_name); a = toint(al)
    qs = cf_convergents(al, 3 * qmax)
    intervals, beta = A_spec(a), beta_spec(a)
    marcs = len(intervals)
    N = qs[-1] + qs[-2] + 5
    w = [1 if member((beta + i * a) % M, intervals) else 0 for i in range(N)]
    worst = 0; per = []
    for k in range(len(qs) - 1):
        q, Q = qs[k], qs[k + 1]
        if q > qmax or Q + q > N: break
        mm = [i for i in range(Q) if w[i] != w[i + q]]
        per.append((k, q, Q, mm if len(mm) <= 6 else len(mm)))
        worst = max(worst, len(mm))
    print(f"{label:55s} alpha={alpha_name:8s} 2m={2*marcs} max mismatches={worst} levels={len(per)}")
    if detail:
        for row in per: print("    ", row)
    return w

H = lambda d: toint(Decimal(str(d)))
def oneint(th, lc=True, hc=False, lo=0.0):
    return lambda a: [(H(lo), H((lo + th) % 1), lc, hc)]

if __name__ == '__main__':
    alphas = ['golden', 'sqrt2-1', 'e-2', 'a10']
    for al in alphas:
        for b in [0, 0.3, 0.7123456]:
            for th in [0.95, 0.5, 0.123]:
                run(al, lambda a, b=b: H(b), oneint(th), f"[0,{th}) beta={b}")
        run(al, lambda a: (7 * a) % M, oneint(0.95), "[0,.95) beta={7alpha}")
        run(al, lambda a: (H(0.95) - 4 * a) % M, oneint(0.95), "[0,.95) beta=.95-4alpha (endpoint on orbit)")
        run(al, lambda a: 0, oneint(0.95, True, True), "[0,.95] closed beta=0")
        run(al, lambda a: 0, oneint(0.95, False, False), "(0,.95) open beta=0")
        run(al, lambda a: H(0.3), oneint(0.35, True, False, lo=0.8), "wrap arc [.8,.15) beta=.3")
        run(al, lambda a: H(0.3), lambda a: [(H(.1), H(.3), True, False), (H(.5), H(.9), True, False)], "[.1,.3)u[.5,.9) beta=.3")
        run(al, lambda a: H(0.3), lambda a: [(H(0), H(.5), True, False), (H(.501), H(.9), True, False)], "[0,.5)u[.501,.9) beta=.3 (small gap)")
        run(al, lambda a: (3 * a) % M, lambda a: [(0, (5 * a) % M, True, False), ((5 * a) % M, (9 * a) % M, False, True)], "[0,5a)u(5a,9a] shared endpoint beta=3a")
