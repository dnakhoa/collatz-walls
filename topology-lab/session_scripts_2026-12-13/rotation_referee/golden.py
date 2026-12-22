import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mismatch import *

al = dec_alpha('golden'); a = toint(al)
qs = cf_convergents(al, 40000)
print("q:", qs[:24])
# Part A: beta=0, [0,theta): mismatch positions per level, and sign of q_k alpha - p_k
for th in [0.95, 0.5, 0.3]:
    print(f"theta={th}")
    I = [(0, H(th), True, False)]
    N = qs[-1] + qs[-2] + 5
    w = [1 if member((i * a) % M, I) else 0 for i in range(N)]
    for k in range(2, len(qs) - 1):
        q, Q = qs[k], qs[k + 1]
        if Q + q > N or q > 12000: break
        sign = '+' if ((q * a) % M) < M // 2 else '-'
        mm = [i for i in range(Q) if w[i] != w[i + q]]
        atQ = w[Q] != w[Q + q]
        print(f"  k={k:2d} q={q:6d} Q={Q:6d} sign={sign} mismatches in [0,Q)={mm} mismatch at Q={atQ} r={len(mm)}")

# Part B: complexity p(n) for single interval [0,theta), beta=0 (or 0.3), theta on/off orbit of 0
def complexity(w, ns):
    out = []
    for n in ns:
        out.append(len({tuple(w[i:i + n]) for i in range(len(w) - n)}))
    return out
ns = [5, 10, 20, 40, 80, 120, 160]
L = 60000
for lab, th_int, beta, conv in [
        ("theta={2a}", (2 * a) % M, 0, (True, False)),
        ("theta={3a}", (3 * a) % M, 0, (True, False)),
        ("theta={-4a}", (-4 * a) % M, 0, (True, False)),
        ("theta={5a} beta=0.3", (5 * a) % M, H(0.3), (True, False)),
        ("theta=0.95", H(0.95), 0, (True, False)),
        ("theta=0.95 closed beta=0", H(0.95), 0, (True, True)),
        ("theta={3a} closed beta=0", (3 * a) % M, 0, (True, True)),
        ("theta={3a} open beta=0", (3 * a) % M, 0, (False, False)),
        ("theta=0.95 closed beta=.95-7a", H(0.95), (H(0.95) - 7 * a) % M, (True, True)),
        ("theta=0.95 open beta=-7a", H(0.95), (-7 * a) % M, (False, False))]:
    I = [(0, th_int, conv[0], conv[1])]
    w = [1 if member((beta + i * a) % M, I) else 0 for i in range(L)]
    ps = complexity(w, ns)
    print(f"{lab:32s} p(n)={ps}  p(n)-n={[p - n for p, n in zip(ps, ns)]}  p(n)-2n={[p - 2*n for p, n in zip(ps, ns)]}")
