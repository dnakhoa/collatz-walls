"""Section 186: one-arc rotation codings, partial quotients in {1,2}.
For every digit string d in {1,2}^N, alpha = [0; d, 1, 1, ...], levels k = 4..N-2.
All endpoint positions (one test point per gap of the partition by the first q_N
points).  Exact pairwise necessary conditions of the chain (Section 176, 180 item 2)
with the worst constant c = log2 3 and slack S on c:
  no mismatch: fail;  one at u1: u1+1 <= c and lam+1 <= c(u1+1);
  two at u1 <= u2: u1+1 <= c, u2+1 <= c(u1+1), lam+1 <= c(u2+1)      (c := S*log2 3)
Counts the strings for which some pair of positions passes every level.
Fixed first: S = 1.005, KMIN = 4, N = 9, 10, 11, 12.
usage: python3 mixed_digits_windows.py N [S] [procs] [KMIN]"""
import sys, math, bisect, itertools
from multiprocessing import Pool
B = 192; M = 1 << B
N = int(sys.argv[1]); S = float(sys.argv[2]) if len(sys.argv) > 2 else 1.005
PROCS = int(sys.argv[3]) if len(sys.argv) > 3 else 5
KMIN = int(sys.argv[4]) if len(sys.argv) > 4 else 4
C = S * math.log2(3); KMAX = N - 2
def run(digs):
    a = list(digs) + [1] * 80
    p = [1, 0]; q = [0, 1]                      # convergents of [0; a1, a2, ...]: q_0 = 1
    for x in a: p.append(x * p[-1] + p[-2]); q.append(x * q[-1] + q[-2])
    q = q[1:]; p = p[1:]                        # q[k] = q_k, p[k] = p_k
    A = (p[-1] << B) // q[-1]
    pts = [(i * A) % M for i in range(q[N])]
    deep = sorted(pts)
    mids = [(deep[j] + deep[j + 1]) // 2 for j in range(len(deep) - 1)] + [((deep[-1] + M + deep[0]) // 2) % M]
    alive = list(range(len(mids))); U = {n: [] for n in alive}; lams = []
    for k in range(KMIN, KMAX + 1):
        Q, qk = q[k + 1], q[k]; lam = Q / qk; lams.append(lam)
        d = (qk * A) % M; sig = 1 if d < M // 2 else -1; delta = d if sig == 1 else M - d
        srt = sorted((pts[i], i) for i in range(Q)); xs = [x for x, _ in srt]
        nxt = []
        for n in alive:
            e = mids[n]
            if sig == 1: j = bisect.bisect_left(xs, e) - 1; x, i = srt[j]; dist = (e - x) % M
            else: j = bisect.bisect_right(xs, e) % Q; x, i = srt[j]; dist = (x - e) % M
            u = i / qk if dist < delta else None
            # single-endpoint necessary condition: present and u+1 <= C^2, or absent with lam+1 <= C^2
            if (u is not None and u + 1 <= C * C) or (u is None and lam + 1 <= C * C):
                U[n].append(u); nxt.append(n)
        alive = nxt
        if not alive: return (digs, 0, 0)
    tups = sorted({tuple(U[n]) for n in alive}, key=str)
    def ok(x, y):
        for a_, b_, lam in zip(x, y, lams):
            pr = sorted(t for t in (a_, b_) if t is not None)
            if not pr: return False
            if pr[0] + 1 > C: return False
            if len(pr) == 1:
                if lam + 1 > C * (pr[0] + 1): return False
            else:
                if pr[1] + 1 > C * (pr[0] + 1) or lam + 1 > C * (pr[1] + 1): return False
        return True
    cnt = sum(1 for i, x in enumerate(tups) for y in tups[i:] if ok(x, y))
    return (digs, len(tups), cnt)
if __name__ == '__main__':
    with Pool(PROCS) as pool: res = pool.map(run, list(itertools.product((1, 2), repeat=N)), chunksize=8)
    hits = [r for r in res if r[2]]
    print('N=%d levels %d..%d S=%.3f strings=%d with a surviving pair=%d' % (N, KMIN, KMAX, S, len(res), len(hits)))
    for r in hits[:10]: print('  ', ''.join(map(str, r[0])), 'single tuples', r[1], 'pairs', r[2])
