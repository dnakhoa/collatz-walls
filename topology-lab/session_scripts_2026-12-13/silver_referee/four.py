import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check184 import *
for name, pre in (('silver', []), ('p1', [3, 1])):
    a, A, q = build(pre)
    for k in range(4, 9):
        N = q[k + 5]
        deep = sorted((i * A) % MOD for i in range(N))
        mids = [(deep[t] + deep[t + 1]) // 2 for t in range(N - 1)] + [((deep[-1] + MOD + deep[0]) // 2) % MOD]
        cache = {}
        m = [mismatch_indices(A, q, k + d, mids, cache) for d in range(4)]
        four = [n for n in range(N) if all(m[d][n] is not None for d in range(4))]
        mn = min(m[3][n] for n in four)
        print(name, k, 'min idx_{k+3}', mn, 'q_k+q_{k+1}+q_{k+2}', q[k] + q[k + 1] + q[k + 2], 'u=%.6f' % (mn / q[k + 3]))
