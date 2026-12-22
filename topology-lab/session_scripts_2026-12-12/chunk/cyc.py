import numpy as np, math
from math import comb
def census(t):
    a=max(a for a in range(t+1) if 3**a < 2**t); M=2**t-3**a
    small={}; mind=None
    CH=1<<22
    for lo in range(0,1<<t,CH):
        w=np.arange(lo,min(lo+CH,1<<t),dtype=np.int64)
        pc=np.zeros(len(w),dtype=np.int64)
        for s in range(t): pc+=(w>>s)&1
        w=w[pc==a]
        if not len(w): continue
        c=np.zeros(len(w),dtype=np.int64)
        for s in range(t):
            e=((w>>s)&1)==1
            c=np.where(e,3*c+(1<<s),c)
        d=M//np.gcd(c,M)
        sel=d<=200
        for dd,ww in zip(d[sel].tolist(),w[sel].tolist()):
            # primitive word only
            prim=all(((ww>>r)|(ww<<(t-r)))&((1<<t)-1)!=ww for r in range(1,t) if t%r==0)
            if prim: small[dd]=small.get(dd,0)+1
    N=comb(t,a)/t
    return a,M,N,{d:v//t for d,v in sorted(small.items())}
print("t, a, M=2^t-3^a, necklaces N~C(t,a)/t, N/M, cycles by reduced denominator d<=200 {d: number of cycles}")
for t in range(2,28):
    a,M,N,sm=census(t)
    print(t,a,M,round(N,1),"%.3g"%(N/M),sm,flush=True)
