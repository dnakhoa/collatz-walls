"""Return count A_t(2^K) = #{3 <= n < 2^K : T^t(n) > n} against the fair-coin value
(OPEN_BARRIER.md, Section 39, item 49).

    python3 capped_run.py 5 400 python3 -u return_count_sweep.py 10 21

Sizes 10 to 21 take about five minutes; the sibling-map runs at the end are slow.
"""
import numpy as np, math, sys
from math import comb
_PC={}
def Pm(t,lm):
    k=(t,lm)
    if k not in _PC: _PC[k]=sum(comb(t,a) for a in range(t+1) if a*lm>t)/2**t
    return _PC[k]
def run(K, mul, add, TMAX):
    N=1<<K; n=np.arange(3,N,dtype=np.int64); y=n.copy()
    lm=math.log2(mul); LIM=1<<58; frozen=0   # frozen: orbits that left int range, counted as above forever (upper bound)
    best=(0,0,0,0); last=0; exc=(0,0)
    for t in range(1,TMAX+1):
        o=(y&1)==1; y=np.where(o,(mul*y+add)>>1,y>>1)
        m=y>LIM
        if m.any(): frozen+=int(m.sum()); n=n[~m]; y=y[~m]
        A=int((y>n).sum())+frozen
        P=Pm(t,lm); mod=(N-3)*P
        if A>0: last=t
        if t>=K:
            if A/mod>best[0]: best=(round(A/mod,3),t,A,round(mod,2))
            if A-mod>exc[0]: exc=(round(A-mod,1),t)
    tm=next(t for t in range(K+1,6000) if (N-3)*Pm(t,lm)<1)
    return best,exc,last,tm,frozen
for K in range(int(sys.argv[1]),int(sys.argv[2])+1):
    b,e,l,tm,f=run(K,3,1,int(4*tm0) if False else 16*K+60)
    print(flush=True,end="");print("3x+1 K=%2d: sup over t>=K of A_t/model = %s (t, A, model) ; largest A-model = %s ; last t with A_t>0: %d ; model below 1 from t=%d ; left int range: %d"%(K,b,e,l,tm,f))
for K in ((12,16,20) if int(sys.argv[1])<=12 else ()):
    b,e,l,tm,f=run(K,3,-1,16*K+60); print("3x-1 K=%2d: sup ratio %s ; last t with A_t>0: %d of %d ; model below 1 from %d"%(K,b,l,16*K+60,tm))
for K in ((12,16) if int(sys.argv[1])<=12 else ()):
    b,e,l,tm,f=run(K,5,1,300); print("5x+1 K=%2d: sup ratio %s ; last t with A_t>0: %d of 300 ; left int range (counted as above): %d"%(K,b,l,f))
