import numpy as np, math, sys
from math import comb
def run(K, mul, add, TMAX, label):
    N=1<<K; n=np.arange(3,N,dtype=np.int64); y=n.copy(); big=[]   # big: (n0, value) in exact ints
    LIM=1<<59
    # model: P(mul^a > 2^t) with a ~ Binomial(t, 1/2)
    lm=math.log2(mul)
    rows=[]; last=0; first_zero=None
    for t in range(1,TMAX+1):
        o=(y&1)==1
        y=np.where(o,(mul*y+add)>>1,y>>1)
        m=y>LIM
        if m.any():
            big+= [(int(a),int(b)) for a,b in zip(n[m],y[m])]; n=n[~m]; y=y[~m]
        nb=[]
        cntb=0
        for n0,v in big:
            v=(mul*v+add)>>1 if v&1 else v>>1
            if v<LIM and False: pass
            nb.append((n0,v)); cntb+= v>n0
        big=nb
        A=int((y>n).sum())+cntb
        P=sum(comb(t,a) for a in range(t+1) if a*lm>t)/2**t
        mod=(N-3)*P
        if A>0: last=t
        if t%20==0 or t in (K,): rows.append((t,A,round(mod,2) if mod>0.01 else float("%.2g"%mod),round(A/mod,2) if mod>1e-300 else None))
    tm=next(t for t in range(1,5000) if (N-3)*sum(comb(t,a) for a in range(t+1) if a*lm>t)/2**t<1 and t>K)
    print("%s K=%d: (t, A_t, model, ratio):"%(label,K), rows)
    print("    last t with A_t>0 (up to %d): %d ; model count first below 1 at t=%d ; exact-int orbits used: %d"%(TMAX,last,tm,len(big)))
K=int(sys.argv[1])
run(K,3,1,int(sys.argv[2]),"3x+1")
run(K,3,-1,int(sys.argv[2]),"3x-1")
