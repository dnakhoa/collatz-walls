import numpy as np
from math import gcd
tot_o=tot_e=0.0; rows=[]
for t in range(4,23):
    full=(1<<t)-1
    w=np.arange(1,1<<t,dtype=np.int64)
    pc=np.zeros(len(w),dtype=np.int64)
    canon=w.copy(); prim=np.ones(len(w),bool)
    for s in range(t): pc+=(w>>s)&1
    for r in range(1,t):
        rot=((w>>r)|(w<<(t-r)))&full; canon=np.minimum(canon,rot); prim&=rot!=w
    keep=prim&(canon==w); w=w[keep]; pc=pc[keep]
    for a in range(1,t):
        g=gcd(t,a)
        if g==1 or 2**t<=3**a: continue
        for g0 in [x for x in range(2,g+1) if g%x==0]:
            M0=2**(t//g0)-3**(a//g0)
            if M0<=1: continue
            ww=w[pc==a]; c=np.zeros(len(ww),dtype=np.int64); 
            for s in range(t):
                e=((ww>>s)&1)==1; c=np.where(e,(3*c+pow(2,s,M0))%M0,c)
            hit=int((c==0).sum()); N=len(ww)
            rows.append((t,a,g0,M0,N,hit,N/M0)); tot_o+=hit; tot_e+=N/M0
print("shape (t,a), fold g0, M0=2^(t/g0)-3^(a/g0), primitive necklaces, with M0 | c, expected N/M0")
for r in rows:
    if r[6]>=3: print("  ",r[:6],"%.1f"%r[6])
print("all rows: found %d, expected under uniformity %.1f"%(tot_o,tot_e))
big=[r for r in rows if r[3]>=5]
print("rows with M0>=5: found %d, expected %.1f"%(sum(r[5] for r in big),sum(r[6] for r in big)))
