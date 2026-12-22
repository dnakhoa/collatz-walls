import numpy as np, sys
from math import gcd
TMAX=int(sys.argv[1]); QMAX=int(sys.argv[2])
def phi(n): return sum(1 for k in range(1,n+1) if gcd(k,n)==1)
PHI=[0]+[phi(q) for q in range(1,QMAX+1)]
rows=[]
for t in range(3,TMAX+1):
    full=(1<<t)-1
    w=np.arange(1,1<<t,2,dtype=np.int64)          # odd-start words (bit 0 = first step odd)
    pc=np.zeros(len(w),dtype=np.int64); c=np.zeros(len(w),dtype=np.int64)
    for s in range(t):
        e=((w>>s)&1)==1; pc+=e; c=np.where(e,3*c+(1<<s),c)
    canon=w.copy(); prim=np.ones(len(w),bool)
    for r in range(1,t):
        rot=((w>>r)|(w<<(t-r)))&full
        canon=np.minimum(canon,rot); prim&=rot!=w
    M=(1<<t)-np.power(3,pc)
    ok=(M>1)&prim; w=w[ok]; c=c[ok]; M=M[ok]; pc=pc[ok]; canon=canon[ok]
    order=np.argsort(canon,kind="stable"); canon=canon[order]; c=c[order]; M=M[order]; pc=pc[order]
    first=np.ones(len(canon),bool); first[1:]=canon[1:]!=canon[:-1]
    idx=np.cumsum(first)-1
    cmin=np.full(idx[-1]+1,np.iinfo(np.int64).max); np.minimum.at(cmin,idx,c)
    Mn=M[first]; an=pc[first]; cn=c[first]       # one row per primitive necklace
    dn=Mn//np.gcd(cn,Mn)
    dsh=[Mn//np.gcd(cmin+2*j,Mn) for j in range(1,9)]
    for a in np.unique(an).tolist():
        sel=an==a; Ma=int(Mn[sel][0]); cm=cmin[sel]; d=dn[sel]; N=int(sel.sum())
        for q in range(2,QMAX+1):
            if Ma%q==0 and q<Ma:
                Nq=int((cm*q>=Ma).sum())
                okc=cm*q>=Ma
                rows.append((t,a,q,N*PHI[q]/Ma,Nq*PHI[q]/Ma,int((d==q).sum()),[int(((x[sel]==q)&okc).sum()) for x in dsh]))

print("triples:",len(rows))
print("band of corrected expectation | triples | expected | real cycles | control (numerator shifted by 2j, j=1..8): mean and the eight values")
for lo,hi in ((1e-9,0.05),(0.05,0.1),(0.1,0.2),(0.2,0.3),(0.3,0.5),(0.5,1),(1,5)):
    sub=[r for r in rows if lo<=r[4]<hi]
    ctl=[sum(r[6][j] for r in sub) for j in range(8)]
    print("  [%g,%g) | %d | %.2f | %d | %.1f %s"%(lo,hi,len(sub),sum(r[4] for r in sub),sum(r[5] for r in sub),sum(ctl)/8,ctl))
