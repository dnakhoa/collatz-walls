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
    for a in np.unique(an).tolist():
        sel=an==a; Ma=int(Mn[sel][0]); cm=cmin[sel]; d=dn[sel]; N=int(sel.sum())
        for q in range(2,QMAX+1):
            if Ma%q==0 and q<Ma:
                Nq=int((cm*q>=Ma).sum())
                rows.append((t,a,q,N*PHI[q]/Ma,Nq*PHI[q]/Ma,int((d==q).sum())))
def rep(col,name):
    print("%s: total expected %.1f, found %d"%(name,sum(r[col] for r in rows),sum(r[5] for r in rows)))
    for lo,hi in ((0,1e-9),(1e-9,0.05),(0.05,0.2),(0.2,1),(1,5),(5,1e9)):
        sub=[r for r in rows if lo<=r[col]<hi]
        print("  expected in [%g,%g): %d triples, expected total %.2f, found %d, triples with a cycle %d"%(lo,hi,len(sub),sum(r[col] for r in sub),sum(r[5] for r in sub),sum(1 for r in sub if r[5])))
print("triples (t,a,q), 3<=t<=%d, 1<q<=%d: %d"%(TMAX,QMAX,len(rows)))
rep(3,"uniform model, all necklaces"); rep(4,"uniform model, only necklaces whose smallest odd member would be at least 1")
hit=sorted([r for r in rows if r[5]],key=lambda r:r[4])[:5]
print("cycles at the smallest corrected expectations (t,a,q,E,E',found):",[(r[0],r[1],r[2],round(r[3],3),round(r[4],3),r[5]) for r in hit])
print("finer bands of corrected expectation:")
for lo,hi in ((0.05,0.1),(0.1,0.15),(0.15,0.2),(0.2,0.25),(0.25,0.3),(0.3,0.4),(0.4,0.5),(0.5,0.7),(0.7,1.0)):
    sub=[r for r in rows if lo<=r[4]<hi]
    print("  [%g,%g): %d triples, expected %.2f, found %d, with a cycle %d"%(lo,hi,len(sub),sum(r[4] for r in sub),sum(r[5] for r in sub),sum(1 for r in sub if r[5])))
print("largest corrected expectations without a cycle below 0.2 (t,a,q,E'):",[(r[0],r[1],r[2],round(r[4],3)) for r in sorted([r for r in rows if r[4]<0.2],key=lambda r:-r[4])[:8]])
import collections
byq=collections.Counter(); 
for r in rows:
    if 0<r[4]<0.2: byq[(r[2]<50, r[1]*1.0/r[0]>0.55)]+=1
print("below 0.2, split by (q<50, a/t>0.55):",dict(byq))
