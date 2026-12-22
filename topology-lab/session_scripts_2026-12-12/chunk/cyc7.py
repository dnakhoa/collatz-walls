import numpy as np, sys
from math import gcd
TMAX=int(sys.argv[1]); QMAX=int(sys.argv[2])
def factor(n):
    f={}; p=2
    while p*p<=n:
        while n%p==0: f[p]=f.get(p,0)+1; n//=p
        p+=1 if p==2 else 2
    if n>1: f[n]=f.get(n,0)+1
    return f
def divisors_phi(M):
    ds=[(1,1)]
    for p,k in factor(M).items():
        ds=[(d*p**e, ph*(1 if e==0 else (p-1)*p**(e-1))) for d,ph in ds for e in range(k+1)]
    return [(d,ph) for d,ph in ds if 1<d<=QMAX and d<M]
rows=[]
for t in range(3,TMAX+1):
    full=(1<<t)-1
    w=np.arange(1,1<<t,2,dtype=np.int64)
    pc=np.zeros(len(w),dtype=np.int64); c=np.zeros(len(w),dtype=np.int64)
    for s in range(t):
        e=((w>>s)&1)==1; pc+=e; c=np.where(e,3*c+(1<<s),c)
    canon=w.copy(); prim=np.ones(len(w),bool)
    for r in range(1,t):
        rot=((w>>r)|(w<<(t-r)))&full
        canon=np.minimum(canon,rot); prim&=rot!=w
    M=(1<<t)-np.power(3,pc)
    ok=(M>1)&prim; c=c[ok]; M=M[ok]; pc=pc[ok]; canon=canon[ok]
    order=np.argsort(canon,kind="stable"); canon=canon[order]; c=c[order]; M=M[order]; pc=pc[order]
    first=np.ones(len(canon),bool); first[1:]=canon[1:]!=canon[:-1]
    idx=np.cumsum(first)-1
    cmin=np.full(idx[-1]+1,np.iinfo(np.int64).max); np.minimum.at(cmin,idx,c)
    Mn=M[first]; an=pc[first]; cn=c[first]; dn=Mn//np.gcd(cn,Mn)
    for a in np.unique(an).tolist():
        sel=an==a; Ma=int(Mn[sel][0]); cm=np.sort(cmin[sel]); d=dn[sel]; N=int(sel.sum())
        dc=dict(zip(*np.unique(d,return_counts=True)))
        for q,ph in divisors_phi(Ma):
            Nq=N-int(np.searchsorted(cm,-(-Ma//q),side="left"))     # necklaces with cmin >= M/q
            rows.append((t,a,q,N*ph/Ma,Nq*ph/Ma,int(dc.get(q,0))))
print("triples (t,a,q), 3<=t<=%d, 1<q<=%d: %d; expected (corrected) %.1f, found %d"%(TMAX,QMAX,len(rows),sum(r[4] for r in rows),sum(r[5] for r in rows)))
for lo,hi in ((1e-12,0.01),(0.01,0.05),(0.05,0.1),(0.1,0.15),(0.15,0.2),(0.2,0.25),(0.25,0.3),(0.3,0.5),(0.5,1),(1,5),(5,1e12)):
    sub=[r for r in rows if lo<=r[4]<hi]
    print("  [%g,%g): %d triples, expected %.2f, found %d, with a cycle %d"%(lo,hi,len(sub),sum(r[4] for r in sub),sum(r[5] for r in sub),sum(1 for r in sub if r[5])))
hits=sorted([r for r in rows if r[5]],key=lambda r:r[4])
print("cycles at the smallest corrected expectations (t,a,q,M/q,E',cycles):",[(r[0],r[1],r[2],(2**r[0]-3**r[1])//r[2],round(r[4],4),r[5]) for r in hits[:10]])
