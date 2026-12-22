import numpy as np, sys
from math import comb, gcd
QMAX=500
def phi(n): return sum(1 for k in range(1,n+1) if gcd(k,n)==1)
def necklaces_primitive(t,a):
    # number of primitive binary necklaces of length t with a ones (Moebius)
    def mu(n):
        r=1; p=2
        while p*p<=n:
            if n%p==0:
                n//=p
                if n%p==0: return 0
                r=-r
            p+=1
        return -r if n>1 else r
    g=gcd(t,a) if a else t
    return sum(mu(d)*comb(t//d,a//d) for d in range(1,g+1) if g%d==0)//t
rows=[]
for t in range(3,int(sys.argv[1])+1):
    found={}
    CH=1<<22
    for lo in range(0,1<<t,CH):
        w=np.arange(lo,min(lo+CH,1<<t),dtype=np.int64)
        pc=np.zeros(len(w),dtype=np.int64); c=np.zeros(len(w),dtype=np.int64)
        for s in range(t):
            e=((w>>s)&1)==1; pc+=e; c=np.where(e,3*c+(1<<s),c)
        M=(1<<t)-3**pc.astype(object) if False else (1<<t)-np.power(3,pc)
        ok=(M>0)&(pc>0); w=w[ok]; c=c[ok]; M=M[ok]; pc=pc[ok]
        d=M//np.gcd(c,M); sel=(d<=QMAX)&(d<M)&(d>1)
        for dd,ww,aa in zip(d[sel].tolist(),w[sel].tolist(),pc[sel].tolist()):
            if all(((ww>>r)|(ww<<(t-r)))&((1<<t)-1)!=ww for r in range(1,t) if t%r==0):
                found[(aa,dd)]=found.get((aa,dd),0)+1
    for a in range(1,t):
        M=2**t-3**a
        if M<=1: continue
        N=necklaces_primitive(t,a)
        for q in range(2,QMAX+1):
            if M%q==0 and q<M:
                rows.append((t,a,q,N*phi(q)/M,found.get((a,q),0)//t))
E=sum(r[3] for r in rows); O=sum(r[4] for r in rows)
print("shapes (t,a) with 2^t>3^a, 3<=t<=%s, denominators 1<q<=%d, q|M, q<M: %d triples; expected %.1f, found %d"%(sys.argv[1],QMAX,len(rows),E,O))
for lo,hi in ((0,0.05),(0.05,0.2),(0.2,1),(1,5),(5,1e9)):
    sub=[r for r in rows if lo<=r[3]<hi]
    print("  expected in [%g,%g): %d triples, expected total %.2f, found %d, triples with a cycle %d"%(lo,hi,len(sub),sum(r[3] for r in sub),sum(r[4] for r in sub),sum(1 for r in sub if r[4])))
hit=sorted([r for r in rows if r[4]],key=lambda r:r[3])[:6]
print("  cycles at the smallest expectations (t,a,q,E,found):",[(r[0],r[1],r[2],round(r[3],4),r[4]) for r in hit])
