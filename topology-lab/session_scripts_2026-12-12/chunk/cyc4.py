import numpy as np
from math import comb
def factor(n):
    f={}; p=2
    while p*p<=n:
        while n%p==0: f[p]=f.get(p,0)+1; n//=p
        p+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def words(t,a):
    w=np.arange(1,1<<t,2,dtype=np.int64)
    pc=np.zeros(len(w),dtype=np.int64); c=np.zeros(len(w),dtype=np.int64)
    for s in range(t):
        e=((w>>s)&1)==1; pc+=e; c=np.where(e,3*c+(1<<s),c)
    return c[pc==a]
print("shape (t,a), M and its factorisation; for each prime power p^k || M: odd-start words with p^k | c, against words/p^k")
for t,a,q in ((18,6,77),(22,10,29),(8,4,5),(22,11,23),(19,10,17),(24,12,35),(14,8,11),(11,3,43),(20,8,41),(23,12,31)):
    M=2**t-3**a; c=words(t,a); f=factor(M)
    out=[]
    for p,k in f.items():
        pk=p**k; out.append("%d^%d: %d vs %.1f"%(p,k,int((c%pk==0).sum()),len(c)/pk))
    tot=int((c%(M//q)==0).sum())
    print((t,a,q),"M=%d"%M,"words",len(c),"|",", ".join(out),"| words with (M/q)|c:",tot,"vs %.2f"%(len(c)*q/M))
