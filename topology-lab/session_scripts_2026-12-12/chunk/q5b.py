import numpy as np, math
L3=math.log2(3)
def incycle_by(m,q,L):
    # is the orbit of m under x->(3x+q)/2 | x/2 inside a cycle at step L?  (exact)
    for _ in range(L): m=(3*m+q)//2 if m&1 else m//2
    x=m
    for p in range(1,5000):
        x=(3*x+q)//2 if x&1 else x//2
        if x==m: return p
    return 0
for K,L in ((8,298),(10,382),(12,465)):
    N=1<<K
    n=np.repeat(np.arange(1,N,dtype=np.int64),N//2); q=np.tile(np.arange(1,N,2,dtype=np.int64),N-1)
    g=(np.gcd(n,q)==1)&(q%3!=0); n=n[g]; q=q[g]; m=n.copy(); a=np.zeros(len(m),dtype=np.int64); tot=len(m)
    for s in range(1,L+1):
        o=(m&1)==1; m=np.where(o,(3*m+q)>>1,m>>1); a+=o
        al=a*L3>s; m=m[al]; q=q[al]; n=n[al]; a=a[al]
    per={}
    notcyc=0
    for nn,qq in zip(n.tolist(),q.tolist()):
        p=incycle_by(nn,qq,L)
        if p==0: notcyc+=1
        per[p]=per.get(p,0)+1
    print("K=%d: reduced n/q with n,q<2^K, q odd, 3 not dividing q: %d starts; alive at step %d: %d; of these not inside a cycle by then: %d; cycle periods (period: starts): %s; denominators involved: %s"%(K,tot,L,len(n),notcyc,dict(sorted(per.items())),sorted(set(q.tolist()))[:12]))
