import numpy as np, math, sys
L3=math.log2(3)
def tau_max(m,q,label,TM=700):
    # coefficient stopping time of the T-orbit of m/q: first s with 3^a < 2^s
    m=m.copy(); q=q.copy(); a=np.zeros(len(m),dtype=np.int64); n0=len(m)
    idm=m.copy(); idq=q.copy(); hist=[]
    for s in range(1,TM+1):
        o=(m&1)==1
        m=np.where(o,(3*m+q)>>1,m>>1); a+=o
        alive=a*L3>s
        assert m.max()<(1<<61)
        hist.append(int(alive.sum()))
        if not alive.any(): break
        last=(int(idm[alive][0]),int(idq[alive][0]))
        m=m[alive]; q=q[alive]; a=a[alive]; idm=idm[alive]; idq=idq[alive]
    # model: starts * P(walk alive at s); report first s with count 0 and the counts at a few s
    print("%s: starts=%d, last alive at step %d (start %d/%d); alive counts at s=40,80,120,160: %s"%(label,n0,s-1,last[0],last[1],[hist[i-1] if i<=len(hist) else 0 for i in (40,80,120,160)]))
for K in (8,10,12):
    N=1<<K
    n=np.repeat(np.arange(1,N,dtype=np.int64),N//2); q=np.tile(np.arange(1,N,2,dtype=np.int64),N-1)
    g=np.gcd(n,q)==1; tau_max(n[g],q[g],"fractions n/q, n,q<2^%d, q odd, reduced"%K)
    B=1<<(2*K-1)   # comparable number of integer starts
    lo=np.arange(1,B,dtype=np.int64)
    tau_max(lo,np.ones(len(lo),dtype=np.int64),"integers below 2^%d"%(2*K-1))
    n=np.ones(N//2,dtype=np.int64); tau_max(n,np.arange(1,N,2,dtype=np.int64),"unit fractions 1/q, q<2^%d odd"%K)
