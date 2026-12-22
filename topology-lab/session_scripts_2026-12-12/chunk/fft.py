import numpy as np, sys, math
for L in (16,20,22):
    N=1<<L
    n=np.arange(N,dtype=np.int64); m=n.copy(); a=np.zeros(N,dtype=np.int64); alive=np.ones(N,bool)
    thr=[int(math.floor(s*math.log(2)/math.log(3)))+1 for s in range(L+1)]   # need a_s >= thr[s] i.e. 3^a > 2^s
    for s in range(1,L+1):
        odd=(m&1)==1; m=np.where(odd,(3*m+1)>>1,m>>1); a+=odd
        alive&=a>=thr[s]
    S=alive.astype(np.float64); cnt=int(S.sum())
    F=np.abs(np.fft.rfft(S))/cnt
    k=np.arange(len(F)); 
    out=[]
    for j in range(0,L):                                   # frequencies k with v2(k)=j: denominator 2^(L-j)
        idx=np.arange(1<<j,len(F),1<<(j+1))
        if len(idx)==0: continue
        out.append((L-j,float(F[idx].max()),float(np.sqrt((F[idx]**2).mean()))))
    print("L=%d: survivors %d (2^%.2f of 2^%d); l1 sum of |hat| over nonzero freq = %.1f"%(L,cnt,math.log2(cnt),L,2*F[1:].sum()))
    print("   denominator 2^e: max |coefficient| / mass (rms)")
    print("   "+"  ".join("e=%d: %.3f (%.4f)"%o for o in out if o[0] in (1,2,3,4,6,8,10,12,14,16,18,20,22)))
