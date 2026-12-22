import numpy as np, sys, time
K=int(sys.argv[1]); N=1<<K
sig=np.zeros(N,dtype=np.int16)  # total steps of T to reach 1; sig[1]=0
sig[2]=1
B=1<<18; t0=time.time(); maxv=0
lo=3
while lo<N:
    hi=min(N,max(lo*2,lo+1) if lo<B else lo+B)
    n=np.arange(lo,hi,dtype=np.int64); z=n.copy(); steps=np.zeros(len(n),dtype=np.int32)
    idx=np.arange(len(n)); res=np.zeros(len(n),dtype=np.int32)
    while len(idx):
        odd=z&1
        z=np.where(odd==1,(3*z+1)>>1,z>>1); steps+=1
        maxv=max(maxv,int(z.max()))
        done=z<lo
        if done.any():
            res[idx[done]]=steps[done]+sig[z[done]]
            keep=~done; idx=idx[keep]; z=z[keep]; steps=steps[keep]
    sig[lo:hi]=res; lo=hi
print("time",round(time.time()-t0,1),"max value bits",maxv.bit_length())
s=sig[2:].astype(np.int64)
h=np.bincount(s); R=len(s)-np.cumsum(h)   # R[t] = #{n: sig>t}
for name,ex in (("0.915",0.915),("0.84",0.84),("0.5",0.5)):
    thr=2**(ex*K); t=int(np.argmax(R<thr)); print(name,"first t with R_t<2^(e K):",t,round(t/K,2), "R_{t-1}",R[t-1],"thr",round(thr))
print("all at 1 by", int(s.max()))
