import numpy as np, math
for K in (14,16,18,20,22,24):
    N=1<<K; y=np.arange(2,N,dtype=np.int64); R=[]
    t=0; tg={}
    while y.size:
        assert y.max()<(1<<61)
        t+=1; o=(y&1)==1; y=np.where(o,(3*y+1)>>1,y>>1); y=y[y!=1]
        r=y.size
        for g in (0.915,0.84,0.5):
            if g not in tg and r<N**g: tg[g]=t
    print("K=%d: every start below 2^K has reached 1 by t=%d (%.2f K); count of starts not yet at 1 falls below 2^(0.915K) at t=%d (%.2f K), below 2^(0.84K) at t=%d (%.2f K), below 2^(K/2) at t=%d (%.2f K)"%(K,t,t/K,tg[0.915],tg[0.915]/K,tg[0.84],tg[0.84]/K,tg[0.5],tg[0.5]/K))
