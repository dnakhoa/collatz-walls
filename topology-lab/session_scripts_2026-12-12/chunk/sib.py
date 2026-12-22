import numpy as np
def cyc(mul,add,start):
    c=[start]; v=start
    while True:
        v=(mul*v+add)>>1 if v&1 else v>>1
        if v==start: return c
        c.append(v)
C3m=sorted(set(cyc(3,-1,1)+cyc(3,-1,5)+cyc(3,-1,17)))
C5=sorted(set(cyc(5,1,1)+cyc(5,1,13)+cyc(5,1,17)))
print("3x-1 targets:",C3m); print("5x+1 targets:",C5)
def run(mul,add,targets,Ks,TM):
    tg=np.array(targets,dtype=np.int64)
    for K in Ks:
        N=1<<K; y=np.arange(2,N,dtype=np.int64); y=y[~np.isin(y,tg)]; t=0; th={}; lost=0
        while y.size and t<TM:
            t+=1; o=(y&1)==1; y=np.where(o,(mul*y+add)>>1,y>>1)
            big=y>(1<<58)
            if big.any(): lost+=int(big.sum()); y=y[~big]      # left the 58-bit range: kept in the count as "not arrived"
            y=y[~np.isin(y,tg)]
            r=y.size+lost
            for g in (0.915,0.84):
                if g not in th and r<N**g: th[g]=t
        print("  K=%d: not yet on a target cycle falls below 2^(0.915K) at t/K=%s, below 2^(0.84K) at t/K=%s; all arrived by t/K=%s; left the 58-bit range: %d (%.3f of all)"%(K,("%.2f"%(th[0.915]/K)) if 0.915 in th else "never (to t=%d)"%TM,("%.2f"%(th[0.84]/K)) if 0.84 in th else "never",("%.2f"%(t/K)) if not y.size and not lost else "not all (%d left at t=%d)"%(y.size+lost,t),lost,lost/N))
print("3x-1:"); run(3,-1,C3m,(14,16,18,20,22),1200)
print("5x+1:"); run(5,1,C5,(12,14,16),400)
