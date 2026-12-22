import numpy as np, sys
from math import log
def amin_table(T):
    # amin[s] = smallest a with 3^a > 2^s
    out=[]
    for s in range(T+1):
        a=0
        while 3**a<=2**s: a+=1
        out.append(a)
    return out
def run(K, js, Ds):
    T=K+max(js)
    am=amin_table(T)
    N=1<<K
    starts=np.arange(N,dtype=object)
    v=starts.copy(); a=np.zeros(N,dtype=np.int64)
    alive=np.ones(N,bool)
    idx=np.arange(N)
    hist=[]  # list of (idx array, values) per step for survivors
    Dmax=max(Ds)
    res={}
    for s in range(1,T+1):
        odd=np.array([int(x)&1 for x in v],bool)
        v=np.where(odd,(3*v+1)//2, v//2)
        a=a+odd
        keep=a>=am[s]
        v=v[keep]; a=a[keep]; idx=idx[keep]
        hist.append((idx.copy(),v.copy()))
        if len(hist)>Dmax+1: hist.pop(0)
        j=s-K
        if j in js:
            cur_idx,cur_v=hist[-1]
            m=len(cur_idx)
            pos={int(i):k for k,i in enumerate(cur_idx)}
            for D in Ds:
                par=list(range(m))
                def f(x):
                    while par[x]!=x:
                        par[x]=par[par[x]]; x=par[x]
                    return x
                def u(x,y):
                    x=f(x);y=f(y)
                    if x!=y: par[x]=y
                for d in range(0,D+1):
                    # value of survivor n at step s-d
                    hidx,hv=hist[-1-d]
                    mp={}
                    for i,val in zip(hidx,hv):
                        i=int(i)
                        if i in pos:
                            mp.setdefault(int(val),[]).append(pos[i])
                    # union within same past value (they share value at step s-d, so current equal too: fine, merge)
                    for k2,val in enumerate(cur_v):
                        L=mp.get(int(val))
                        if L:
                            for q in L: u(k2,q)
                from collections import Counter
                c=Counter(f(x) for x in range(m))
                s1=sum(c.values()); s2=sum(x*x for x in c.values())
                res[(j,D)]=0
                print(K,j,D,m,round(s2/s1,3),"groups/starts",round(len(c)/m,3),flush=True)
    return res
K=int(sys.argv[1]); js=[int(x) for x in sys.argv[2].split(',')]
run(K,js,[0,1,8,16,24])
