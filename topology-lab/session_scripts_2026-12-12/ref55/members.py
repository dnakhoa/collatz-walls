import numpy as np, math, json, sys
from model import *
# E-weighted distribution of member sizes / d for passing words, by band
def run(ds,T,W,seed,bands):
    rng=np.random.default_rng(seed)
    acc={b:[] for b in bands}
    for d in ds:
        ph=phi(d)
        for (t,a) in shapes(d,T):
            b=[bb for bb in bands if bb[0]<=t<=bb[1]]
            if not b: continue
            b=b[0]
            M=2**t-3**a; base=math.comb(t,a)*ph/(t*M)
            keys=rng.random((W,t)); idx=np.argsort(keys,axis=1)[:,:a]
            s=np.zeros((W,t),dtype=bool); np.put_along_axis(s,idx,True,axis=1)
            pos=np.sort(idx,axis=1).astype(float); i=np.arange(a)
            lnM=t*LN2+math.log1p(-math.exp(a*LN3-t*LN2))
            x=np.exp((a-1-i)[None,:]*LN3+pos*LN2-lnM).sum(axis=1)
            xs=np.empty((W,t))
            for k in range(t):
                xs[:,k]=x; x=np.where(s[:,k],(3*x+1)/2,x/2)
            oddm=np.where(s,xs,np.nan)  # members/d
            least=np.nanmin(oddm,axis=1); med=np.nanmedian(oddm,axis=1)
            for l,m in zip(least,med): acc[b].append((base/W,l,m))
    for b in bands:
        A=np.array(acc[b]); w=A[:,0]
        def wq(v,q):
            o=np.argsort(v); c=np.cumsum(w[o])/w.sum(); return v[o][np.searchsorted(c,q)]
        print(b,"least/d q25,50,75:",[round(wq(A[:,1],q),1) for q in (.25,.5,.75)],"median member/d q50:",round(wq(A[:,2],.5),1), "share least>30d %.3f"%(w[A[:,1]>30].sum()/w.sum()))
ds=[int(x) for x in sys.argv[1].split(',')] if ',' in sys.argv[1] else [d for d in range(int(sys.argv[1]),int(sys.argv[2])) if d%2 and d%3]
run(ds,int(sys.argv[3]),100,5,[(1,24),(25,60),(61,150),(151,300),(301,450)])
