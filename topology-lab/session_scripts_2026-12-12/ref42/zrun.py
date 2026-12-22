import numpy as np, math, sys
from core import lift_SK, amin
def taus(K):
    n,y,a0=lift_SK(K); a=a0.copy(); tau=np.zeros(n.size,np.int64); alive=np.ones(n.size,bool); t=K
    idx=np.arange(n.size)
    while idx.size:
        t+=1; yy=y[idx]; o=(yy&1)==1; y[idx]=np.where(o,(3*yy+1)>>1,yy>>1); a[idx]+=o
        d=a[idx]<amin[t]; tau[idx[d]]=t; idx=idx[~d]
        assert y.max()<2**61
    return n,a0,tau
def F(K,a,J):
    cur={a:1}; out=[1]
    for t in range(K+1,K+J+1):
        nxt={}
        for b,c in cur.items():
            for b2 in (b,b+1):
                if b2>=amin[t]: nxt[b2]=nxt.get(b2,0)+c
        cur=nxt; out.append(sum(cur.values()))
    return out
def zseries(K,n,a0,tau,mask,Fs,J):
    aa=a0[mask]; tt=tau[mask]
    cnt=np.bincount(aa)
    zs=[]
    for j in range(1,J):
        m=sum(int(cnt[b])*Fs[b][j] for b in np.nonzero(cnt)[0])/2**j
        if m<30: break
        W=int((tt>K+j).sum()); zs.append((W-m)/math.sqrt(m))
    return np.array(zs)
rng=np.random.default_rng(1)
pool={}
for K in map(int,sys.argv[1:]):
    n,a0,tau=taus(K); J=int(tau.max()-K)+1
    Fs={int(b):F(K,int(b),J) for b in np.unique(a0)}
    rows={}
    rows['full']=zseries(K,n,a0,tau,np.ones(n.size,bool),Fs,J)
    rows['A: n%3!=2']=zseries(K,n,a0,tau,n%3!=2,Fs,J)
    rows['B: n%3==2']=zseries(K,n,a0,tau,n%3==2,Fs,J)
    for s in range(3):
        rows[f'rand2/3 #{s}']=zseries(K,n,a0,tau,rng.random(n.size)<2/3,Fs,J)
    out=[]
    for k,z in rows.items():
        pool.setdefault(k,[]).append(z)
        out.append(f"{k}: all {np.mean(z*z):.2f} /20 {np.mean(z[19::20]**2):.2f} max {np.abs(z).max():.1f}")
    print("K",K," | ".join(out),flush=True)
print("POOLED mean z^2 (every step):"," | ".join(f"{k}: {np.mean(np.concatenate(v)**2):.2f}" for k,v in pool.items()))
