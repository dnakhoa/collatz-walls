import numpy as np, math
from fractions import Fraction
L3=math.log2(3)
SB=[0];cur={0:1}
for t in range(1,700):
    nxt={}
    for a,c in cur.items():
        for a2 in (a,a+1):
            if 3**a2>2**t: nxt[a2]=nxt.get(a2,0)+c
    cur=nxt;SB.append(sum(cur.values()))
def model(K,L): return SB[L]*2.0**(K-L)
KM=24
n=np.arange(0,1<<KM,dtype=np.int64); y=n.copy(); a=np.zeros_like(n); tau=np.zeros_like(n); alive=np.ones(n.size,bool); t=0
while alive.any():
    t+=1
    assert y[alive].max()< (1<<61)
    o=(y&1)==1
    y=np.where(alive, np.where(o,(3*y+1)>>1,y>>1), y)
    a=a+(o&alive)
    die=alive & ~((a*L3)>t)
    tau[die]=t; alive&=~die
print("tau(0)=",tau[0])
for K in range(1,KM+1):
    tk=tau[:1<<K]; last=int(tk.max())   # alive at step last-1
    Lalive=last-1
    R=0;arg=None
    for L in range(K,Lalive+1):
        W=int((tk>L).sum()); r=W/model(K,L)
        if r>R: R,arg=r,L-K
    Lstar=next(L for L in range(K,700) if model(K,L)<1)
    m=model(K,Lalive)
    print(K,"R=%.2f j=%s last_alive_step=%d L*=%d model_at_last=%.4f K^-2=%.4f margin=%.1f"%(R,arg,Lalive,Lstar,m,K**-2,m*K*K))
