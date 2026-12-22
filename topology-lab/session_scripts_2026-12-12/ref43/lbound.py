import numpy as np, math
from common import Lof
Kmax=420; Lmax=41*Kmax+50
lg3=math.log2(3)
# amin exact via ints is slow at 17000; use float with check margin
v=np.zeros(Lmax+2); v[0]=1.0; scale=0.0  # counts indexed by a
Ks=list(range(68,Kmax+1)); need={2*K:None for K in Ks}
pending=sorted(need)
logS={}
for L in range(1,Lmax+1):
    nv=np.zeros_like(v); nv[:]=v; nv[1:]+=v[:-1]   # nv[a]=v[a]+v[a-1]
    amin=math.floor(L/lg3)+1  # smallest a with a*lg3>L
    nv[:amin]=0
    s=nv.sum(); nv/=s; scale+=math.log2(s); v=nv
    # logS = scale
    for KK in list(pending):
        if L>=KK and KK+2*math.log2(KK)+scale < L:
            need[KK]=L; pending.remove(KK)
    if not pending: break
bad=[(K,need[2*K],41*K) for K in Ks if need[2*K]>41*K]
print('violations of L(2K)<=41K for 68<=K<=%d:'%Kmax, bad[:10], len(bad))
for K in [68,69,100,150,200,300,370,400]:
    b=(2*K+2*math.log2(2*K))/0.05004447+1
    print(K,'L(2K)',need[2*K],'41K',41*K,'paper bound',round(b,1))
print('check exact small:',Lof(24),Lof(136) if False else '')
