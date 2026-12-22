import numpy as np, sys
from core import lift_SK, amin
for K in (20,24,28) if len(sys.argv)<2 else map(int,sys.argv[1:]):
    n,y,a=lift_SK(K); P=n.size; I=125
    Y=np.full((I+5,P),-1,np.int64); alive=np.ones(P,bool)
    Y[0]=y
    for s in range(1,I+5):
        o=(y&1)==1; y=np.where(o,(3*y+1)>>1,y>>1); a=a+o; alive&=a>=amin[K+s]
        Y[s]=np.where(alive,y,-1)
    # T(n) index for lemma pairs: start n alive is n' of m=T(n) if T(n)<2^K and m alive
    Tn=(3*n+1)//2; pos=np.searchsorted(n,Tn); pos[pos>=P]=P-1; has=n[pos]==Tn
    res={d:[] for d in (1,2,3,4)}; lem=[]
    for i in range(0,I+1,10):
        cur=Y[i]; A=cur[cur>=0]
        for d in (1,2,3,4):
            B=Y[i+d]; mB=B>=0
            hit=np.isin(B[mB],A)
            res[d].append(hit.mean())
            if d==1:
                # lemma: start x alive at i+1 with T(x) a start alive at i
                idx=np.nonzero(mB)[0]
                lp=has[idx]&(Y[i][pos[idx]]>=0)
                lem.append((lp.mean(), (hit&~lp).mean()))
    print("K",K," ".join("d=%d: %.3f-%.3f"%(d,min(v),max(v)) for d,v in res.items()),
          "| lag1 lemma-pair share %.3f-%.3f, other merges %.3f-%.3f"%(min(x for x,_ in lem),max(x for x,_ in lem),min(x for _,x in lem),max(x for _,x in lem)))
