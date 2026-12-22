import numpy as np, math
from fractions import Fraction
L3=math.log2(3)
def alive(a,t): return 3**a>2**t
def survivors(K):
    r=np.array([1],dtype=np.int64); y=np.array([2],dtype=np.int64); a=np.array([1],dtype=np.int64)
    for k in range(1,K):
        p3=3**a; outs=[]
        for big in (0,1):
            yy=y+p3 if big else y
            o=(yy&1)==1; y1=np.where(o,(3*yy+1)>>1,yy>>1); a1=a+o; keep=(a1*L3)>k+1
            outs.append(((r[keep]+(1<<k)) if big else r[keep],y1[keep],a1[keep]))
        r=np.concatenate([outs[0][0],outs[1][0]]); y=np.concatenate([outs[0][1],outs[1][1]]); a=np.concatenate([outs[0][2],outs[1][2]])
    return r,y,a
def test(K,j):
    Lp=K+j
    # N[L][a] = number of ballot continuations from alive state (L,a) to horizon Lp (integers)
    N={Lp:{a:1 for a in range(Lp+1) if alive(a,Lp)}}
    for L in range(Lp-1,K-1,-1):
        N[L]={a:N[L+1].get(a,0)+N[L+1].get(a+1,0) for a in range(L+1) if alive(a,L)}
    r,y,a=survivors(K)
    S_Lp=sum(N[K].get(int(x),0) for x in a)       # = |S_{K+j}|
    total=Fraction(0); t=K; maxterm=Fraction(0)
    for i in range(j):
        o=(y&1)==1
        # imbalance per odd-count class, weight = phi(odd child) - phi(even child), phi_L(a)=N[L][a]/2^(Lp-L)
        for av in np.unique(a):
            m=a==av; D=Fraction(int(o[m].sum())-int((~o[m]).sum()),2)
            dphi=Fraction(N[t+1].get(int(av)+1,0)-N[t+1].get(int(av),0),2**(Lp-t-1))
            total+=D*dphi; maxterm=max(maxterm,abs(D*dphi))
        t+=1; y=np.where(o,(3*y+1)>>1,y>>1); a=a+o; keep=(a*L3)>t; r=r[keep]; y=y[keep]; a=a[keep]
    W=r.size; lhs=Fraction(W)-Fraction(S_Lp,2**j)
    return W, float(Fraction(S_Lp,2**j)), lhs==total, float(maxterm)
for K,j in ((12,8),(16,20),(20,40),(22,90),(24,30)):
    print("K",K,"j",j,"-> W, model, identity exact?, largest single term:",test(K,j))
