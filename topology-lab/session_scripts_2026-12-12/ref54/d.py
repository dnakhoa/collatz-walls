import numpy as np, math
L3=math.log2(3)
for K in (16,18,20):
    eps=0.05
    n=np.arange(1,2**K,dtype=np.int64)
    v=n.copy(); a=np.zeros_like(n)
    for _ in range(K):
        odd=(v&1)==1
        a+=odd
        v=np.where(odd,(3*v+1)//2,v//2)
    p3=3**a
    print("K",K,"max T^K - 3^a:",int((v-p3).max()),"  #n with T^K>=3^a:",int((v>=p3).sum()))
    # exact bound 3^a + (3/2)^a - 1 check
    ok=all(v[i] < p3[i] + 1.5**a[i] for i in range(0,len(v),97))
    amax=math.floor((0.5+eps)*K)
    good=a<=amax
    rho=(0.5+eps)*L3
    vg=v[good]
    print("  good",int(good.sum()),"bad",int((~good).sum()),"bad bound 2^(H K)=%.0f"%(2**(K*(1-(1-( -(0.55*math.log2(0.55)+0.45*math.log2(0.45))))))),
          "max T^K good / 2^(rho K) = %.3f"%(vg.max()/2**(rho*K)))
    u,c=np.unique(vg,return_counts=True)
    i=c.argmax()
    print("  distinct",len(u),"avg mult %.2f"%(good.sum()/len(u)),"2^((1-rho)K)=%.2f"%(2**((1-rho)*K)),
          "M_K",int(c.max()),"at v=",int(u[i]), " (4/3)^K=%.0f"%((4/3)**K))
    big=u>=2**(0.5*rho*K)
    print("  M over v>=2^(rho K/2):",int(c[big].max()), " median log2 v: %.2f"%np.log2(np.median(vg)), "rhoK=%.2f"%(rho*K))
    # multiplicity profile by dyadic band
    lb=np.floor(np.log2(np.maximum(u,1))).astype(int)
    for b in sorted(set(lb))[::3]:
        m=lb==b
        print("    band 2^%d: values %d, mean mult %.1f, max %d"%(b,m.sum(),c[m].mean(),c[m].max()))
