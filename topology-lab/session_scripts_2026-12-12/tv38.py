import numpy as np, math
for J in [12,16,20,22]:
    n=np.arange(2**J,dtype=np.int64); y=n.copy(); k=np.zeros_like(n)
    for t in range(J):
        o=y&1; k+=o; y=np.where(o==1,(3*y+1)//2,y//2)
    assert (y<3**k).all()
    out=[]
    for m in [4,8,10,12,14,16]:
        if m> J: continue
        rnd=0.5*math.sqrt(2/math.pi)*math.sqrt(2**m/2**J)
        res=[]
        for h in [0,1,12345,2**m-1]:
            r=(y+(3**k%2**m)*h)%2**m
            c=np.bincount(r,minlength=2**m)/2**J
            tv=0.5*np.abs(c-2**-m).sum()
            # joint with k
            jk=np.bincount(k*2**m+r,minlength=(J+1)*2**m).reshape(J+1,2**m)/2**J
            pk=jk.sum(1,keepdims=True)
            tvj=0.5*np.abs(jk-pk*2**-m).sum()
            res.append((tv,tvj))
        out.append(f"m={m}: TV(h=0,1,12345,2^m-1)="+",".join(f"{a:.4g}" for a,b in res)+f" jointk(h=0)={res[0][1]:.4g} randomiid~{rnd:.3g}")
    print("J=",J); print("\n".join(out))
