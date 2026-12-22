import numpy as np, math
L3=math.log2(3)
def lift(kmax):
    r=np.array([1],dtype=np.int64); y=np.array([2],dtype=np.int64); a=np.array([1],dtype=np.int64)
    for K in range(1,kmax):
        p3=3**a; out=[]
        for yy,rr in ((y,r),(y+p3,r+(1<<K))):
            o=(yy&1)==1; y1=np.where(o,(3*yy+1)>>1,yy>>1); a1=a+o; keep=(a1*L3)>K+1
            out.append((rr[keep],y1[keep],a1[keep]))
        r=np.concatenate([out[0][0],out[1][0]]); y=np.concatenate([out[0][1],out[1][1]]); a=np.concatenate([out[0][2],out[1][2]])
    return r,y,a
DMAX=24
for K in (20,24,26):
    r,y,a=lift(K); t=K; hist=[y.copy()]      # hist[-1-d] = values d steps ago, aligned with current survivors
    out=[]
    for j in range(0,121):
        if j in (24,60,90,120) and r.size>=300:
            n=r.size; row=[]
            for D in (0,1,2,4,8,16,24):
                parent=np.arange(n)
                def find(x):
                    while parent[x]!=x:
                        parent[x]=parent[parent[x]]; x=parent[x]
                    return x
                # union survivors with equal current value, and survivor i with survivor k when y_i(now) == y_k(now-d)
                order=np.argsort(y,kind="stable"); ys=y[order]
                for d in range(0,D+1):
                    past=hist[-1-d]
                    pos=np.searchsorted(ys,past); pos[pos>=n]=n-1
                    hit=np.nonzero(ys[pos]==past)[0]
                    for k in hit:
                        i=order[pos[k]]
                        if i!=k:
                            ra,rb=find(i),find(k)
                            if ra!=rb: parent[rb]=ra
                roots=np.array([find(x) for x in range(n)]); sz=np.bincount(roots,minlength=n).astype(float); sz=sz[sz>0]
                row.append((D,round(float((sz*sz).sum()/n),2),int(sz.max())))
            out.append((j,n,row))
        assert y.max()<(1<<61)
        o=(y&1)==1; y=np.where(o,(3*y+1)>>1,y>>1); a=a+o; t+=1; keep=(a*L3)>t
        r=r[keep]; y=y[keep]; a=a[keep]; hist=[h[keep] for h in hist[-DMAX:]]+[y.copy()]
    print("K=%d  (j, survivors, [(max offset D, mean group size seen by a survivor, largest group)])"%K)
    for o_ in out: print("   ",o_)
