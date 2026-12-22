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
for K in (20,24,28):
    r,y,a=lift(K); t=K; V=[]; n=[]
    for i in range(0,130):
        V.append(np.unique(y)); n.append(r.size)
        o=(y&1)==1; y=np.where(o,(3*y+1)>>1,y>>1); a=a+o; t+=1; keep=(a*L3)>t; r=r[keep]; y=y[keep]; a=a[keep]
        if r.size<300: break
    rows=[]
    for i in (0,30,60,90,120):
        if i+4>=len(V): break
        rows.append((i,n[i],[round(np.intersect1d(V[i],V[i+d],assume_unique=True).size/V[i+d].size,3) for d in (1,2,3,4)]))
    # predecessors: fraction of survivors at step K whose start n has (2n-1)/3 an integer that is also in S_K
    r0,_,_=lift(K); s=set(r0.tolist()); q=[x for x in r0.tolist() if (2*x-1)%3==0]; hit=sum(1 for x in q if (2*x-1)//3 in s)
    print("K=%d: (step i, survivors, share of values at step i+d already present at step i, d=1..4):"%K, rows, "| starts n in S_K with (2n-1)/3 also in S_K: %d of %d (%.3f of S_K)"%(hit,len(q),hit/len(r0)))
