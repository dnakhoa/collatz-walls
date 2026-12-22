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
def SLs(n):
    S=[1]; cur={0:1}
    for t in range(1,n+1):
        nxt={}
        for a,c in cur.items():
            for a2 in (a,a+1):
                if 3**a2>2**t: nxt[a2]=nxt.get(a2,0)+c
        cur=nxt; S.append(sum(cur.values()))
    return S
S=SLs(400)
for K in (20,22,24,26,28):
    r,y,a=lift(K); t=K
    # head = start n whose leader T(n) is NOT a start below 2^K  (every survivor is odd; T(n)=(3n+1)/2)
    lead=(3*r+1)>>1; head=lead>=(1<<K)
    rows=[]; zs=[]; zh=[]
    W0=r.size; H0=int(head.sum())
    for j in range(1,400):
        assert y.max()<(1<<61)
        o=(y&1)==1; y=np.where(o,(3*y+1)>>1,y>>1); a=a+o; t+=1; keep=(a*L3)>t; r=r[keep]; y=y[keep]; a=a[keep]; head=head[keep]
        m=S[K+j]/2.0**j
        if m<40: break
        mh=m*H0/W0                       # heads' model: same survival law, scaled by the head share at step K
        if j%10==0:
            zs.append((r.size-m)/math.sqrt(m)); zh.append((int(head.sum())-mh)/math.sqrt(mh))
    zs=np.array(zs); zh=np.array(zh)
    print("K=%d: head share at step K = %.3f | sampled every 10 steps (%d samples): all starts mean z^2=%.2f, max|z|=%.2f ; heads only mean z^2=%.2f, max|z|=%.2f, mean z=%.2f"%(K,H0/W0,len(zs),(zs*zs).mean(),abs(zs).max(),(zh*zh).mean(),abs(zh).max(),zh.mean()))
