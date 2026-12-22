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
for K in (22,24,26,28):
    r,y,a=lift(K); t=K; A=[];B=[];P=[];Q=[]; DD=[]; prev=None
    while r.size>=400:
        assert y.max()<(1<<61)
        # non-tight survivors: an even step now and another even step would both be survived? use slack: alive after two even steps
        safe=(a*L3)>t+2
        ys=y[safe]; c=np.bincount((ys&3).astype(np.int64),minlength=4).astype(float)
        if c.sum()>=400:
            A.append((c[3]-c[0])/math.sqrt(c[3]+c[0])); B.append((c[1]-c[2])/math.sqrt(c[1]+c[2]))
            P.append((c[1]+c[3]-c[0]-c[2])/math.sqrt(c.sum()))     # parity now
            Q.append((c[3]+c[2]-c[1]-c[0])/math.sqrt(c.sum()))     # parity next
        # all survivors: plain parity imbalance now
        o=(y&1)==1; DD.append((2*o.sum()-r.size)/math.sqrt(r.size))
        t+=1; y=np.where(o,(3*y+1)>>1,y>>1); a=a+o; keep=(a*L3)>t; r=r[keep]; y=y[keep]; a=a[keep]
    A,B,P,Q,DD=map(np.array,(A,B,P,Q,DD))
    print("K=%d, %d steps (safe survivors, y mod 4): mean (n3-n0)^2/(n3+n0)=%.2f, mean (n1-n2)^2/(n1+n2)=%.2f, corr(parity now, parity next)=%.3f | all survivors, plain parity imbalance: mean z^2=%.2f, autocorr lag1=%.3f lag2=%.3f lag3=%.3f"%(K,len(A),(A*A).mean(),(B*B).mean(),np.corrcoef(P,Q)[0,1],(DD*DD).mean(),np.corrcoef(DD[:-1],DD[1:])[0,1],np.corrcoef(DD[:-2],DD[2:])[0,1],np.corrcoef(DD[:-3],DD[3:])[0,1]))
