import numpy as np, math, sys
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
def run(K,j):
    L=K+j
    # cont[t][a] = number of alive continuations from state (t,a) (alive at t) to length L
    cont=[None]*(L+2); cont[L]={}
    get=lambda t,a: (cont[t].setdefault(a, None))
    import functools
    @functools.lru_cache(None)
    def N(t,a):
        if 3**a<=2**t and t>0: return 0
        if t==L: return 1
        return N(t+1,a)+N(t+1,a+1)
    sys.setrecursionlimit(100000)
    r,y,a=lift(K); t=K
    SL=N(0,0); m=SL/2**L*2**K
    cs=[]; pv=[]; z2=[]; 
    for i in range(j):
        assert y.max()<(1<<61)
        o=(y&1)==1
        c=0.0; v=0.0
        for av in np.unique(a):
            sel=a==av; cnt=int(sel.sum()); D=(int(o[sel].sum())-(cnt-int(o[sel].sum())))/2
            w=(N(t+1,int(av)+1)-N(t+1,int(av)))/2**(L-t-1)
            c+=D*w; v+=cnt/4*w*w
            if cnt>=50: z2.append((D*D)/(cnt/4))
        cs.append(c); pv.append(v)
        t+=1; y=np.where(o,(3*y+1)>>1,y>>1); a=a+o; keep=(a*L3)>t; r=r[keep]; y=y[keep]; a=a[keep]
    W=r.size; cs=np.array(cs); pv=np.array(pv)
    zc=cs/np.sqrt(pv)
    ac=[round(float(np.corrcoef(zc[:-d],zc[d:])[0,1]),3) for d in (1,2,3,5,10)]
    print("K=%d j=%d: W=%d m=%.1f gap=%.1f sum of step terms=%.1f | fair-coin variance of the sum=%.1f (m=%.1f) | z_total=%.2f | step terms: mean z=%.3f, mean z^2=%.2f, autocorr at lags 1,2,3,5,10=%s | class-level mean z^2=%.2f (%d classes) | sum of squares of step terms=%.1f"%(K,j,W,m,W-m,cs.sum(),pv.sum(),m,(W-m)/math.sqrt(pv.sum()),zc.mean(),(zc*zc).mean(),ac,np.mean(z2),len(z2),(cs*cs).sum()))
    # where does the gap accumulate: partial sums at quarters
    q=[int(j*f) for f in (0.25,0.5,0.75,1.0)]
    print("     partial sums of step terms up to i =",[(x,round(float(cs[:x].sum()),1),"sd %.1f"%math.sqrt(pv[:x].sum())) for x in q])
for K,j in [(26,109),(26,60),(28,182),(28,100),(28,60),(24,179),(22,78)]:
    run(K,j)
