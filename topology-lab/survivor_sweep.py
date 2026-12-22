"""Exhaustive test of X' (OPEN_BARRIER.md, Section 39, item 38) at K bits.

Follows every residue of S_K (starts below 2^K alive at step K) until it drops, in
independent chunks (one per element of S_12) so memory stays small. Prints the largest
ratio of the survivor count to the model over all steps, the last survivor, the model
threshold L*(K), the X' limit and the margin.

    python3 capped_run.py 6 3000 python3 survivor_sweep.py 34

About 30 s at K = 34, doubling per extra bit.
"""
import numpy as np, math, sys, time
L3=math.log2(3)
K=int(sys.argv[1]); BASE=12
LMAX=1000; S=[1]; cur={0:1}
for t in range(1,LMAX+1):
    nxt={}
    for a,c in cur.items():
        for a2 in (a,a+1):
            if 3**a2>2**t: nxt[a2]=nxt.get(a2,0)+c
    cur=nxt; S.append(sum(cur.values()))
def lift_from(r,y,a,k0,k1):
    for k in range(k0,k1):
        p3=np.power(3,a.astype(np.int64)); outs=[]
        for big in (0,1):
            yy=y+p3 if big else y
            o=(yy&1)==1; y1=np.where(o,(3*yy+1)>>1,yy>>1); a1=(a+o).astype(np.int16); keep=(a1*L3)>k+1
            outs.append(((r[keep]+(1<<k)) if big else r[keep],y1[keep],a1[keep]))
        r=np.concatenate([outs[0][0],outs[1][0]]); y=np.concatenate([outs[0][1],outs[1][1]]); a=np.concatenate([outs[0][2],outs[1][2]])
    return r,y,a
r0,y0,a0=lift_from(np.array([1],dtype=np.int64),np.array([2],dtype=np.int64),np.array([1],dtype=np.int16),1,BASE)
assert r0.size==S[BASE]
hist=np.zeros(LMAX+2,dtype=np.int64)   # hist[t] = number of starts dying exactly at step t
total=0; top=[]; t0=time.time()
for i in range(r0.size):
    r,y,a=lift_from(r0[i:i+1],y0[i:i+1],a0[i:i+1],BASE,K); total+=r.size; t=K
    while r.size:
        bigm=y>(1<<59)
        if bigm.any():
            for q in np.nonzero(bigm)[0]:
                v=int(y[q]); aa=int(a[q]); tt=t
                while 3**aa>2**tt:
                    tt+=1
                    if v&1: v=(3*v+1)>>1; aa+=1
                    else: v>>=1
                hist[tt]+=1; top.append((tt,int(r[q])))
            r=r[~bigm]; y=y[~bigm]; a=a[~bigm]
            if not r.size: break
        t+=1
        o=(y&1)==1; y=np.where(o,(3*y+1)>>1,y>>1); a=a+o
        keep=(a*L3)>t
        nd=r.size-int(keep.sum())
        if nd:
            hist[t]+=nd
            if t>K+250: top.extend((t,int(x)) for x in r[~keep])
        r=r[keep]; y=y[keep]; a=a[keep]
assert total==S[K], (total,S[K])
alive=total-np.cumsum(hist)            # alive[t] = number alive after step t  (for t>=K)
best=(0,0,0)
for t in range(K,LMAX):
    if alive[t]>0:
        R=alive[t]*2.0**(t-K)/S[t]
        if R>best[0]: best=(R,t-K,int(alive[t]))
zrows=[]; zmax=(0.0,0,0.0)
for t in range(K,LMAX):
    m=S[t]/2.0**(t-K)
    if m>=30:
        z=(alive[t]-m)/math.sqrt(m)
        if abs(z)>abs(zmax[0]): zmax=(z,t-K,m)
        if (t-K)%20==0: zrows.append((t-K,round(m),round(z,2)))
print("standardised gap z=(W-m)/sqrt(m), steps with m>=30: largest |z| = %.2f at j=%d (m=%.0f); every 20 steps:"%zmax, zrows)
top.sort(reverse=True); last=top[0]
Ls=next(L for L in range(K,LMAX) if S[L]<2**(L-K)); Lx=next(L for L in range(K,LMAX) if S[L]*K*K<2**(L-K))
mc=S[last[0]-1]/2.0**(last[0]-1-K)
print("K",K,"|S_K|",S[K],"sup_j R = %.3f at j=%d (W=%d)"%best,"; last survivor",last[1],"drops at step",last[0],"; L*",Ls,"; X' limit",Lx,"; model count while alive %.3g, margin %.0f"%(mc,mc*K*K),"; next longest:",top[1:4],"; %.0f s"%(time.time()-t0))
