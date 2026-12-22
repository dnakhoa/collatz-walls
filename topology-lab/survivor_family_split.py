"""Split W(K, j) by the first 12 steps (226 families) and compare each family with its own
exact model count (OPEN_BARRIER.md, Section 39, item 41).

    python3 capped_run.py 6 500 python3 survivor_family_split.py 32

10 s at K = 32, 30 s at K = 34.
"""
import numpy as np, math, sys
L3=math.log2(3)
K=int(sys.argv[1]); BASE=12; JS=[20,60,100,110,120,124,130,140,160,200,240]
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
TM=K+max(JS)
def cont(a_start):
    cur={a_start:1}; out={}
    for t in range(BASE+1,TM+1):
        nxt={}
        for a,c in cur.items():
            for a2 in (a,a+1):
                if 3**a2>2**t: nxt[a2]=nxt.get(a2,0)+c
        cur=nxt; out[t]=sum(cur.values())
    return out
C={int(a):cont(int(a)) for a in set(a0.tolist())}
W=np.zeros((r0.size,len(JS)))
for i in range(r0.size):
    r,y,a=lift_from(r0[i:i+1],y0[i:i+1],a0[i:i+1],BASE,K); t=K; a=a.astype(np.int64)
    deaths=[]
    for q,j in enumerate(JS):
        while t<K+j and r.size:
            bigm=y>(1<<59)
            if bigm.any():
                for qq in np.nonzero(bigm)[0]:
                    v=int(y[qq]); aa=int(a[qq]); tt=t
                    while 3**aa>2**tt:
                        tt+=1
                        if v&1: v=(3*v+1)>>1; aa+=1
                        else: v>>=1
                    deaths.append(tt)
                r=r[~bigm]; y=y[~bigm]; a=a[~bigm]
                if not r.size: break
            t+=1; o=(y&1)==1; y=np.where(o,(3*y+1)>>1,y>>1); a=a+o; keep=(a*L3)>t; r=r[keep]; y=y[keep]; a=a[keep]
        W[i,q]=r.size+sum(1 for d in deaths if d>K+j)
print("K",K,"families",r0.size,"(by odd count:",sorted({int(x):int((a0==x).sum()) for x in set(a0.tolist())}.items()),")")
for q,j in enumerate(JS):
    m=np.array([C[int(a)][K+j]/2.0**j for a in a0])
    ok=m>=5
    if ok.sum()<20 : continue
    z=(W[ok,q]-m[ok])/np.sqrt(m[ok]); tot=(W[:,q].sum()-m.sum())/math.sqrt(m.sum())
    # by odd count of prefix
    by=[(int(x),round(float((W[a0==x,q].sum()-m[a0==x].sum())/math.sqrt(m[a0==x].sum())),2)) for x in sorted(set(a0.tolist())) if m[a0==x].sum()>=30]
    print("j=%3d total m=%9.0f z_total=%6.2f | families used %d: mean z=%6.3f, mean z^2=%5.2f, max|z|=%4.2f | z by prefix odd count: %s"%(j,m.sum(),tot,ok.sum(),z.mean(),(z*z).mean(),abs(z).max(),by))
