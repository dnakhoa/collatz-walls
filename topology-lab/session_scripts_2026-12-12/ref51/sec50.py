import numpy as np, sys, math
from math import gcd
TMAX=int(sys.argv[1])
# integers prime to 6
P=[k for k in range(1,400) if k%2 and k%3][:200]
tot=[0.0,0.0,0.0]; rows=[]
for t in range(int(sys.argv[2]) if len(sys.argv)>2 else 3,TMAX+1):
    W=np.arange(1<<t,dtype=np.int64)
    c=np.zeros(1<<t,dtype=object) if t>30 else np.zeros(1<<t,dtype=np.int64)
    for r in range(t):
        b=(W>>r)&1
        c=np.where(b==1,3*c+(1<<r),c)
    pc=np.zeros(1<<t,dtype=np.int64)
    for r in range(t): pc+= (W>>r)&1
    mask=(1<<t)-1
    rots=[W]
    for s in range(1,t):
        rots.append(((W>>s)|(W<<(t-s)))&mask)   # bit r of rot = bit r+s of W
    R=np.stack(rots)
    canon=(R.min(axis=0)==W)
    prim=np.ones(1<<t,dtype=bool)
    for s in range(1,t): prim&=(R[s]!=W)
    sel=canon&prim
    for a in range(1,t):
        M=(1<<t)-3**a
        if M<=0: break
        ws=np.nonzero(sel&(pc==a))[0]
        N=len(ws)
        if N==0: continue
        # odd members: rotations s with bit s set
        Rw=R[:,ws]  # t x N
        bits=((ws[None,:]>>np.arange(t)[:,None])&1)==1
        vals=np.where(bits,c[Rw],np.iinfo(np.int64).max)
        vals.sort(axis=0)
        vals=vals[:a]  # a x N smallest odd members' numerators
        p1=(vals[0]>=M)
        thr=np.array([P[i]*M for i in range(a)],dtype=np.int64)[:,None]
        p3=(vals>=thr).all(axis=0)
        n1=int(p1.sum()); n3=int(p3.sum())
        tot[0]+=N/M; tot[1]+=n1/M; tot[2]+=n3/M
        if n3>0: rows.append((t,a,M,N,n3,n3/M,2**t/3**a))
    print(t,[round(x,4) for x in tot],flush=True)
for r in rows: print(r)
