import numpy as np, sys
TMAX=int(sys.argv[1])
A=np.array([k for k in range(1,400) if k%2 and k%3],dtype=np.int64)   # 1,5,7,11,...
tot_plain=tot_min=tot_pack=0.0; rowsout=[]
for t in range(3,TMAX+1):
    full=(1<<t)-1
    w=np.arange(1,1<<t,2,dtype=np.int64)
    pc=np.zeros(len(w),dtype=np.int64); c=np.zeros(len(w),dtype=np.int64)
    for s in range(t):
        e=((w>>s)&1)==1; pc+=e; c=np.where(e,3*c+(1<<s),c)
    canon=w.copy(); prim=np.ones(len(w),bool)
    for r in range(1,t):
        rot=((w>>r)|(w<<(t-r)))&full
        canon=np.minimum(canon,rot); prim&=rot!=w
    M=(1<<t)-np.power(3,pc)
    ok=(M>1)&prim; c=c[ok]; M=M[ok]; pc=pc[ok]; canon=canon[ok]
    order=np.lexsort((c,canon)); canon=canon[order]; c=c[order]; M=M[order]; pc=pc[order]
    first=np.ones(len(canon),bool); first[1:]=canon[1:]!=canon[:-1]
    start=np.maximum.accumulate(np.where(first,np.arange(len(canon)),0)); rank=np.arange(len(canon))-start
    bad=c < A[rank]*M                      # i-th smallest odd member below the i-th admissible integer
    gid=np.cumsum(first)-1
    nbad=np.zeros(gid[-1]+1,dtype=np.int64); np.add.at(nbad,gid,bad)
    Mn=M[first]; an=pc[first]; cmin=c[first]
    hit=int(((c%M==0)&first).sum())
    for a in np.unique(an).tolist():
        sel=an==a; Ma=int(Mn[sel][0]); N=int(sel.sum()); N1=int((cmin[sel]>=Ma).sum()); N2=int((nbad[sel]==0).sum())
        tot_plain+=N/Ma; tot_min+=N1/Ma; tot_pack+=N2/Ma
        if N2: rowsout.append((t,a,Ma,N,N1,N2,round(N2/Ma,4)))
    assert hit==0
print("3x+1, shapes with 2^t>3^a, 3<=t<=%d (the trivial cycle has t=2): expected number of cycles under the uniform model: all necklaces %.3f; least odd member >= 1: %.3f; i-th smallest odd member >= i-th integer prime to 6: %.4f; cycles found: 0"%(TMAX,tot_plain,tot_min,tot_pack))
print("shapes with at least one necklace passing the packing condition (t,a,M,necklaces,pass least-member,pass packing,expected):")
for r in rowsout: print("  ",r)
