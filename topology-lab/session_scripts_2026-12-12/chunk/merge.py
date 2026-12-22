import numpy as np, sys
def run(K, D, a, b):
    # map: odd -> (a*y+b)/2, even -> y/2
    N=1<<K
    st=np.arange(1,N,dtype=np.int64); y=st.copy()
    vals=[y.copy()]; 
    for j in range(D):
        o=(y&1)==1; y=np.where(o,(a*y+b)>>1,y>>1); vals.append(y.copy())
    V=np.concatenate(vals); S=np.tile(st,D+1)
    order=np.lexsort((S,V)); V=V[order]; S=S[order]
    first=np.ones(len(V),bool); first[1:]=V[1:]!=V[:-1]
    uv=V[first]; us=S[first]                       # min start reaching each value within D steps
    lo=N>>1; n=np.arange(lo,N,dtype=np.int64)
    out=[]
    for Dd in (10,20,30,40,D):
        dropped=np.zeros(len(n),bool); merged=np.zeros(len(n),bool); y=n.copy()
        for i in range(1,Dd+1):
            o=(y&1)==1; y=np.where(o,(a*y+b)>>1,y>>1)
            dropped|=y<n
            idx=np.searchsorted(uv,y); merged|=us[idx]<n
        out.append((Dd,int((~dropped).sum()),int((~merged).sum())))
    return out
K=int(sys.argv[1]); D=int(sys.argv[2])
for name,a,b in (("3x+1",3,1),("3x-1",3,-1)):
    print(name,"K=%d, starts in [2^%d,2^%d): (depth, not dropped below itself, not merged with a smaller start's orbit [partner orbit depth <= %d])"%(K,K-1,K,D), run(K,D,a,b))
