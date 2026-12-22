import numpy as np, sys
def tab(J,ms):
    n=np.arange(1<<J,dtype=np.int64); y=n.copy(); k=np.zeros_like(n)
    for _ in range(J):
        o=y&1; k+=o; y=np.where(o==1,(3*y+1)//2,y//2)
    out={}
    for m in ms:
        M=1<<m; X=y%M; Z=np.array([pow(3,int(i),M) for i in range(J+1)])[k]
        H=np.bincount(X*M+Z,minlength=M*M).reshape(M,M)  # joint counts
        xs,zs=np.nonzero(H); c=H[xs,zs]
        worst=0
        for h in range(M):
            r=np.bincount((xs+zs*h)%M,weights=c,minlength=M)/len(n)
            worst=max(worst,0.5*np.abs(r-1/M).sum())
        # also 2*3^k h variant (2^(J+1) bookkeeping): h mod 2^(m-1)
        w2=0
        for h in range(M//2):
            r=np.bincount((xs+2*zs*h)%M,weights=c,minlength=M)/len(n)
            w2=max(w2,0.5*np.abs(r-1/M).sum())
        out[m]=(round(worst,5),round(w2,5))
    return out
for J in [8,12,16,20,24]:
    print(J,tab(J,[4,8])); sys.stdout.flush()
