import numpy as np, sys, math
from core import lift_SK, gen_SK, amin, ballot_counts
S=ballot_counts(700)
def run(K,j,subset=None,label=""):
    n,y,a=lift_SK(K)
    if subset is not None:
        msk=subset(n); n,y,a=n[msk],y[msk],a[msk]
    # N_L(a) for L=K..K+j
    T=K+j; N={T:{aa:1 for aa in range(int(amin[T]),T+1)}}
    for L in range(T-1,K-1,-1):
        N[L]={aa:N[L+1].get(aa,0)+N[L+1].get(aa+1,0) for aa in range(int(amin[L]),L+1)}
    M0=sum(N[K][int(x)] for x in a)          # 2^j * model count for this set
    C=[];V=[]
    for i in range(j):
        L=K+i
        o=(y&1)==1
        amax=int(a.max())+2
        npos=np.bincount(a[o],minlength=amax); nneg=np.bincount(a[~o],minlength=amax)
        Ci=0; Vi=0.0
        for aa in np.nonzero(npos+nneg)[0]:
            aa=int(aa); dN=N[L+1].get(aa+1,0)-N[L+1].get(aa,0)
            Ci+=(int(npos[aa])-int(nneg[aa]))*dN*2**i
            Vi+=float(npos[aa]+nneg[aa])*(float(dN)*2.0**i)**2
        C.append(Ci); V.append(Vi)
        y=np.where(o,(3*y+1)>>1,y>>1); a=a+o
        keep=a>=amin[L+1]; y,a,n=y[keep],a[keep],n[keep]
        assert y.max()<2**61
    W=y.size
    gap2j=W*2**j-M0
    assert sum(C)==gap2j, (sum(C),gap2j)
    c=np.array([float(x)/2.0**j for x in C]); v=np.array(V)/4.0**j
    ok=v>0; c=c[ok]; v=v[ok]; z=c/np.sqrt(v)
    m=M0/2**j
    def ac(x,d): x=x-x.mean(); return float((x[:-d]*x[d:]).sum()/(x*x).sum())
    rz=[ac(z,d) for d in (1,2,3,4,5)]
    print(f"{label} K={K} j={j} W={W} m={m:.1f} gap={W-m:.2f} sumc={float(sum(C))/2**j:.2f} z_gap={(W-m)/math.sqrt(m):.2f} gap^2/sum(v)={(W-m)**2/v.sum():.2f} mean z_i^2={np.mean(z*z):.2f} sum c^2/sum v={np.sum(c*c)/v.sum():.2f} acf(z_i) lags1-5={[round(r,2) for r in rz]}")
    return z
if __name__=="__main__":
    for K,j in [(16,20),(20,40),(22,78),(22,90),(24,100),(26,109)]:
        run(K,j)
