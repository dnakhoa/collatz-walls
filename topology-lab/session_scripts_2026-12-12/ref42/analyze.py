import sys, math
from core import ballot_counts
S=ballot_counts(1100)
def load(K):
    L=open(f"out{K}.txt").read().split("\n")
    total=int(L[0].split()[3]); hist={}
    for tok in L[1].split()[1:]:
        t,c=tok.split(":"); hist[int(t)]=int(c)
    top=[(int(t),int(n)) for n,t in (x.split(":") for x in L[2].split()[1:])]
    return total,hist,top
for K in map(int,sys.argv[1:]):
    total,hist,top=load(K); assert total==S[K]
    tmax=max(hist); alive={}
    c=total
    for t in range(K,tmax+1):
        c-=hist.get(t,0); alive[t]=c        # alive after step t
    best=max(((alive[t]*2**(t-K)/S[t]),t-K,alive[t]) for t in range(K,tmax))
    zs=[]; zmax=(0,0,0)
    for t in range(K,tmax+1):
        m=S[t]/2**(t-K)
        if m>=30:
            z=(alive[t]-m)/math.sqrt(m); zs.append((t-K,z,m))
            if abs(z)>abs(zmax[0]): zmax=(z,t-K,m)
    s20=[z for j,z,m in zs if j%20==0]
    Ls=next(L for L in range(K,1100) if S[L]<2**(L-K)); Lx=next(L for L in range(K,1100) if S[L]*K*K<2**(L-K))
    last=max(top) if top else None
    mc=S[tmax-1]/2**(tmax-1-K)
    print(f"K={K} |S_K|={total} R_K={best[0]:.3f} at j={best[1]} (W={best[2]}) zmax={zmax[0]:.2f} at j={zmax[1]} m={zmax[2]:.0f} meanz2_every20={sum(z*z for z in s20)/max(1,len(s20)):.2f} (n={len(s20)}) meanz2_all={sum(z*z for _,z,_ in zs)/max(1,len(zs)):.2f} tau_max={tmax} last={[n for t,n in top if t==tmax]} L*={Ls} Xlim={Lx} mc={mc:.3g} margin={mc*K*K:.0f} Xholds={tmax<=Lx}")
