import json,sys,numpy as np, math
def load_bf(fn,onlyX=True):
    cyc=[];H={}
    for line in open(fn):
        p=line.split()
        if p[0]=='C':
            if (not onlyX) or p[5]=='1': cyc.append((int(p[1]),int(p[2]),int(p[3]),int(p[4])))
        else:
            H[int(p[1])]=np.array(list(map(int,p[2:])),dtype=float)
    return cyc,H
def Sfun(h):
    # S[t]=share with rho>=t, t index 0..RC+1
    tot=h.sum(); ge=np.cumsum(h[::-1])[::-1]; return ge/tot
def bands_of(T):
    b=[(1,24),(25,60),(61,150),(151,300)]
    if T>300: b.append((301,450))
    return b
def run(modelfiles,bffile,T,Sfiles=None):
    rowsets=[json.load(open(f)) for f in modelfiles]
    cyc,H=load_bf(bffile)
    Ss={d:Sfun(h) for d,h in H.items()}
    pooled=Sfun(sum(H.values()))
    ds=sorted(H)
    out=[]
    for (lo,hi) in bands_of(T):
        found=sum(1 for c in cyc if lo<=c[1]<=hi)
        Epk=[sum(r[3]*r[5] for r in rows if lo<=r[1]<=hi) for rows in rowsets]
        EpkX=[sum(r[3]*r[6] for r in rows if lo<=r[1]<=hi) for rows in rowsets]
        El=[sum(r[3]*r[4] for r in rows if lo<=r[1]<=hi) for rows in rowsets]
        w=np.array([1/t for t in range(lo,hi+1)]); Sb=(pooled[lo:hi+1]*w).sum()/w.sum()
        # direct per-d
        dirr=[sum(r[3]*r[5]*Ss[r[0]][r[1]] for r in rows if lo<=r[1]<=hi) for rows in rowsets]
        dirp=[sum(r[3]*r[5]*pooled[r[1]] for r in rows if lo<=r[1]<=hi) for rows in rowsets]
        out.append((lo,hi,found,np.mean(El),np.mean(Epk),np.mean(EpkX),Sb,np.mean(Epk)*Sb,np.mean(dirp),np.mean(dirr),Epk))
    return out,pooled,Ss
if __name__=='__main__':
    T=int(sys.argv[1]); bf=sys.argv[2]; mfs=sys.argv[3:]
    out,pooled,Ss=run(mfs,bf,T)
    print("band found E_least E_pack E_packX Sband Epk*Sband sum(E*Spooled) sum(E*S_d)  [Epk per seed]")
    tot=np.zeros(7)
    for o in out:
        print("%d-%d %d %.1f %.1f %.1f %.3f %.1f %.1f %.1f %s"%(o[0],o[1],o[2],o[3],o[4],o[5],o[6],o[7],o[8],o[9],["%.1f"%x for x in o[10]]))
        tot+=np.array([o[2],o[3],o[4],o[5],o[7],o[8],o[9]])
    print("total",tot.round(1))
    import statistics
    print("median rho pooled-ish:", np.searchsorted(-pooled, -0.5))
