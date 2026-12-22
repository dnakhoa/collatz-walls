import sys, math, collections
import numpy as np
fn=sys.argv[1]
cyc=collections.defaultdict(list)
for line in open(fn):
    p=line.split(); d,t,a,mn,mx,n0=map(int,p); cyc[d].append((t,a,mn,mx))
ds=[d for d in range(5,4000,2) if d%3]
bands=[(5,30),(30,60),(60,125),(125,250),(250,500),(500,1000),(1000,2000),(2000,4000)]
X=[];Y=[];Yc=[]
for lo,hi in bands:
    sel=[d for d in ds if lo<=d<hi]
    nc=np.array([len(cyc[d]) for d in sel]); tl=np.array([sum(c[0] for c in cyc[d]) for d in sel])
    lg=np.array([max(c[0] for c in cyc[d]) for d in sel])
    ns=np.array([len(set((c[0],c[1]) for c in cyc[d])) for d in sel])
    r=tl/np.sqrt(sel)
    print(f"{lo}-{hi} n={len(sel)} cyc={nc.mean():.2f}({nc.std(ddof=1)/len(sel)**.5:.2f}) sd={nc.std(ddof=1):.2f} var/mean={nc.var(ddof=1)/nc.mean():.2f} shapes={ns.mean():.2f} tot={tl.mean():.1f}({tl.std(ddof=1)/len(sel)**.5:.1f}) CV={tl.std(ddof=1)/tl.mean():.3f} longest={lg.mean():.1f} tot/sqrt(d)={r.mean():.2f} long/tot={lg.mean()/tl.mean():.3f} maxcyc={nc.max()}")
    X.append(math.log(np.mean(sel)));Y.append(math.log(tl.mean()));Yc.append(nc.mean())
print("slope total vs logmean d (8 bands):",np.polyfit(X,Y,1)[0])
# per-d regression
L=np.array([math.log(d) for d in ds]); T=np.array([sum(c[0] for c in cyc[d]) for d in ds]); N=np.array([len(cyc[d]) for d in ds])
print("per-d slope log(total) vs log d:",np.polyfit(L,np.log(T),1)[0], " slope of mean-band:")
print("cycles per d vs ln d slope (per d):",np.polyfit(L,N,1)[0], "bands:",np.polyfit(X,Yc,1)[0])
