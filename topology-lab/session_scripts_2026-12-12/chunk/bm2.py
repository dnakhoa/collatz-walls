import sys
from math import gcd
from collections import Counter
DMAX=int(sys.argv[1]); NB=int(sys.argv[2])
dist=Counter(); detail={}
for d in range(1,DMAX,2):
    if d%3==0: continue
    seen={}; cycles=set()
    for n0 in range(1,NB+1):
        if gcd(n0,d)>1 or n0 in seen: continue
        path=[]; n=n0
        while n not in seen:
            seen[n]=-n0; path.append(n)
            n=(3*n+d)>>1 if n&1 else n>>1
        if seen[n]==-n0:                        # closed on this path: new cycle
            i=path.index(n); cyc=path[i:]
            cycles.add((len(cyc),sum(x&1 for x in cyc),min(cyc)))
        for x in path: seen[x]=1
    shapes=sorted({(t,a) for t,a,m in cycles})
    detail[d]=(len(cycles),shapes); dist[len(shapes)]+=1
import statistics
for lo,hi in ((1,100),(100,250),(250,500),(500,1000)):
    ds=[d for d in detail if lo<=d<hi]
    if not ds: continue
    print("d in [%d,%d): %d values; mean shapes per d %.3f; mean cycles per d %.3f; max length %d; share of cycles with length<=24: %.2f; d with no shape: %d"%(lo,hi,len(ds),statistics.mean(len(detail[d][1]) for d in ds),statistics.mean(detail[d][0] for d in ds),max(t for d in ds for t,a in detail[d][1]),sum(1 for d in ds for t,a in detail[d][1] if t<=24)/sum(len(detail[d][1]) for d in ds),sum(1 for d in ds if not detail[d][1])))
print("total cycles",sum(detail[d][0] for d in detail),"total shapes",sum(len(detail[d][1]) for d in detail))
