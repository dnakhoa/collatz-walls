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
print("d odd, prime to 3, below %d; positive starts up to %d prime to d; number of d with k distinct shapes (length, odd members):"%(DMAX,NB),sorted(dist.items()))
print("d: cycles, shapes")
for d in sorted(detail): print(" ",d,detail[d][0],detail[d][1])
