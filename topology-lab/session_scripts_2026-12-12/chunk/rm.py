import sys, math, statistics
from math import gcd
DMAX=int(sys.argv[1])
def brute(d,NB):
    seen={}; out=[]
    for n0 in range(1,NB+1):
        if gcd(n0,d)>1 or n0 in seen: continue
        path=[]; n=n0
        while n not in seen:
            seen[n]=-n0; path.append(n); n=(3*n+d)>>1 if n&1 else n>>1
        if seen[n]==-n0:
            c=path[path.index(n):]; out.append((len(c),max(c)))
        for x in path: seen[x]=1
    return out
rows=[]
for d in range(5,DMAX,2):
    if d%3==0: continue
    cyc=brute(d,max(3000,3*d))
    rows.append((d,len(cyc),sum(t for t,m in cyc),max(t for t,m in cyc),max(m for t,m in cyc)/d))
edges=[5,30,60,125,250,500,1000,2000,4000]
print("d band | values | cycles per d (se) | total cycle length per d (se) | longest cycle mean | largest member / d (median) | 0.5*ln(d) | sqrt(d)")
pts=[]
for lo,hi in zip(edges,edges[1:]):
    r=[x for x in rows if lo<=x[0]<hi]
    if len(r)<3: continue
    se=lambda v: statistics.stdev(v)/math.sqrt(len(v))
    c=[x[1] for x in r]; L=[x[2] for x in r]; g=math.sqrt(lo*hi)
    print("%5d-%-5d| %4d | %.2f (%.2f) | %.1f (%.1f) | %.1f | %.1f | %.2f | %.1f"%(lo,hi,len(r),statistics.mean(c),se(c),statistics.mean(L),se(L),statistics.mean(x[3] for x in r),statistics.median(x[4] for x in r),0.5*math.log(g),math.sqrt(g)))
    pts.append((math.log(g),math.log(statistics.mean(L)),statistics.mean(c)))
n=len(pts); mx=sum(p[0] for p in pts)/n
sl=lambda k: sum((p[0]-mx)*p[k] for p in pts)/sum((p[0]-mx)**2 for p in pts)
print("slope of log(total cycle length) against log d over the bands: %.3f (random map: 0.5); slope of cycles per d against ln d: %.3f (random map: 0.5)"%(sl(1),sl(2)))
