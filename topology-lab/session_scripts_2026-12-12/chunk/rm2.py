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
tot={}
for f in (3,30):
    c=L=0
    for d in range(2001,2300,2):
        if d%3==0: continue
        cyc=brute(d,f*d); c+=len(cyc); L+=sum(t for t,m in cyc)
    print("d in 2001..2299, starts up to %d d: cycles %d, total length %d"%(f,c,L))
