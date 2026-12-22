import numpy as np, math, sys
from fractions import Fraction
L3=math.log2(3)
def alive_counts(LM):
    cur={0:1}; out=[1]
    for s in range(1,LM+1):
        nx={}
        for a,c in cur.items():
            for b in (a,a+1):
                if 3**b > 2**s: nx[b]=nx.get(b,0)+c
        cur=nx; out.append(sum(cur.values()))
    return out
AL=alive_counts(1000)
def limit(K):
    for L in range(K,1001):
        if Fraction(AL[L],2**(L-K)) < Fraction(1,K*K): return L
def noncyc_survival(n,q):
    # last step s at which n/q is alive and U^s(n) is not yet a periodic point (exact)
    m=n; a=0; seen={m:0}; orb=[m]; death=None
    for s in range(1,6000):
        if m&1: m=(3*m+q)//2; a+=1
        else: m//=2
        if death is None and 3**a < 2**s: death=s
        if m in seen: entry=seen[m]; break
        seen[m]=s; orb.append(m)
    else: entry=10**9
    if death is None:
        # still alive when the cycle closed: continue to find death (cycle contracts) -- not needed, capped by entry
        death=10**9
    return min(death-1, entry-1)
def run(K,S0):
    N=1<<K; qs=np.arange(1,N,2,dtype=np.int64); best=(0,None); tot=0
    per_n=max(1,(1<<22)//len(qs))
    for lo in range(1,N,per_n):
        ns=np.arange(lo,min(lo+per_n,N),dtype=np.int64)
        n=np.repeat(ns,len(qs)); q=np.tile(qs,len(ns))
        g=np.gcd(n,q)==1; n=n[g]; q=q[g]; tot+=len(n)
        m=n.copy(); a=np.zeros(len(m),dtype=np.int64)
        for s in range(1,S0+1):
            o=(m&1)==1; m=np.where(o,(3*m+q)>>1,m>>1); a+=o
            al=a*L3>s; m=m[al]; q=q[al]; n=n[al]; a=a[al]
        for nn,qq in zip(n.tolist(),q.tolist()):
            v=noncyc_survival(nn,qq)
            if v>best[0]: best=(v,(nn,qq))
    L=limit(2*K)
    print("K=%d: %d reduced fractions (q odd, 3|q allowed); limit L(2K)=%d; longest survival while not yet in a cycle: %d (start %s/%s); share of limit %.2f"%(K,tot,L,best[0],best[1][0],best[1][1],best[0]/L),flush=True)
for a in sys.argv[1:]:
    K,S0=map(int,a.split(":")); run(K,S0)
