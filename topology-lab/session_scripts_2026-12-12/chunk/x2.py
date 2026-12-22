import numpy as np, math, sys
def incycle(m,q,L,mult):
    for _ in range(L): m=(mult*m+q)//2 if m&1 else m//2
    x=m
    for p in range(1,20000):
        x=(mult*x+q)//2 if x&1 else x//2
        if x==m: return p
        if abs(x)>1<<200: return -1
    return 0
def test(K,L,sign=1,mult=3,chunk=1<<22):
    LM=math.log2(mult); N=1<<K
    qs=np.arange(1,N,2,dtype=np.int64); qs=qs[qs%mult!=0]
    tot=0; surv=[]
    per_n=max(1,chunk//len(qs))
    for lo in range(1,N,per_n):
        ns=np.arange(lo,min(lo+per_n,N),dtype=np.int64)
        n=np.repeat(ns,len(qs)); q=np.tile(qs,len(ns))
        g=np.gcd(n,q)==1; n=sign*n[g]; q=q[g]; tot+=len(n)
        m=n.copy(); a=np.zeros(len(m),dtype=np.int64); big=[]
        for s in range(1,L+1):
            o=(m&1)==1; m=np.where(o,(mult*m+q)>>1,m>>1); a+=o
            al=a*LM>s
            ov=np.abs(m)>(1<<59)
            if (ov&al).any(): big+=list(zip(n[ov&al].tolist(),q[ov&al].tolist())); al&=~ov
            m=m[al]; q=q[al]; n=n[al]; a=a[al]
            if not len(m): break
        surv+=list(zip(n.tolist(),q.tolist()))+big   # 'big' = left 59 bits while alive: checked exactly below
    # exact recheck of every survivor candidate
    alive=[]
    for nn,qq in surv:
        m=nn; a=0; ok=True
        for s in range(1,L+1):
            if m&1: m=(mult*m+qq)//2; a+=1
            else: m//=2
            if mult**a <= 2**s: ok=False; break
        if ok: alive.append((nn,qq))
    per={}
    for nn,qq in alive:
        p=incycle(nn,qq,L,mult); per[p]=per.get(p,0)+1
    print("%dx+q, sign %+d, K=%d: %d reduced starts; alive at step %d: %d; by cycle period (0 = not in a cycle by then, -1 = beyond 200 bits): %s"%(mult,sign,K,tot,L,len(alive),dict(sorted(per.items()))),flush=True)
jobs={"c":[(16,628,1,3)],"a":[(8,298,-1,3),(10,382,-1,3),(8,298,1,5),(10,382,1,5)],"b":[(14,547,1,3)]}[sys.argv[1]]
for j in jobs: test(*j)
