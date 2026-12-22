import sys, random, math
from math import gcd, comb, exp
random.seed(7)
LO,HI,TMAX,NS,NBF=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]); NB=NBF*HI
def phi(n):
    r=n; p=2; m=n
    while p*p<=m:
        if m%p==0:
            while m%p==0: m//=p
            r-=r//p
        p+=1
    if m>1: r-=r//m
    return r
def brute(d):
    seen={}; cyc=set()
    for n0 in range(1,NB+1):
        if gcd(n0,d)>1 or n0 in seen: continue
        path=[]; n=n0
        while n not in seen:
            seen[n]=-n0; path.append(n); n=(3*n+d)>>1 if n&1 else n>>1
        if seen[n]==-n0:
            c=path[path.index(n):]; cyc.add((len(c),sum(x&1 for x in c),min(c)))
        for x in path: seen[x]=1
    return cyc
tot=dict(obs_c=0,obs_s=0,e0=0.0,e1=0.0,e2=0.0,s0=0.0,s1=0.0,s2=0.0); nd=0; bands={}
for d in range(LO,HI,2):
    if d%3==0: continue
    nd+=1; cyc=brute(d); obs={}
    for t,a,m in cyc:
        if t<=TMAX: obs[(t,a)]=obs.get((t,a),0)+1
    ph=phi(d); A=[k for k in range(1,6*TMAX) if gcd(k,6*d)==1]
    for t in range(2,TMAX+1):
        p2=pow(2,t,d)
        for a in range(1,t):
            if pow(3,a,d)!=p2: continue
            M=(1<<t)-3**a
            if M<=0: break
            N=comb(t,a)/t
            if N*ph/M<1e-5: continue
            p1=p2_=p3=0
            for _ in range(NS):
                pos=sorted(random.sample(range(t),a)); w=[0]*t
                for x in pos: w[x]=1
                c=sum(3**(a-1-i)<<pos[i] for i in range(a)); cs=[]
                for s in range(t):
                    if w[s]: cs.append(c); c=(3*c+M)>>1
                    else: c>>=1
                cs.sort()
                if cs[0]*d>=M:
                    p1+=1
                    if all(cs[i]*d>=A[i]*M for i in range(a)):
                        p2_+=1
                        if cs[0]*d<=NB*M: p3+=1
            E0=N*ph/M; E1=E0*p1/NS; E2=E0*p2_/NS; E3=E0*p3/NS; o=obs.get((t,a),0)
            tot['e0']+=E0; tot['e1']+=E1; tot['e2']+=E2
            tot['s0']+=1-exp(-E0); tot['s1']+=1-exp(-E1); tot['s2']+=1-exp(-E2)
            b=0 if t<=24 else 1 if t<=60 else 2 if t<=150 else 3 if t<=300 else 4
            r=bands.setdefault(b,[0,0.0,0.0,0,0.0,0.0,0.0]); r[0]+=o; r[1]+=E1; r[2]+=E2; r[3]+=(o>0); r[4]+=1-exp(-E2); r[5]+=E3; r[6]+=1-exp(-E3)
    tot['obs_c']+=sum(obs.values()); tot['obs_s']+=len(obs)
print("d in [%d,%d): %d denominators; shapes with 2^t>3^a, t<=%d, d | 2^t-3^a; %d random words per shape"%(LO,HI,nd,TMAX,NS))
print("cycles: observed %d; expected all words %.1f; least member>=1: %.1f; packing: %.1f"%(tot['obs_c'],tot['e0'],tot['e1'],tot['e2']))
print("shapes with a cycle: observed %d; expected all words %.1f; least member>=1: %.1f; packing: %.1f"%(tot['obs_s'],tot['s0'],tot['s1'],tot['s2']))
for b,name in enumerate(("t<=24","25..60","61..150","151..300","301..")):
    if b in bands: r=bands[b]; print("  %-8s cycles observed %d, expected least-member %.1f, packing %.1f | shapes observed %d, expected packing %.1f || with least member <= %d: cycles %.1f, shapes %.1f"%(name,r[0],r[1],r[2],r[3],r[4],NB,r[5],r[6]))
