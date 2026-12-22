import random, math, collections, sys
from math import comb, gcd
random.seed(1)
T=int(sys.argv[1]); R=int(sys.argv[2])
ds=[d for d in range(501,621,2) if d%3]
def phi(n):
    r=n;m=n;p=2
    while p*p<=m:
        if m%p==0:
            while m%p==0:m//=p
            r-=r//p
        p+=1
    if m>1:r-=r//m
    return r
def admissible(d,k):
    out=[];x=1
    while len(out)<k:
        if gcd(x,6*d)==1: out.append(x)
        x+=1
    return out
cyc=collections.defaultdict(list)
for line in open('c300.txt'):
    d,t,a,mn,mx,n0=map(int,line.split()); cyc[d].append((t,a,mn,mx))
bands=[(1,24),(25,60),(61,150),(151,300)]
E=collections.defaultdict(float);Ep=collections.defaultdict(float);Ep5=collections.defaultdict(float);F=collections.Counter();Esh=collections.defaultdict(float);Fsh=collections.Counter()
minleast=collections.defaultdict(list)
for d in ds:
    ph=phi(d); adm=admissible(d,T)
    for t in range(2,T+1):
        for a in range(1,t):
            M=2**t-3**a
            if M<=0: break
            if M%d: continue
            base=comb(t,a)/t*ph/M
            p1=pp=p5=0
            for _ in range(R):
                pos=sorted(random.sample(range(t),a))
                c=sum(3**(a-1-i)*2**ti for i,ti in enumerate(pos))
                w=[0]*t
                for ti in pos:w[ti]=1
                N=d*c  # member = N/M
                mem=[];odd=[]
                for k in range(t):
                    mem.append(N)
                    if w[k]: odd.append(N); N=(3*N+d*M)//2
                    else: N//=2
                least=min(mem)
                if least>=M:
                    p1+=1
                    odd.sort()
                    if all(odd[i]>=adm[i]*M for i in range(a)):
                        pp+=1
                        if least<=5000*M: p5+=1
            b=[i for i,(lo,hi) in enumerate(bands) if lo<=t<=hi][0]
            E[b]+=base*p1/R; Ep[b]+=base*pp/R; Ep5[b]+=base*p5/R
            Esh[b]+=1-math.exp(-base*pp/R)
    for (t,a,mn,mx) in cyc[d]:
        if t<=T:
            b=[i for i,(lo,hi) in enumerate(bands) if lo<=t<=hi][0]; F[b]+=1
    for s in set((c[0],c[1]) for c in cyc[d]):
        if s[0]<=T:
            b=[i for i,(lo,hi) in enumerate(bands) if lo<=s[0]<=hi][0]; Fsh[b]+=1
print("d count",len(ds))
for b in range(4):
    print(bands[b],"found",F[b],"E_least %.1f E_pack %.1f E_pack_least<=5000 %.1f | shapes found %d exp-shapes %.1f"%(E[b],Ep[b],Ep5[b],Fsh[b],Esh[b]))
