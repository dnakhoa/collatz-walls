import collections, math, numpy as np
cyc=collections.defaultdict(list)
for line in open('c300.txt'):
    d,t,a,mn,mx,n0=map(int,line.split()); cyc[d].append((t,a,mn,mx))
c3=collections.defaultdict(list)
for line in open('c3.txt'):
    d,t,a,mn,mx,n0=map(int,line.split()); c3[d].append((t,a,mn,mx))
ds=[d for d in range(5,4000,2) if d%3]
# biggest changes 3d->300d
ch=sorted(ds,key=lambda d:len(c3[d])-len(cyc[d]))[:6]
for d in ch: print("missing at 3d:",d,len(c3[d]),len(cyc[d]),[c for c in cyc[d] if c not in c3[d]][:5])
# heavy d
top=sorted(ds,key=lambda d:-len(cyc[d]))[:12]
for d in top:
    sh=collections.Counter((c[0],c[1]) for c in cyc[d])
    print("d",d,"cycles",len(cyc[d]),"shapes",len(sh),sh.most_common(3))
# distribution of N in 2000-4000
sel=[d for d in ds if 2000<=d<4000]
N=np.array([len(cyc[d]) for d in sel]); print("N distr", np.bincount(N)[:15], "median",np.median(N))
S=np.array([len(set((c[0],c[1]) for c in cyc[d])) for d in sel]); print("shapes distr",np.bincount(S)[:10], S.mean(), S.var())
# Rayleigh test on total/sqrt(d) for d in 1000..4000
sel=[d for d in ds if 1000<=d<4000]
r=np.array([sum(c[0] for c in cyc[d])/math.sqrt(d) for d in sel]); r=r/r.mean()*math.sqrt(math.pi/2)
qs=[0.1,0.25,0.5,0.75,0.9,0.99]
print("quantiles obs ",[round(float(np.quantile(r,q)),3) for q in qs])
print("Rayleigh     ",[round(math.sqrt(-2*math.log(1-q)),3) for q in qs])
# KS
from math import exp
rs=np.sort(r); F=1-np.exp(-rs**2/2); emp=np.arange(1,len(rs)+1)/len(rs)
print("KS D=",max(np.max(emp-F),np.max(F-(emp-1/len(rs)))),"n=",len(rs),"crit5%~",1.36/math.sqrt(len(rs)))
# random map: cycle count per sqrt: compare total-cyclic-points CV and count
# also max member / d
mm=np.array([max(c[3] for c in cyc[d])/d for d in ds if d>=500]); print("max member/d quantiles",np.quantile(mm,[0.5,0.9,0.99,1]))
mn=np.array([c[2]/d for d in ds if d>=500 for c in cyc[d]]); print("least member/d quantiles",np.quantile(mn,[0.5,0.9,0.99,1]))
# correlation of N with number of shapes (t<=T) with d | 2^t-3^a
def nsh(d,T=60):
    k=0
    for t in range(1,T+1):
        for a in range(1,t):
            M=2**t-3**a
            if M>0 and M%d==0: k+=1
    return k
sel=[d for d in ds if 1000<=d<4000]
K=np.array([nsh(d) for d in sel]); N=np.array([len(cyc[d]) for d in sel])
print("corr(N, #shapes t<=60 with d|M)=",np.corrcoef(K,N)[0,1], "mean N when K=0:",N[K==0].mean(),"K>=2:",N[K>=2].mean(), (K>=2).sum())
def ordm(d):
    x=2%d;k=1
    while x!=1: x=x*2%d;k+=1
    return k
O=np.array([ordm(d) for d in sel]); 
print("corr(N, log ord_d(2))",np.corrcoef(np.log(O),N)[0,1])
for lo,hi in [(0,0.05),(0.05,0.2),(0.2,0.6),(0.6,1.01)]:
    m=(O/np.array(sel)>=lo)&(O/np.array(sel)<hi); print("ord/d in",lo,hi,"count",m.sum(),"mean N",N[m].mean() if m.sum() else None, "mean tot/sqrt d", np.mean([sum(c[0] for c in cyc[d])/math.sqrt(d) for d,mm_ in zip(sel,m) if mm_]) if m.sum() else None)
