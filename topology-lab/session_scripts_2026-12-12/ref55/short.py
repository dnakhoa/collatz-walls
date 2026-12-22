import os,json,numpy as np, math
from collections import defaultdict
sets={'s1':(['m1_a.json','m1_b.json'],'t1_B3.txt'),'s2':(['m2_a.json','m2_b.json'],'t2_B3.txt'),'L':(['mL.json'],'tL_B3.txt'),'s3':(['m3_a.json','m3_b.json'],'t3_B3.txt')}
need=defaultdict(list)
for k,(mfs,bf) in sets.items():
    acc=defaultdict(float)
    for f in mfs:
        for r in json.load(open(f)):
            if r[1]<=24: acc[(r[0],r[1],r[2])]+=r[3]*r[5]/len(mfs)
    for (d,t,a),E in acc.items(): need[t].append((k,d,a,E))
found=defaultdict(int)
for k,(mfs,bf) in sets.items():
    for line in open(bf):
        p=line.split()
        if p[0]=='C' and p[5]=='1' and int(p[2])<=24: found[(k,int(p[1]),int(p[2]),int(p[3]))]+=1
def phi(n): return sum(1 for i in range(1,n+1) if math.gcd(i,n)==1)
detail=[]
for t in sorted(need):
    masks=np.arange(1<<t,dtype=np.int64); pc=np.zeros(1<<t,dtype=np.int64)
    for k in range(t): pc+=(masks>>k)&1
    for a in sorted(set(x[2] for x in need[t])):
        sel=masks[pc==a]
        c=np.zeros(len(sel),dtype=np.int64); p3=np.ones(len(sel),dtype=np.int64)
        for k in range(t-1,-1,-1):
            b=(sel>>k)&1; c+=b*p3*(1<<k); p3=np.where(b==1,p3*3,p3)
        M=2**t-3**a; g=np.gcd(c,M); cm=None
        for (k,d,aa,E) in [x for x in need[t] if x[2]==a]:
            m=M//d
            divm=(c%m==0).sum()  # words with m | c
            nv=math.comb(t,a)*phi(d)/(t*M)
            detail.append((k,d,t,a,m,found.get((k,d,t,a),0),nv,E,divm/math.comb(t,a)*m, ((g==m).sum())/max(divm,1)/(phi(d)/d)))
json.dump(detail,open('short_detail.json','w'))
agg=defaultdict(lambda:[0,0.0,0]); agg2=defaultdict(lambda:[0,0.0,0])
for (k,d,t,a,m,f,nv,E,r1,r2) in detail:
    b='m=1' if m==1 else 'm2-10' if m<=10 else 'm11-100' if m<=100 else 'm101-1000' if m<=1000 else 'm>1000'
    for D,key in ((agg,b),(agg2,'gcd>1' if math.gcd(t,a)>1 else 'gcd=1')):
        D[key][0]+=f; D[key][1]+=nv; D[key][2]+=1
for D in (agg,agg2):
    for b,(f,nv,n) in sorted(D.items()): print(b,"shapes",n,"found",f,"C*phi/(tM) %.1f"%nv,"z %.2f"%((f-nv)/math.sqrt(nv)))
F=sum(x[5] for x in detail); N=sum(x[6] for x in detail)
# weighted ratios: share of words with m|c relative to 1/m, and coprimality relative to phi(d)/d
w=np.array([x[6] for x in detail]); r1=np.array([x[8] for x in detail]); r2=np.array([x[9] for x in detail])
print("total found",F,"naive %.1f"%N,"E-weighted mean of P(m|c)*m: %.3f ; of P(gcd ok | m|c)/(phi(d)/d): %.3f"%((w*r1).sum()/w.sum(),(w*r2).sum()/w.sum()))
