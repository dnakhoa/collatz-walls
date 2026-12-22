import json,sys,numpy as np
def load(fn):
    cyc=[];R={};Tl={}
    for line in open(fn):
        p=line.split()
        if p[0]=='C' and p[5]=='1': cyc.append((int(p[1]),int(p[2])))
        elif p[0]=='R': R[int(p[1])]=np.array(list(map(int,p[2:])),float)
        elif p[0]=='T': Tl[int(p[1])]=np.array(list(map(int,p[2:])),float)
    return cyc,R,Tl
def S(h): return np.cumsum(h[::-1])[::-1]/h.sum()
def bands(T): return [(1,24),(25,60),(61,150),(151,300)]+([(301,450)] if T>300 else [])
samp={1:('t1',['m1_a.json','m1_b.json'],300),2:('t2',['m2_a.json','m2_b.json'],300),3:('t3',['m3_a.json','m3_b.json'],450)}
for k,(pre,mfs,T) in samp.items():
    rows=[r for f in mfs for r in json.load(open(f))]; nset=len(mfs)
    print("== sample",k)
    for B in (1,3,30,300):
        cyc,R,Tl=load(f"{pre}_B{B}.txt")
        Sr={d:S(h) for d,h in R.items()}; St={d:S(h) for d,h in Tl.items()}
        Pr=S(sum(R.values())); Pt=S(sum(Tl.values()))
        line=[]
        res={}
        for name,f in [('rho-pooled',lambda d,t:Pr[t]),('rho-per-d',lambda d,t:Sr[d][t]),('tail-pooled',lambda d,t:Pt[t]),('tail-per-d',lambda d,t:St[d][t])]:
            vals=[sum(r[3]*r[5]*f(r[0],r[1]) for r in rows if lo<=r[1]<=hi)/nset for lo,hi in bands(T)]
            res[name]=vals
        found=[sum(1 for c in cyc if lo<=c[1]<=hi) for lo,hi in bands(T)]
        E=[sum(r[3]*r[5] for r in rows if lo<=r[1]<=hi)/nset for lo,hi in bands(T)]
        if B==1: print(" found",found,sum(found)," E",[round(x,1) for x in E],round(sum(E),1))
        for n,v in res.items(): print(f" B={B}d {n:12s}",[round(x,1) for x in v],round(sum(v),1))
