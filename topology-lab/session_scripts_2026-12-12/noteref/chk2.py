import random, math
from fractions import Fraction as Fr
random.seed(7); fails=0
# Thinning coupling toy check
for trial in range(300):
    G=random.randint(2,5); S=6; Om=list(range(30)); P={n:Fr(1,30) for n in Om}
    Phi0={n:random.randrange(S) for n in Om}
    Psis=[{x:random.randrange(S) for x in range(S)} for g in range(G)]
    def push(meas,f):
        out={}
        for x,p in meas.items(): out[f[x]]=out.get(f[x],0)+p
        return out
    I=[push(P,Phi0)]
    for g in range(G-1):
        base=push(I[g],Psis[g])
        # perturb: random prob measure mix
        r=[Fr(random.randint(0,5)) for _ in range(S)]; tot=sum(r) or 1
        lam=Fr(random.randint(0,3),10)
        I.append({x:(1-lam)*base.get(x,0)+lam*(r[x]/tot if sum(r) else Fr(1,S)) for x in range(S)})
    errs=[]
    for g in range(G-1):
        b=push(I[g],Psis[g]); errs.append(sum(max(b.get(x,0)-I[g+1].get(x,0),0) for x in range(S)))
    Phi=[dict(Phi0)]
    for g in range(G-1): Phi.append({n:Psis[g][Phi[g][n]] for n in Om})
    phi=[{n:Fr(1) for n in Om}]
    for g in range(G-1):
        mu={}
        for n in Om: mu[Phi[g+1][n]]=mu.get(Phi[g+1][n],0)+phi[g][n]*P[n]
        nu={x:min(mu.get(x,0),I[g+1].get(x,0)) for x in range(S)}
        rho={x:(nu[x]/mu[x] if mu.get(x,0)>0 else 0) for x in range(S)}
        phi.append({n:phi[g][n]*rho[Phi[g+1][n]] for n in Om})
        pm={}
        for n in Om: pm[Phi[g+1][n]]=pm.get(Phi[g+1][n],0)+phi[g+1][n]*P[n]
        if any(pm.get(x,0)>I[g+1].get(x,0) for x in range(S)): fails+=1
        if sum(phi[g+1][n]*P[n] for n in Om) < sum(phi[g][n]*P[n] for n in Om)-errs[g]: fails+=1
    B=[set(x for x in range(S) if random.random()<0.3) for g in range(G)]
    lhs=sum(P[n] for n in Om if any(Phi[g][n] in B[g] for g in range(G)))
    rhs=sum(errs)+sum(sum(I[g].get(x,0) for x in B[g]) for g in range(G))
    if lhs>rhs: fails+=1
print("thinning toy fails",fails)

# L6 arithmetic
r=0.5*math.log2(3); d=1-r
for J0 in (10**6,10**9,10**12,10**15):
    delta=0.5
    s=math.ceil(6*math.log2(math.log(J0))); m=math.floor(2*delta*math.log(J0,3))
    Js=[J0]; ks=[None]
    while True:
        Jg=Js[-1]; k=math.ceil(Jg/2-Jg**0.75); Jn=math.floor((k-m)*math.log2(3))-s
        ks.append(k); Js.append(Jn)
        if Jn<J0**delta: break
    G=len(Js)-1
    tau=sum(Js[:G])
    okb=all(r*Js[g]-2*Js[g]**0.75<=Js[g+1]<=r*Js[g] for g in range(G))
    oka=all(Js[g]+s <= (ks[g]-m)*math.log2(3) for g in range(1,G))
    nine=all(9**m<=Js[g]**4 for g in range(G))
    lo=J0/d-270*J0**0.75-(2*J0**delta+5.5e7)/d
    print(J0,"s",s,"m",m,"G",G,"G<=5lnJ0",G<=5*math.log(J0),"(b)",okb,"(a)",oka,"9^m<=Jg^4",nine,
          "tau/J0",round(tau/J0,4),"1/d",round(1/d,4),"tau>=lo",tau>=lo,"tau<=J0/d",tau<=J0/d,
          "last J",Js[G-1],"J0^delta",J0**delta, "cond0.415", all(0.415*Js[g]**0.75>=1.585*m+s+1 for g in range(G)))
