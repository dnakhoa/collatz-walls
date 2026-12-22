import math, sys
from fractions import Fraction as F
from decimal import Decimal, getcontext
getcontext().prec=80
LOG23=Decimal(3).ln()/Decimal(2).ln()
D=0.05004
def alive_cmp(a,r):
    d=Decimal(a)*LOG23-Decimal(r)
    if abs(d)>Decimal('1e-30'): return d>0
    return 3**a>2**r
def word(t,a):  # upper Christoffel: bit s = ceil((s+1)a/t)-ceil(sa/t)
    ce=lambda x: -((-x)//t)
    return [ce((s+1)*a)-ce(s*a) for s in range(t)]
def rotations_min_at_start(w,t,a):
    out=[]
    for s0 in range(t):
        v=w[s0:]+w[:s0]; ok=True; k=0
        for s in range(1,t):
            k+=v[s-1]
            if not (3**k>2**s): ok=False;break
        if ok: out.append(s0)
    return out
def cval(v):
    c=0
    for r,b in enumerate(v):
        if b: c=3*c+(1<<r)
    return c
def survive(n,q,maxsteps):
    # last step r (>=0) with 3^{a_r}>2^r for all 1..r ; exact via U_q
    m=n; a=0; last=0
    for r in range(1,maxsteps+1):
        if m&1: m=(3*m+q)>>1; a+=1
        else: m>>=1
        if not alive_cmp(a,r): return last,m
        last=r
    return last,m
def run(t,a,js,maxsteps):
    M=2**t-3**a; eps=t-a*math.log2(3)
    w=word(t,a); assert sum(w)==a
    rots=rotations_min_at_start(w,t,a)
    print(f"(t,a)=({t},{a}) M>0:{M>0} eps={eps:.5f} rotations with W_s>0 for 0<s<t: {rots} ; tε={t*eps:.3f}")
    v=w[rots[0]:]+w[:rots[0]]
    print("  word starts",v[:5],"ends",v[-3:])
    c=cval(v); rho=F(c,M)
    print(f"  c bits {c.bit_length()}, M bits {M.bit_length()}, gcd(c,M)={math.gcd(c,M)}, rho~{float(rho):.2f}, a/(3 eps ln2)={a/(3*eps*math.log(2)):.2f}")
    res=[]
    for j in js:
        x=rho
        for _ in range(j): x=(2*x-1)/3
        n,q=x.numerator,x.denominator
        K=max(n.bit_length(),q.bit_length())
        surv,_=survive(n,q,maxsteps)
        # check periodic after j steps
        m=n
        for _ in range(j): m=(3*m+q)>>1 if m&1 else m>>1
        onrho=F(m,q)==rho
        pred=j+t*math.ceil(math.log2(1.5)*j/eps)-1
        bound=(K+2*math.log2(K))/D+2
        print(f"  j={j}: n>0:{n>0} q odd:{q%2==1} 3|q:{q%3==0} gcd={math.gcd(n,q)} nbits={n.bit_length()} qbits={q.bit_length()} K={K} survival={surv} predicted={pred} at rho after j:{onrho} bound={bound:.0f}")
        res.append((j,K,surv))
    return M,c,v,eps,res
if __name__=="__main__":
    for (t,a) in [(27,17),(65,41),(485,306),(8,5)]:
        run(t,a,[1,2,3],700000)
