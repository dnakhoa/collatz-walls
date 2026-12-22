# Exact checks: dictionary (Lemma 1.2 a,b), L1(a) with w^(1), digit bijection + Thm 3.5 LHS identity,
# Remark 6.3 exactness for negatives, Lemma 3.3(i), L5 bound.
from fractions import Fraction as Fr
from itertools import product
from collections import defaultdict
import random, math

def T(y): return y//2 if y%2==0 else (3*y+1)//2
def orbit(n,J):
    y=n; eps=[]
    for _ in range(J):
        eps.append(y%2); y=T(y)
    return eps,y
def X_of(n,J,M):
    # c = sum_{i<k} 3^{k-1-i} 2^{t_i}; X = c 2^{-J} mod 3^M
    eps,y=orbit(n,J); ts=[t for t,e in enumerate(eps) if e]; k=len(ts)
    c=sum(3**(k-1-i)*2**t for i,t in enumerate(ts))
    mod=3**M
    return k, (c*pow(2,-J,mod))%mod if M>0 else 0, y, c

def words_upto(k,tmax):
    # all words of length k with total <= tmax
    if k==0: yield (); return
    def rec(pref,tot):
        if len(pref)==k: yield tuple(pref); return
        for g in range(1,tmax-tot-(k-len(pref)-1)+1):
            yield from rec(pref+[g],tot+g)
    yield from rec([],0)
def sigma(b,M):
    mod=3**M; s=0; A=0
    for i,g in enumerate(b):
        A+=g; s=(s+pow(3,i,mod)*pow(2,-A,mod))%mod if M>0 else 0
    return s

def mu(k,M,tmax):
    d=defaultdict(Fr)
    for b in words_upto(k,tmax):
        d[(sigma(b,M),sum(b))]+=Fr(1,2**sum(b))
    return d

fails=0
# Check A: dictionary for w_J, w^(0), w^(1), J=10, M=k+a, a=2
J=10; a=2
wJ=lambda t: Fr(1,2**(J-t)) if t<=J else Fr(0)
w1=lambda t: Fr(2) if t==J else Fr(0)
w0=lambda t: Fr(1,2**(J-1-t)) if t<=J-1 else Fr(0)
cells=0
for name,w,R in [("wJ",wJ,range(2**J)),("w0",w0,range(0,2**J,2)),("w1",w1,range(1,2**J,2))]:
    emp=defaultdict(Fr); R=list(R)
    for n in R:
        k,x,_,_=X_of(n,J,0)
        k,x,_,_=X_of(n,J,k+a)
        emp[(k,x)]+=Fr(1,len(R))
    th=defaultdict(Fr)
    for k in range(J+1):
        m=mu(k,k+a,J)
        for (x,t),p in m.items(): th[(k,x)]+=w(t)*p
    keys=set(emp)|set(th)
    bad=sum(1 for q in keys if emp[q]!=th[q]); cells+=len(keys); fails+=bad
    print("A dictionary",name,"cells",len(keys),"mismatch",bad)

# Check A2: L1(a) low-digit identity for w^(1), J=10, M=2,3
for M in (2,3):
    emp=defaultdict(Fr); R=list(range(1,2**J,2))
    for n in R:
        k,_,y,_=X_of(n,J,0)
        if k>=M: emp[(k,y%3**M)]+=Fr(1,len(R))
    muMM=mu(M,M,J); th=defaultdict(Fr)
    for k in range(M,J+1):
        for (x,u),p in muMM.items():
            s=k-M; t=J  # only t=J has weight
            v=t-u
            if s==0: nu=Fr(1) if v==0 else Fr(0)
            else: nu=Fr(math.comb(v-1,s-1),2**v) if v>=s else Fr(0)
            th[(k,x)]+=2*p*nu
    keys=set(emp)|set(th); bad=sum(1 for q in keys if emp[q]!=th[q]); fails+=bad
    print("A2 L1(a) w1 M",M,"cells",len(keys),"mismatch",bad)

# Check B: digit bijection and Thm 3.5 LHS == weighted l1 of X-law minus fibre avg, <= sum_t wJ Osc
J=11
for a in (1,2):
  for m0 in (1,2):
    tot_lhs=0
    for k in range(max(m0,1),J+1):
        P=defaultdict(Fr); Pm0=defaultdict(Fr); PX=defaultdict(Fr)
        for n in range(2**J):
            kk,x,y,c=X_of(n,J,k+a) if True else None
            if kk!=k: continue
            # bijection: y = x mod 3^k, alpha = -2^J*floor(x/3^k) mod 3^a
            u=x//3**k; alpha=(-(2**J)*u)%3**a
            if not (x%3**k==y and alpha==n%3**a): fails+=1
            P[(n%3**a,y)]+=Fr(1,2**J); Pm0[y%3**m0]+=Fr(1,2**J); PX[x]+=Fr(1,2**J)
        lhs=sum(abs(P[(al,y)]-Fr(1,3**(a+k-m0))*Pm0[y%3**m0]) for al in range(3**a) for y in range(3**k))
        PXm=defaultdict(Fr)
        for x,p in PX.items(): PXm[x%3**m0]+=p
        l1=sum(abs(PX[x]-Fr(1,3**(k+a-m0))*PXm[x%3**m0]) for x in range(3**(k+a)))
        if lhs!=l1: fails+=1; print("B mismatch",a,m0,k)
        # weighted osc bound
        m=mu(k,k+a,J); bys=defaultdict(dict)
        for (x,t),p in m.items(): bys[t][x]=p
        wosc=0
        for t,d in bys.items():
            fib=defaultdict(Fr)
            for x,p in d.items(): fib[x%3**m0]+=p
            osc=sum(abs(d.get(x,0)-fib[x%3**m0]/3**(k+a-m0)) for x in range(3**(k+a)))
            wosc+=wJ(t)*osc if t<=J else 0
        if lhs>wosc: fails+=1; print("B bound fail",a,m0,k,float(lhs),float(wosc))
        tot_lhs+=lhs
    print("B a",a,"m0",m0,"sum_k LHS",float(tot_lhs))

# Check C: Remark 6.3 exactness for negatives: -3^k < T^J(n) <= 0 for -2^J < n <= 0
for J in (6,10,13):
    for n in range(-2**J+1,1):
        y=n; k=0
        for _ in range(J):
            k+=y%2; y=T(y)
        if not (-3**k < y <= 0): fails+=1; print("C fail",J,n,y,k); break
print("C done")

# Check D: Lemma 3.3(i) E_k f = E_{k+1} Rf, f supported on totals <= Tm
random.seed(1)
for trial in range(15):
    k=random.randint(1,3); a=random.randint(1,2); Tm=k+5; mod=3**(k+a)
    f={(y,t):Fr(random.randint(-5,5),random.randint(1,4)) for y in range(mod) for t in range(Tm+1)}
    F=lambda y,t: f.get((y%mod,t),Fr(0))
    lhs=sum(Fr(1,2**sum(b))*F(sigma(b,k+a),sum(b)) for b in words_upto(k,Tm))
    def Rf(y,t):
        if t==0: return Fr(0)
        s=(3**k*pow(2,-t,mod))%mod
        return 2*F(y-s,t-1)-F(y-s,t)
    rhs=sum(Fr(1,2**sum(b))*Rf(sigma(b,k+a),sum(b)) for b in words_upto(k+1,Tm+1))
    if lhs!=rhs: fails+=1; print("D fail",k,a)
print("D done")

# Check E: L5 TV bound 2^j/(4L) exact
for trial in range(200):
    m=random.randint(1,3); k=random.randint(m,m+6); j=random.randint(1,8); y0=random.randrange(3**m); H=random.randrange(50)
    L=3**(k-m); cnt=defaultdict(int)
    for q in range(L): cnt[(y0+3**m*q+3**k*H)%2**j]+=1
    tv=Fr(1,2)*sum(abs(Fr(cnt.get(r,0),L)-Fr(1,2**j)) for r in range(2**j))
    if tv>Fr(2**j,4*L): fails+=1; print("E fail")
print("E done; total fails",fails)
