# Exact check of: law_k(Y mod 3^m', t) = w(t) * (V_m' * nu_{k-m'})  for n uniform < 2^J
# and of the L1 second-term inequality: sum_k sum_y' |P(k,y' mod 3^m') - 3^-(m'-a) P(k, y' mod 3^a)| <= 2 * ||D_{m',a}||
from fractions import Fraction as F
from math import comb
import itertools, sys
def T(x): return x>>1 if x%2==0 else (3*x+1)>>1
def run(J, mp, a):
    M=3**mp
    cnt={}   # (k, y mod 3^mp, t) -> count
    for n in range(2**J):
        x=n; k=0; word=[]
        for _ in range(J):
            word.append(x&1); k+=x&1; x=T(x)
        assert 0<=x<3**k
        if k==0: z=J
        else: z=word.index(1)
        t=J-z
        key=(k, x%M, t); cnt[key]=cnt.get(key,0)+1
    # geometric law of (X_mp mod 3^mp, total u) for mp gaps: X=sum_{i} 3^{mp-1-i} 2^{-(a_i+..+a_{mp-1})}
    inv2=pow(2,-1,M)
    Vm={}
    for gaps in itertools.product(range(1,J+1),repeat=mp):
        u=sum(gaps)
        if u>J: continue
        X=0
        for i in range(mp):
            X=(X+3**(mp-1-i)*pow(inv2,sum(gaps[i:]),M))%M
        Vm[(X,u)]=Vm.get((X,u),0)+F(1,2**u)
    nu=lambda s,j: (F(1) if s==0 else F(0)) if j==0 else (F(comb(s-1,j-1),2**s) if s>=j else F(0))
    bad=0
    for k in range(mp,J+1):
        for t in range(k,J+1):
            for y in range(M):
                pred=sum(p*nu(t-u,k-mp) for (X,u),p in Vm.items() if X==y and u<=t)*F(2**t)  # count = 2^J * w(t) * ...
                if pred!=cnt.get((k,y,t),0): bad+=1
    # L1 second term
    A=3**a
    lhs=F(0)
    for k in range(mp,J+1):
        P={}
        for (kk,y,t),c in cnt.items():
            if kk==k: P[y]=P.get(y,0)+F(c,2**J)
        Pl={}
        for y,p in P.items(): Pl[y%A]=Pl.get(y%A,0)+p
        lhs+=sum(abs(P.get(y,0)-Pl.get(y%A,0)/3**(mp-a)) for y in range(M))
    # ||D|| = sum_u sum_y |Vm(y,u) - 3^-(mp-a) Vm(y mod 3^a,u)|  (Vm restricted u<=J, all that matters)
    D=F(0)
    us=set(u for (_,u) in Vm)
    for u in us:
        low={}
        for (X,uu),p in Vm.items():
            if uu==u: low[X%A]=low.get(X%A,0)+p
        D+=sum(abs(Vm.get((y,u),0)-low.get(y%A,0)/3**(mp-a)) for y in range(M))
    print(f"J={J} m'={mp} a={a}: identity mismatches={bad}; sum_k second term={float(lhs):.5f}; 2||D||={float(2*D):.5f}; ratio={float(lhs/D) if D else 0:.3f}")
for (J,mp,a) in [(10,2,1),(12,2,1),(12,3,1),(12,3,2),(14,3,1),(14,3,2)]:
    run(J,mp,a)
