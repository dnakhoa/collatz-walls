# Check (exact, small J): low-digit smoothing bound of Lemma A.
# RHS2 = sum_k sum_{r mod 3^mp} |P(K=k, Y=r mod 3^mp) - 3^-(mp-a) P(K=k, Y=r mod 3^a)|
# claim: RHS2 <= 2 * ||V_mp - (V_a * nu)o pi||  (geometric law, summed over totals)
import sys
from fractions import Fraction
def T(n): return n//2 if n%2==0 else (3*n+1)//2
def ensemble(J):
    P={}
    for n in range(2**J):
        x=n;k=0
        for _ in range(J):
            if x%2: k+=1
            x=T(x)
        P[(k,x)]=P.get((k,x),0)+1
    return {key:v/2**J for key,v in P.items()}
def geo_joint(mp,Tmax):
    # law of (X_mp mod 3^mp, total) with X=sum_{j=1}^{mp} 3^{j-1} 2^{-G_j}
    M=3**mp; inv2=pow(2,-1,M)
    st={(0,0):1.0}
    for j in range(1,mp+1):
        new={}
        for (r,G),p in st.items():
            for g in range(1,Tmax-G+1):
                G2=G+g
                r2=(r+pow(3,j-1,M)*pow(inv2,G2,M))%M
                new[(r2,G2)]=new.get((r2,G2),0)+p*2.0**-g
        st=new
    return st
def dist_base(joint,mp,a):
    # sum_t sum_r |P(r,t) - 3^-(mp-a) P(r mod 3^a, t)|
    low={}
    for (r,t),p in joint.items():
        low[(r%3**a,t)]=low.get((r%3**a,t),0)+p
    tot=0.0
    ts=set(t for (_,t) in joint)
    for t in ts:
        for r in range(3**mp):
            tot+=abs(joint.get((r,t),0)-low.get((r%3**a,t),0)/3**(mp-a))
    return tot
for J in [12,14,16]:
    P=ensemble(J)
    for (mp,a) in [(2,1),(3,1),(3,2),(4,2)]:
        rhs2=0.0
        ks=set(k for k,_ in P)
        for k in ks:
            if k<mp: continue
            hi={};lo={}
            for (kk,y),p in P.items():
                if kk!=k: continue
                hi[y%3**mp]=hi.get(y%3**mp,0)+p
                lo[y%3**a]=lo.get(y%3**a,0)+p
            rhs2+=sum(abs(hi.get(r,0)-lo.get(r%3**a,0)/3**(mp-a)) for r in range(3**mp))
        g=geo_joint(mp,40)
        print(J,mp,a,"RHS2=%.5f"%rhs2,"2*||e_mp||=%.5f"%(2*dist_base(g,mp,a)))

from math import comb
def nu(j,s):
    if j==0: return 1.0 if s==0 else 0.0
    return comb(s-1,j-1)*2.0**-s if s>=j else 0.0
print("dictionary check: P(K=k, Y=r mod 3^mp) vs sum_t w(t) (law_geo(X_mp,A) * nu_{k-mp})(r,t)")
J=14; P=ensemble(J)
for mp in [2,3]:
    g=geo_joint(mp,J)
    worst=0
    for k in range(mp,J+1):
        for r in range(3**mp):
            emp=sum(p for (kk,y),p in P.items() if kk==k and y%3**mp==r)
            pred=0
            for t in range(0,J+1):
                w=2.0**-(J-t)
                pred+=w*sum(g.get((r,u),0)*nu(k-mp,t-u) for u in range(0,t+1))
            worst=max(worst,abs(emp-pred))
    print("J",J,"mp",mp,"max abs diff",worst)
