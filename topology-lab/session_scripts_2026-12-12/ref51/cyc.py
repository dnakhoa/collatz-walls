import math
from fractions import Fraction as F
from sec51 import word,cval,survive,D
from LK import Lof
for (t,a) in [(27,17),(65,41),(485,306)]:
    M=2**t-3**a; eps=t-a*math.log2(3)
    w=word(t,a)
    best=None
    for s0 in range(t):
        v=w[s0:]+w[:s0]
        if v[0]==0: continue
        c=cval(v); g=math.gcd(c,M); n,q=c//g,M//g
        K=max(n.bit_length(),q.bit_length())
        surv,_=survive(n,q,10**6)
        if best is None or surv>best[0]: best=(surv,s0,K,n.bit_length(),q.bit_length(),q%3)
    surv,s0,K,nb,qb,q3=best
    print((t,a),"best j=0 cycle point: rot",s0,"survival",surv,"K",K,"(n,q bits",nb,qb,") q%3=",q3,"true L(K)",Lof(K),"claimed bound",round((K+2*math.log2(K))/D+1))
    # margins for j=1..3 construction
    for j in (1,2,3):
        k=math.ceil(math.log2(1.5)*j/eps)
        print("   j",j,"margin before death",round(j*math.log2(1.5)-(k-1)*eps,6),"after",round(k*eps-j*math.log2(1.5),6))
