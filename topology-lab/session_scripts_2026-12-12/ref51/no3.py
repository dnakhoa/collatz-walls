import math
from fractions import Fraction as F
from sec51 import word,cval,survive,D
for (t,a) in [(27,17),(65,41),(485,306)]:
    M=2**t-3**a; w=word(t,a); best=None
    for s0 in range(t):
        v=w[s0:]+w[:s0]
        rho=F(cval(v),M)
        for j in (1,2,3):
            x=rho
            for _ in range(j): x=(2*x-1)/3
            n,q=x.numerator,x.denominator
            if q%3==0 or n<=0: continue
            K=max(n.bit_length(),q.bit_length())
            surv,_=survive(n,q,10**6)
            # periodic? check whether x itself on cycle
            per = any(F(cval(w[s:]+w[:s]),M)==x for s in range(t))
            b=(K+2*math.log2(K))/D+1
            if best is None or surv-b>best[0]-best[3]: best=(surv,s0,j,b,K,per)
    print((t,a),"best 3∤q off-cycle start:",best)
