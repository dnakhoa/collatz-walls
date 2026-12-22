import math
from fractions import Fraction
D=0.05004; AL=math.log2(3)
def Lb(K): return (K+2*math.log2(K))/D+1          # upper bound for L(K)
def word(t,a): return [((s+1)*a)//t-(s*a)//t for s in range(t)]
def gauss(u,v):
    n2=lambda x:x[0]*x[0]+x[1]*x[1]
    if n2(u)<n2(v): u,v=v,u
    while True:
        m=(2*(u[0]*v[0]+u[1]*v[1])+n2(v))//(2*n2(v))
        u=(u[0]-m*v[0],u[1]-m*v[1])
        if n2(u)>=n2(v): return v,u
        u,v=v,u
def surv(w,j,cap):
    W=0.0; s=0
    for _ in range(j):
        s+=1; W+=AL-1
    while s<cap:
        for b in w:
            s+=1; W+=(AL-1) if b else -1
            if W<-1e-9: return s-1
    return cap
for t,a,step in ((65,41,1),(485,306,5)):
    M=2**t-3**a; e=word(t,a); best=(0,None); cnt=0
    for r in range(t):
        w=e[r:]+e[:r]
        if not w[0]: continue
        pos=[s for s in range(t) if w[s]]
        c=sum(3**(a-1-i)*2**pos[i] for i in range(a))
        for j in (1,2,3):
            x=Fraction(c,M)
            for _ in range(j): x=(2*x-1)/3
            if x<=0: continue
            sv=surv(w,j,400000)
            if sv<3*t: continue                     # not a long-lived start
            cnt+=1
            nj,qj=x.numerator,x.denominator; H=max(nj.bit_length(),qj.bit_length())
            for S in range(8,2*H+12,step):
                mod=1<<S; rho=nj*pow(qj,-1,mod)%mod
                v1,v2=gauss((mod,0),(rho,1))
                for n,q in (v1,v2,(v1[0]+v2[0],v1[1]+v2[1]),(v1[0]-v2[0],v1[1]-v2[1])):
                    if q<0: n,q=-n,-q
                    if q%2==0 or n==0 or n*qj==nj*q: continue
                    K=max(abs(n).bit_length(),q.bit_length())
                    if K<4: continue
                    val=min(S,sv)/Lb(2*K)
                    if val>best[0]: best=(val,(r,j,S,K,sv))
    print("shape",(t,a),": %d long-lived starts x_j; largest (guaranteed shared survival)/(bound for L(2K)) over fractions of height K>=4 bits other than x_j itself: %.3f at (rotation,j,S,K,survival of x_j)=%s ; a value above 1 would break X''"%(cnt,best[0],best[1]))
