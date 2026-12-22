import numpy as np, math
from decimal import Decimal, getcontext
getcontext().prec=60
LOG23=Decimal(3).ln()/Decimal(2).ln()
def amin(r):  # smallest a with 3^a > 2^r, exact
    a=int(Decimal(r)/LOG23)+1
    while 3**(a-1)>2**r: a-=1
    while 3**a<=2**r: a+=1
    return a
_cache={}
def Lof(K, Lmax=40000):
    # returns first L>=K with 2^K P(alive through L) < K^-2
    p=np.zeros(Lmax+2); p[0]=1.0
    logscale=0.0
    thr=math.log2(K**-2)
    for r in range(1,Lmax+1):
        q=np.zeros_like(p); q[1:r+1]=0.5*(p[0:r]+0.0); q[0:r]+=0.5*p[0:r]
        am=int(r/1.584962500721156)+1
        q[:am]=0.0
        s=q.sum()
        if s==0: return r
        logscale+=math.log2(s); p=q/s
        if r>=K and K+logscale<thr: return r
    return None
if __name__=="__main__":
    for K in (10,12,16,24,28,32):
        print(K,Lof(K))
