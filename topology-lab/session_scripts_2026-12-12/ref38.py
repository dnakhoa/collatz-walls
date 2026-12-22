import random
from fractions import Fraction as Fr
def T(y): return y//2 if y%2==0 else (3*y+1)//2
def word(n,J):
    eps=[];y=n
    for t in range(J): eps.append(y&1); y=T(y)
    return eps,y
random.seed(1)
bad=[0]*6; N=20000; above=0
for _ in range(N):
    J=random.randint(5,40); m=random.randint(1,30); n=random.randrange(2**J)
    eps,TJ=word(n,J); k=sum(eps); ts=[t for t in range(J) if eps[t]]
    c=sum(3**(k-1-i)*2**ts[i] for i in range(k))
    assert 2**J*TJ==3**k*n+c
    Mod=2**(J+m); nt=(-c*pow(3**k,-1,Mod))%Mod
    if nt%2**J!=n: bad[0]+=1
    top=nt>>J
    if (-TJ*pow(3**k,-1,2**m))%2**m!=top: bad[1]+=1
    if k==0: continue
    F=(-c*pow(2**(J+m),-1,3**k))%3**k
    lhs=Fr(nt,Mod); rhs=Fr(-c,3**k*Mod)-Fr(F,3**k)
    if (lhs-rhs).denominator!=1: bad[2]+=1
    # F = -2^-m sigma_w, w reversed gaps (w_1 = last censored gap)
    gaps=[ts[i+1]-ts[i] for i in range(k-1)]+[J-ts[-1]]
    w=gaps[::-1]; A=0; sig=0
    for i,wi in enumerate(w):
        A+=wi; sig+=3**i*pow(2,-A,3**k)
    sig%=3**k
    if F!=(-pow(2,-m,3**k)*sig)%3**k: bad[3]+=1
    if TJ!=sig: 
        above+=1
        if TJ<3**k: bad[4]+=1
    # top = floor(2^m frac(-F/3^k)) ?
    if (2**m*((-F)%3**k))//3**k!=top: bad[5]+=1
print("fail counts [n=ñ mod2^J, top formula, partial frac, F=unit*sigma, TJ!=sigma but <3^k, top=floor(2^m frac(-F/3^k))]:",bad," TJ>=3^k cases:",above,"of",N)
