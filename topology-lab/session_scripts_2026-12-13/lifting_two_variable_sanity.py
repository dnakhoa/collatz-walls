# Small exact checks for proof2.md (runs in well under a second).
from fractions import Fraction as Fr
from math import comb, isqrt, sqrt, floor
import itertools, random

def v2(x):
    x = Fr(x); n, d = x.numerator, x.denominator; v = 0
    while n % 2 == 0: n//=2; v+=1
    while d % 2 == 0: d//=2; v-=1
    return v

def matmul(A,B): return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def matpow(T,k):
    R=[[1,0],[0,1]]
    for _ in range(k): R=matmul(R,T)
    return R

alpha=(Fr(2),Fr(2,3))
print("check 1: sizes and ratio along the orbit, alpha=(2,2/3)")
for T,l,lam in [([[3,1],[0,4]],4,3),([[4,0],[1,3]],4,3),([[1,2],[3,0]],3,-2),([[2,3],[3,2]],5,-1)]:
    ok=True
    # (1,-1) is a left eigenvector with eigenvalue lam
    assert [T[0][0]-T[1][0],T[0][1]-T[1][1]]==[lam,-lam]
    for k in range(0,6):
        Tk=matpow(T,k)
        w=[alpha[0]**Tk[i][0]*alpha[1]**Tk[i][1] for i in range(2)]
        ok &= (v2(w[0])==l**k and v2(w[1])==l**k)
        ok &= (w[0]/w[1]==Fr(3)**(lam**k) if lam**k>=0 else w[0]/w[1]==Fr(1,3**(-lam**k)))
    print(" T=",T,"l=",l,"lambda'=",lam," v2((T^k a)_i)=l^k and ratio=3^(lambda'^k), k<6:",ok)

print("check 2: coordinates x=z1/z2, t=z2: (Tz)^n -> x^(a n1 + c n2) t^(l(n1+n2)) equals sigma'(x^n1 t^(n1+n2))")
for T,l,lam in [([[3,1],[0,4]],4,3),([[1,2],[3,0]],3,-2)]:
    a,b=T[0]; c,d=T[1]; good=True
    for n1,n2 in itertools.product(range(6),range(6)):
        # original: (Tz)^n = z1^(n1 a + n2 c) z2^(n1 b + n2 d) -> x^(n1 a+n2 c) t^(n1 a+n2 c+n1 b+n2 d)
        orig=(n1*a+n2*c, n1*a+n2*c+n1*b+n2*d)
        # sigma'(x^n1 t^(n1+n2)) = x^(lam n1) (x^c t^l)^(n1+n2)
        new=(lam*n1+c*(n1+n2), l*(n1+n2))
        good &= (orig==new)
    print(" T=",T,":",good)

print("check 3: dimension count of Lemma 6.1' for the choice p = floor(omega(d2+1)) - eps - 1")
bad=0; tried=0
for N in [1,4,9]:
    for d1 in range(1,40):
        om=sqrt((d1+1)/2**(N+1))
        for eps in range(0,8):
            for d2 in range(1,200):
                p=floor(om*(d2+1))-eps-1
                if p<1: continue
                tried+=1
                lhs=2**N*comb(p+eps+1,2)       # 2^N * dim bound of target / D_{d1}
                rhs=(d1+1)*comb(d2+2,2)         # domain / D_{d1}
                if not lhs<rhs: bad+=1
print(" cases tried:",tried," failures:",bad)

print("check 4: closing inequality with sample constants (d1, d2 computed directly)")
import math
for (kappa,dL,H,DA,l,N,eps) in [(math.log(2),6,3,3,4,4,10),(math.log(2),20,7,5,3,9,30)]:
    lg=math.log(H)
    d1=math.ceil(2**(N+1)*((2*dL*lg+1)/kappa)**2)
    om=sqrt((d1+1)/2**(N+1))
    d2=math.ceil(kappa*(eps+2)+2*dL*lg*d1*DA/(l-1))+1
    p=floor(om*(d2+1))-eps-1
    print(" d1=",d1," d2=",d2," p=",p, " p>=1:",p>=1," contradiction:",p*kappa>dL*lg*(2*d1*DA/(l-1)+2*d2))
print("check 5: without alpha1/alpha2 non-torsion the vanishing lemma fails: alpha=(2,2), g=z1-z2")
T=[[3,1],[0,4]]
print(" ", all((Fr(2)**matpow(T,k)[0][0]*Fr(2)**matpow(T,k)[0][1]) == (Fr(2)**matpow(T,k)[1][0]*Fr(2)**matpow(T,k)[1][1]) for k in range(6)))
