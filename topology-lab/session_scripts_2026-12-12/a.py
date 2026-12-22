import random
def T(y): return y//2 if y%2==0 else (3*y+1)//2
def TJ(y,J):
    k=0
    for _ in range(J):
        if y&1: k+=1
        y=T(y)
    return y,k
random.seed(1)
bad1=bad2=bad3=0
for _ in range(20000):
    J=random.randint(1,40); n=random.randrange(1<<(J+1)); h=random.randrange(1<<60)
    a,k=TJ(n+(h<<(J+1)),J); b,k2=TJ(n,J)
    if a!=b+3**k*h: bad1+=1
    if a!=b+2*3**k*h: bad2+=1
    n2=n%(1<<J); a,k=TJ(n2+(h<<J),J); b,k2=TJ(n2,J)
    if a!=b+3**k*h: bad3+=1
print("ledger form (2^(J+1), +3^k h) failures:",bad1,"; with 2*3^k h:",bad2,"; 2^J form:",bad3)
# delta identity
from fractions import Fraction as F
bad=0
for _ in range(300):
    N=random.randrange(1,1<<200); y=N; K=0; odds=[]; Ks=[0]
    for t in range(1,700):
        if y&1: odds.append(t-1); K+=1
        y=T(y); Ks.append(K)
        if t%37==0:
            d=sum(F(1,2)*F(3**(K-Ks[s+1]),2**(t-s-1)) for s in odds)
            if F(3**K*N,2**t)+d!=y: bad+=1
print("delta identity failures:",bad)
