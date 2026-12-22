import random
from fractions import Fraction as Fr
def F(w,x):
    for c in w: x = (3*x+1)/2 if c=='1' else x/2
    return x
def fix(w):
    b=w.count('1'); r=len(w); return F(w,Fr(0))/(1-Fr(3**b,2**r))
random.seed(1); bad=0
for _ in range(3000):
    v=''.join(random.choice('01') for _ in range(random.randint(1,6)))
    y=''.join(random.choice('01') for _ in range(random.randint(1,6)))
    rv,ry=fix(v),fix(y)
    if rv==ry: continue
    m,n=random.randint(1,12),random.randint(1,12)
    r,b,rp,bp=len(v),v.count('1'),len(y),y.count('1')
    N=r*m+rp*n;A=b*m+bp*n;M=2**N-3**A
    x=rv+2**(r*m)*(rv-ry)*(3**(bp*n)-2**(rp*n))/Fr(M)
    if x!=fix(v*m+y*n): bad+=1
print("formula mismatches",bad)
