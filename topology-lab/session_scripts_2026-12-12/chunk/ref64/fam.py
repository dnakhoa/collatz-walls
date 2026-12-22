import itertools, sys, math
from fractions import Fraction as Fr
def F(w,x):
    for c in w: x = (3*x+1)/2 if c=='1' else x/2
    return x
def coef(w):  # F_w(x)=(3^b x + c)/2^r
    a,c=1,0  # x -> (a x + c)/2^k
    for ch in w:
        if ch=='1': a,c=3*a,3*c+2**0* (1<<0)  # placeholder
    return None
def rho(w):
    b=w.count('1'); r=len(w)
    # F_w(x)= lam x + F_w(0)
    c=F(w,Fr(0)); lam=Fr(3**b,2**r)
    return c/(1-lam)
def T(x): return (3*x+1)//2 if x%2 else x//2
def follows(x,w):
    for c in w:
        if (x%2)!=int(c): return False
        x=T(x)
    return True
L=int(sys.argv[1]); MN=int(sys.argv[2])
words=[''.join(p) for n in range(1,L+1) for p in itertools.product('01',repeat=n)]
# primitive only for v,y? keep all but require rho differ
R={w:rho(w) for w in words}
found=[]; viol=[]; checked=0
for v in words:
  rv=R[v]; Qv=rv.denominator; b=v.count('1'); r=len(v)
  for y in words:
    ry=R[y]
    if rv==ry: continue
    Qy=ry.denominator; bp=y.count('1'); rp=len(y); d=rv-ry
    for m in range(0,MN+1):
      for n in range(0,MN+1):
        if m+n==0: continue
        N=r*m+rp*n; A=b*m+bp*n; M=2**N-3**A
        num=rv.numerator*Qy*M + 2**(r*m)*(rv.numerator*Qy-ry.numerator*Qv)*(3**(bp*n)-2**(rp*n))
        den=Qv*Qy*M
        checked+=1
        if num%den==0:
            x=num//den
            found.append((v,y,m,n,x))
            if m>=1 and n>=1:
                k=Fr(x)-rv; k/=2**(r*m)
                ok1 = abs(M) <= Qv*abs(d)*abs(3**(bp*n)-2**(rp*n))
                ok2 = abs(M) <= Qy*abs(d)*abs(3**(b*m)-2**(r*m))
                if not(ok1 and ok2) or k==0 or (k*Qv).denominator!=1 or not follows(x,v*m+y*n): viol.append((v,y,m,n,x,ok1,ok2,k))
print("checked",checked,"integer cases",len(found),"with m,n>=1",sum(1 for t in found if t[2]>=1 and t[3]>=1),"violations",len(viol))
for t in viol[:20]: print("VIOL",t)
import collections
cnt=collections.Counter((v,y) for v,y,m,n,x in found if m>=1 and n>=1)
print("pairs (m,n>=1) with most integer cycles:",cnt.most_common(8))
mx=max(((m,n,v,y,x) for v,y,m,n,x in found if m>=1 and n>=1), key=lambda t:max(t[0],t[1]))
print("largest exponent with m,n>=1:",mx)
z=[(v,y,m,n,x) for v,y,m,n,x in found if (m==0 or n==0)]
print("cases with m or n = 0:",len(z), z[:6])
