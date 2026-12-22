import random, math
from fractions import Fraction
# (1) Monte Carlo of R(L) = sum_k E gt(S_k - L)
l2,l3=math.log(2),math.log(3); mu=2*l2-l3
def gt(u): return 2*math.exp(u) if 0<=u<l2 else 0.0
random.seed(7)
for L in (20.0, 37.3):
    tot=0.0; W=100000
    for _ in range(W):
        S=0.0; k=0
        while S < L + l2 + 1e-9 or k < 3:
            a=1
            while random.random()<0.5: a+=1
            S += a*l2 - l3; k+=1
            tot += gt(S-L)
            if S > L+12: break
    print("MC R(%.1f)=%.4f  2/mu=%.4f" % (L, tot/W, 2/mu))
# (2) exact check of S3: P(Aff_a(U_y)=M) = 1[N in [y,2y]]/#odd, N = 2^|a| (M - F)/3^n
def syr_steps(N,n):
    a=[]
    for _ in range(n):
        v=3*N+1; t=0
        while v%2==0: v//=2; t+=1
        a.append(t); N=v
    return tuple(a),N
def F(a):
    n=len(a); return sum(Fraction(3**(n-m),2**sum(a[m-1:])) for m in range(1,n+1))
y=3001; n=4; bad=0; cnt=0
odds=[N for N in range(y,2*y+1) if N%2]
for N in odds:
    a,M=syr_steps(N,n)
    Nrec=Fraction(2**sum(a))*(M-F(a))/3**n
    if Nrec!=N: bad+=1
    cnt+=1
print("S3 bijection check: odd N in [y,2y]:",cnt,"mismatches:",bad)
