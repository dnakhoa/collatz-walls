def T(n): return n>>1 if n%2==0 else (3*n+1)>>1
def Tm(n): return n>>1 if n%2==0 else (3*n-1)>>1
def it(f,n,k):
    for _ in range(k): n=f(n)
    return n
# (a)
fa=[k for k in range(1,400,2) if not (it(T,2**k-1,k+2)==it(T,2**(k+1)-1,k+3)==(3**(k+1)-1)//4)]
print("(a) failures odd k<400:",fa)
# (b)
fb=[];f3=[]
for k in range(5,800,6):
    assert (2**(k+3)-13)%9==0
    m=(2**(k+3)-13)//9; n=2**k-1
    if not (m<n and it(T,m,4)==T(n)): fb.append(k)
    if it(T,m,3)!=n: f3.append(k)
print("(b) failures:",fb,"T^3(m)!=n failures:",f3)
# integrality for other k
print("k mod 6 with 9 | 2^(k+3)-13:",sorted({k%6 for k in range(1,200) if (2**(k+3)-13)%9==0}))
# table row K=14
import sys
def row(K,f,P=50,ds=(10,20,30,40,50)):
    hi=2**K; minst={}
    for m in range(1,hi):
        z=m
        for j in range(P+1):
            if z not in minst: minst[z]=m
            z=f(z)
    out=[]
    for d in ds:
        und=unm=0
        for n in range(hi//2,hi):
            z=n; dropped=False; merged=False
            for i in range(0,d+1):
                if i>0 and z<n: dropped=True
                if minst.get(z,n)<n: merged=True
                if i<d: z=f(z)
            # recompute dropped with i in 1..d
            if not dropped: und+=1
            if not merged: unm+=1
        out.append((d,und,unm))
    return out
print("K=14 3x+1",row(14,T))
print("K=14 3x-1",row(14,Tm))
