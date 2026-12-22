from common import *
def U(m,q): return (3*m+q)>>1 if m&1 else m>>1
def tau(n,q,cap=100000):
    seen={}; m=n; i=0
    while m not in seen:
        seen[m]=i; m=U(m,q); i+=1
    return seen[m]
for K in [10,16,20]:
    L=Lof(K); out=[]
    for q in [1,5,7,11,13]:
        best=0
        for n in range(1,1<<K):
            s,_=lastalive(n,q,cap=L+5)
            if s<=best: continue
            A=min(s,tau(n,q)-1)
            best=max(best,A)
        out.append((q,best))
    print(K,'L(K)',L,'max alive-not-yet-periodic',out)
