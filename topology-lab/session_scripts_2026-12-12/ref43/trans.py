import sys,time
from common import *
def U(m,q): return (3*m+q)>>1 if m&1 else m>>1
def tau(n,q,cap=200000):
    seen={}; m=n; i=0
    while m not in seen:
        seen[m]=i; m=U(m,q); i+=1
        if i>cap: return None
    return seen[m]
K=int(sys.argv[1]); sign=int(sys.argv[2])
t0=time.time(); L=Lof(2*K); best=(0,None)
for q in range(1,1<<K,2):
    for n in range(1,1<<K):
        if gcd(n,q)!=1: continue
        s,_=lastalive(sign*n,q,cap=L)
        if s<=best[0]: continue
        t=tau(sign*n,q)
        A=min(s,t-1) if t is not None else s
        if t is not None and t==0: A=-1
        if A>best[0]: best=(A,(sign*n,q,s,t))
print(K,sign,'L(2K)',L,'max alive-and-not-yet-periodic step',best,round(time.time()-t0,1),'s')
