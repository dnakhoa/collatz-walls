import sys
from common import *
def U(m,q): return (3*m+q)>>1 if m&1 else m>>1
def period_at(m,q,cap=100000):
    s=m
    for i in range(1,cap+1):
        m=U(m,q)
        if m==s: return i
    return None
def run(K,sign=1,allow3=False):
    L=Lof(2*K); tot=0; alive=[]
    for q in range(1,1<<K,2):
        if q%3==0 and not allow3: continue
        for n in range(1,1<<K):
            if gcd(n,q)!=1: continue
            tot+=1
            s,m=lastalive(sign*n,q,cap=L)
            if s>=L:
                alive.append((sign*n,q,period_at(m,q)))
    return L,tot,alive
K=int(sys.argv[1]); sign=int(sys.argv[2]); a3=sys.argv[3]=='1'
L,tot,al=run(K,sign,a3)
from collections import Counter
print(K,sign,a3,'L',L,'starts',tot,'alive',len(al),'notcyc',sum(1 for x in al if x[2] is None))
print(Counter(x[2] for x in al)); print(sorted(set(x[1] for x in al))[:40])
print(al[:12])
