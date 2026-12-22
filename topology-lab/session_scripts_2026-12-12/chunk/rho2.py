import sys
from math import gcd
B=int(sys.argv[1]); LO=int(sys.argv[2]); HI=int(sys.argv[3]); CAP=int(sys.argv[4])
bands=[b for b in ((1,24),(25,60),(61,150),(151,300),(301,450)) if b[1]<=CAP]
acc=[[0.0,0.0] for _ in bands]; tot=0; lens=[]
for d in range(LO,HI,2):
    if d%3==0: continue
    for j in range(1,B*d+1,2):                       # odd starts prime to d
        if gcd(j,d)>1: continue
        seen=set(); n=j; s=0
        while n not in seen and s<=CAP:
            seen.add(n); n=(3*n+d)>>1 if n&1 else n>>1; s+=1
        lens.append(s)                               # number of distinct points before the first repeat (capped 301)
lens.sort(); N=len(lens)
import bisect
S=lambda t: 1-bisect.bisect_left(lens,t)/N           # share of starts with at least t distinct points
print("odd starts up to %d d, prime to d, denominators %d..%d: %d starts; median path length before first repeat %d"%(B,LO,HI,N,lens[N//2]))
for lo,hi in bands:
    w=sum(1/t for t in range(lo,hi+1)); v=sum(S(t)/t for t in range(lo,hi+1))/w
    print("  lengths %d..%d: share of starts still without a repeat at step t, averaged with weight 1/t: %.3f  (S(%d)=%.3f, S(%d)=%.3f)"%(lo,hi,v,lo,S(lo),hi,S(hi)))
