import numpy as np, math
from fractions import Fraction
L3=math.log2(3)
# number of parity words alive at step L (3^a > 2^s for all s<=L), by DP on a
def alive_counts(LM):
    cur={0:1}; out=[1]
    for s in range(1,LM+1):
        nx={}
        for a,c in cur.items():
            for b in (a,a+1):
                if 3**b > 2**s: nx[b]=nx.get(b,0)+c
        cur=nx; out.append(sum(cur.values()))
    return out
AL=alive_counts(900)
def limit(K):
    for L in range(K,901):
        if Fraction(AL[L],2**(L-K)) < Fraction(1,K*K): return L
def last_alive(K,q,TM=1500):
    m=np.arange(1,1<<K,dtype=np.int64); qq=q; a=np.zeros(len(m),dtype=np.int64); idn=m.copy(); last=None
    for s in range(1,TM+1):
        o=(m&1)==1; m=np.where(o,(3*m+qq)>>1,m>>1); a+=o
        al=a*L3>s
        if not al.any(): return s-1,last
        last=int(idn[al][0]); m=m[al]; a=a[al]; idn=idn[al]
    return TM,last
print("K, X' limit L(K), last alive step for 3x+1, for 3x+5 (start), for 3x+7, 3x+11, 3x+13")
for K in (10,12,14,16,18,20,22):
    r=[last_alive(K,q) for q in (1,5,7,11,13)]
    print(K,limit(K),r[0][0],"%d (n=%d)"%r[1],r[2][0],r[3][0],r[4][0])
print("limit L(K) for K=24..40:",[(K,limit(K)) for K in range(24,41,4)])
