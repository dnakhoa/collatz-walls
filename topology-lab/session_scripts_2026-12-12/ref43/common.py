from math import gcd
MAXR=3000
amin=[0]*(MAXR+1)   # smallest a with 3^a > 2^r
a=0
for r in range(MAXR+1):
    while 3**a <= 2**r: a+=1
    amin[r]=a
def Lof(K):
    # DP counts of words alive at step L: 3^{a_r}>2^r for all 1<=r<=L
    cnt={0:1}
    L=0
    while True:
        L+=1
        new={}
        for aa,c in cnt.items():
            for b in (0,1):
                na=aa+b
                if na>=amin[L]:
                    new[na]=new.get(na,0)+c
        cnt=new
        S=sum(cnt.values())
        # 2^{K-L} S < K^-2  <=> S*K^2*2^K < 2^L
        if L>=K and S*K*K*(1<<K) < (1<<L): return L
def lastalive(n,q,cap=MAXR):
    """return last step s at which alive (0 if dead at step1); cap if alive at cap"""
    m=n; aa=0
    for r in range(1,cap+1):
        if m&1: m=(3*m+q)>>1; aa+=1
        else: m>>=1
        if aa<amin[r]: return r-1, m
    return cap, m
