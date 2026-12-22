import math
from fractions import Fraction
SB=[0];cur={0:1}
for t in range(1,4001):
    nxt={}
    for a,c in cur.items():
        for a2 in (a,a+1):
            if 3**a2>2**t: nxt[a2]=nxt.get(a2,0)+c
    cur=nxt;SB.append(sum(cur.values()))
def model(K,L): return float(Fraction(SB[L]*2**K,2**L))
def tau(n):
    y,a,t=n,0,0
    while True:
        t+=1
        if y&1: y=(3*y+1)//2;a+=1
        else: y//=2
        if 3**a<2**t: return t
for n,K in ((63728127,26),(1827397567,31),(2788008987,32)):
    tt=tau(n); print(n,n.bit_length(),"tau",tt,"model at last alive",round(model(K,tt-1),3),"K^-2",K**-2,"margin",round(model(K,tt-1)*K*K))
for K in range(25,33): print("L*",K,next(L for L in range(K,4000) if model(K,L)<1))
# j where model < K^-2
eta=1-math.log2(3)*0  # placeholder
for K in (10,20,40,80,160,320):
    j=next(j for j in range(0,4000-K) if model(K,K+j)<K**-2)
    print("K",K,"j*",j,"19K+40log2K",round(19*K+40*math.log2(K)),"19K+10log2K",round(19*K+10*math.log2(K)), "(j-18.98K)/log2K", round((j-18.98*K)/math.log2(K),1))
