import numpy as np, math
from math import comb
lm=math.log2(5)
for K in (10,12,14,16):
    N=1<<K; n=np.arange(3,N,dtype=np.int64); y=n.copy(); gone=0; rows=[]
    for t in range(1,201):
        o=(y&1)==1; y=np.where(o,(5*y+1)>>1,y>>1)
        big=y>(1<<56)
        if big.any(): gone+=int(big.sum()); n=n[~big]; y=y[~big]
        if t in (K,50,100,200):
            A=int((y>n).sum()); P=sum(comb(t,a) for a in range(t+1) if a*lm>t)/2**t
            rows.append((t,A,gone,round((A+gone)/(N-3),3),round(P,3)))
    print("5x+1 K=%d: (t, above start and still below 2^56, left the 56-bit range, share above start counting those, fair-coin share):"%K,rows)
