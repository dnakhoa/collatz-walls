import numpy as np
for m,b in [(14,9),(18,11),(20,13)]:
    n=np.arange(2**m,dtype=np.int64); x=n.copy(); a=np.zeros_like(n)
    for i in range(m):
        o=(x&1)==1; x=np.where(o,(3*x+1)//2,x//2); a+=o
    sel=a==b
    print(m,b,int(sel.sum()), int(np.sum(1-2*(x[sel]&1))))
