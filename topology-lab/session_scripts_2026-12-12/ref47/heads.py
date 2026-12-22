import numpy as np
def amin(s):
    a=0
    while 3**a<=2**s: a+=1
    return a
for K in range(4,27):
    N=1<<K
    n=np.arange(N,dtype=np.int64); v=n.copy(); a=np.zeros(N,np.int64)
    for s in range(1,K+1):
        odd=(v&1).astype(bool); v=np.where(odd,(3*v+1)//2,v//2); a+=odd
        k=a>=amin(s); v=v[k];a=a[k];n=n[k]
    heads=np.sum(3*n+1>=2*N)
    # also: T(n) alive at step K? (S_K membership of T(n) when < 2^K)
    print(K,len(n),heads,round(heads/len(n),4), round(len(n)/3,1))
