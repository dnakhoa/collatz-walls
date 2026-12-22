import numpy as np, sys
def survivors(L):
    N=1<<L
    n=np.arange(N,dtype=np.int64)
    x=n.copy(); a=np.zeros(N,dtype=np.int64); alive=np.ones(N,bool)
    # use exact parities: trajectory of n mod 2^L for first L steps: track x as true integer from residue n (parities of first L steps determined by n mod 2^L)
    for s in range(1,L+1):
        odd=(x&1)==1
        a+=odd
        x=np.where(odd,(3*x+1)//2,x//2)
        alive&= (3.0**a > 2.0**s)  # exact enough? check integer
    return np.nonzero(alive)[0]
def exact_check(S,L):
    # verify with integers for a sample
    import random
    for n in random.sample(list(S),200):
        x=int(n);a=0
        for s in range(1,L+1):
            if x&1: a+=1;x=(3*x+1)//2
            else: x//=2
            assert 3**a>2**s
for L in [16,20,22]:
    S=survivors(L); exact_check(S,L)
    print('L',L,'count',len(S),'all 3 mod 4',bool(np.all(S%4==3)))
    ind=np.zeros(1<<L); ind[S]=1
    F=np.fft.fft(ind)/len(S)
    k=np.arange(1<<L)
    rows=[]
    for e in [x for x in [1,2,3,4,6,8,10,12,14,16,18,20] if x<=L]:
        # frequencies k with k/2^L = j/2^e, j odd: k = j*2^(L-e)
        ks=np.arange(1,1<<e,2)*(1<<(L-e))
        v=np.abs(F[ks])
        rows.append((e,round(v.max(),4),round(np.sqrt((v**2).mean()),5)))
    print(rows)
