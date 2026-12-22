import numpy as np, time, sys
from core import gen_SK, amin, ballot_counts
S=ballot_counts(60)
for K in (12,16,20,24):
    n,y,a=gen_SK(K); assert n.size==S[K]
    st=set(n.tolist()); two=[x for x in n.tolist() if x%3==2]
    bad=[x for x in two if (2*x-1)//3 not in st or (2*x-1)%3]
    print(K,"|S_K|",n.size,"#2mod3",len(two),"share %.4f"%(len(two)/n.size),"violations",len(bad))
# tau check for all n<2^20
N=1<<20
n=np.arange(N,dtype=np.int64); y=n.copy(); a=np.zeros(N,np.int64); tau=np.zeros(N,np.int64); t=0
alive=np.ones(N,bool); alive[0]=True
while alive.any():
    t+=1
    o=(y&1)==1; y=np.where(alive,np.where(o,(3*y+1)>>1,y>>1),y); a=a+(o&alive)
    die=alive&(a<amin[t]); tau[die]=t; alive&=~die
    assert y.max()<2**62
print("tau computed to t",t, "tau(0)=",tau[0])
m=np.arange(2,N,3); mp=(2*m-1)//3
d=tau[mp]-tau[m]
print("min tau(n')-tau(n) over n=2 mod 3, n<2^20:",d.min(),"share equal +1: %.3f"%((d==1).mean()), "max",d.max())
# also check at each step: n alive at s => n' alive at s+1 equivalent to tau(n')>=tau(n)+1
