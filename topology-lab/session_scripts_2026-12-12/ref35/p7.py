import numpy as np, math
from p4 import model
L3=math.log2(3)
N=24
n=np.arange(1,2**N,dtype=np.int64); x=n.copy(); a=np.zeros_like(n); t=0
tau=np.zeros(len(n),np.int32); idx=np.arange(len(n))
while len(x):
    t+=1; o=(x&1)==1; x=np.where(o,(3*x+1)//2,x//2); a+=o
    d=a*L3<t; tau[idx[d]]=t; keep=~d; x,a,idx=x[keep],a[keep],idx[keep]
nn=np.arange(1,2**N)
for K in range(5,N+1):
    m=nn<2**K; i=np.argmax(tau[m]); T=int(tau[m][i])
    mc=float(model(K,T-1)); print(K,int(nn[i]),T,'%.3g'%mc,'margin %.1f'%(mc*K*K))
