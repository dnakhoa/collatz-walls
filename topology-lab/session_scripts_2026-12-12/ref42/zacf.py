import numpy as np, math
from zrun import taus, F, zseries
for K in (22,24,26):
    n,a0,tau=taus(K); J=int(tau.max()-K)+1
    Fs={int(b):F(K,int(b),J) for b in np.unique(a0)}
    z=zseries(K,n,a0,tau,np.ones(n.size,bool),Fs,J)
    def ac(d): return float(np.corrcoef(z[:-d],z[d:])[0,1])
    # sign changes
    sc=int((np.sign(z[1:])!=np.sign(z[:-1])).sum())
    print(K,"len",z.size,"acf lag 5,10,20,40:",[round(ac(d),2) for d in (5,10,20,40)],"sign changes",sc, "mean z %.2f"%z.mean())
