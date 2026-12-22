import numpy as np
from decimal import Decimal, getcontext
getcontext().prec=60
th=Decimal(2).ln()/Decimal(3).ln()
th1=float(int(th*(1<<24)))/(1<<24)
th2=float(th-Decimal(th1))
T=630138897; best=[]
CH=10_000_000
for s in range(1,T+1,CH):
    t=np.arange(s,min(s+CH,T+1),dtype=np.float64)
    f=np.mod(t*th1,1.0)+np.mod(t*th2,1.0); f=np.mod(f,1.0)
    sc=t/np.maximum(f,1e-30)
    idx=np.argpartition(-sc,20)[:20]
    best+= [(sc[i],int(t[i])) for i in idx]
best.sort(reverse=True); cands=[b[1] for b in best[:60]]
def nstar(t):
    a=int(Decimal(t)*th)  # floor
    # ensure 3^a<2^t exactly via logs w/ high prec
    l2=Decimal(2).ln(); l3=Decimal(3).ln()
    d=Decimal(t)*l2-Decimal(a)*l3
    assert d>0
    return (Decimal(a)/2)/(d.exp()-1), a
res=sorted(((nstar(t)[0],t) for t in cands),reverse=True)
for v,t in res[:5]: print(t, float(v.ln()/Decimal(2).ln()))
