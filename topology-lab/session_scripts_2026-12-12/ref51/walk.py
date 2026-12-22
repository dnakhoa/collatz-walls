import numpy as np, math
L=math.log2(3)
def surv(x,T):
    # prob walk from x with steps +L-1 (a+=1) and -1 stays >0 for s=1..T ; returns array surv[s]
    p=np.zeros(T+2); p[0]=1.0; out=[1.0]
    for s in range(1,T+1):
        q=np.zeros(T+2); q[1:]+=0.5*p[:-1]; q+=0.5*p
        a=np.arange(T+2); alive=(x+a*L-s)>0; q*=alive; p=q; out.append(p.sum())
    return np.array(out)
for K in (18,24):
    T=12*K; tot=np.zeros(T+1); M=0
    # n uniform in [2,2^K): sample x=log2 n on grid of n-density
    xs=[]; ws=[]
    for j in range(1,K):
        for u in np.linspace(0,1,16,endpoint=False):
            xs.append(j+u+1/32); ws.append(2**(j+u+1/32)*math.log(2)/16)
    for x,w in zip(xs,ws): tot+=w*surv(x,T)
    tot*= (2**K-2)/sum(ws)
    t1=next(t for t in range(T+1) if tot[t]<2**(0.915*K)); t2=next(t for t in range(T+1) if tot[t]<2**(0.84*K))
    print(K,'model 0.915 from',round(t1/K,2),'0.84 from',round(t2/K,2))
