import math
from math import comb
def S(t):  # number of words with 3^a > 2^t
    return sum(comb(t,a) for a in range(t+1) if 3**a > 2**t)
Sc={t:S(t) for t in range(1,1200)}
def load(fn):
    A={};H={}
    for l in open(fn):
        k,x,y=l.split(); x=int(x);y=int(y)
        (A if k=='A' else H)[x]=y
    return A,H
for K in (10,12,14,18,20,22):
    A,H=load('a3p_%d.txt'%K)
    N=2**K
    last=max(t for t in A if A[t]>0)
    first_code=next(t for t in range(K+1,1200) if (N-3)*Sc[t] < 2**t)
    first_N=next(t for t in range(K+1,1200) if N*Sc[t] < 2**t)
    # last t where N*P_t >= 1 (so below 1 at ALL later t)
    lastabove=max(t for t in range(1,1200) if N*Sc[t] >= 2**t)
    lastabove3=max(t for t in range(1,1200) if (N-3)*Sc[t] >= 2**t)
    sup=max(((A[t]*2**t/((N-3)*Sc[t])),t) for t in A if t>=K and Sc[t]>0)
    supN=max(((A[t]*2**t/((N)*Sc[t])),t) for t in A if t>=K and Sc[t]>0)
    # any t with N P_t<1 and A_t>0 ?
    viol=[t for t in A if N*Sc[t]<2**t and A[t]>0]
    print(K,'last',last,'first(code)',first_code,'first(2^K)',first_N,'below-for-good-from(2^K)',lastabove+1,'(N-3)',lastabove3+1,'sup',sup,'supN',supN,'viol',viol[:5])
    if K==20:
        print(' ratios',[round(A[t]*2**t/((N-3)*Sc[t]),3) for t in range(20,201,20)], 'model at 200', (N-3)*Sc[200]/2**200, 'A200',A[200])
        print(' A_t>0 for t>=190:',[(t,A[t]) for t in range(190,last+1) if A[t]>0])
    for t in (K,K+1,K+2,K+3):
        print('   t',t,'A',A[t],'model',round(N*Sc[t]/2**t,1),'diff',round(A[t]-N*Sc[t]/2**t,1))
    # R_t thresholds
    if K in (14,18,20,22):
        tot=sum(H.values())
        R={}
        # R_t = # n in [2,N) with stopping time > t
        mx=max(H)
        cum=0; Rt=[0]*(mx+2)
        for s in range(mx,-1,-1):
            cum+=H.get(s,0); Rt[s-1 if s>0 else 0]=0
        # direct
        import bisect
        hs=sorted(H.items())
        def R_(t): return sum(c for s,c in hs if s>t)
        t1=next(t for t in range(0,mx+1) if R_(t)<2**(0.915*K))
        t2=next(t for t in range(0,mx+1) if R_(t)<2**(0.84*K))
        print('  R: 0.915 from t/K=%.2f (t=%d), 0.84 from %.2f (t=%d), all at 1 from %.2f (t=%d)'%(t1/K,t1,t2/K,t2,mx/K,mx), 'tot',tot)
