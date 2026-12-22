import numpy as np, math, sys, json
LN2=math.log(2); LN3=math.log(3)
def phi(n):
    r=n; m=n; p=2
    while p*p<=m:
        if m%p==0:
            while m%p==0: m//=p
            r-=r//p
        p+=1
    if m>1: r-=r//m
    return r
def admissible(d,a):
    out=[];k=1
    while len(out)<a:
        if math.gcd(k,6*d)==1: out.append(k)
        k+=1
    return np.array(out,dtype=float)
def shapes(d,T):
    res=[]
    for t in range(2,T+1):
        p2=pow(2,t,d)
        amax=int(t*LN2/LN3)
        if 3**amax>=2**t: amax-=1  # ensure 2^t>3^a
        p3=1
        for a in range(1,amax+1):
            p3=p3*3%d
            if p3==p2: res.append((t,a))
    return res
def pass_frac(d,t,a,W,rng,X=None):
    # random words: W subsets of size a of range(t)
    keys=rng.random((W,t))
    idx=np.argsort(keys,axis=1)[:,:a]
    s=np.zeros((W,t),dtype=bool); np.put_along_axis(s,idx,True,axis=1)
    pos=np.sort(idx,axis=1).astype(float)
    i=np.arange(a)
    lnM=t*LN2+math.log1p(-math.exp(a*LN3-t*LN2))
    x0=np.exp((a-1-i)[None,:]*LN3+pos*LN2-lnM).sum(axis=1)
    xs=np.empty((W,t)); x=x0.copy()
    for k in range(t):
        xs[:,k]=x
        x=np.where(s[:,k],(3*x+1)/2,x/2)
    # check closure
    err=np.max(np.abs(x-x0)/x0)
    mem=xs*d
    ok=mem.min(axis=1)>=1
    odd=np.sort(np.where(s,mem,np.inf),axis=1)[:,:a]
    adm=admissible(d,a)
    pk=ok&np.all(odd>=adm[None,:]-1e-9,axis=1)
    res={'least':ok.mean(),'pack':pk.mean(),'err':err}
    if X is not None:
        res['packX']=(pk&(odd[:,0]<=X)).mean()
    return res
def model(ds,T,W,seed,X):
    rng=np.random.default_rng(seed); rows=[]
    for d in ds:
        ph=phi(d)
        for (t,a) in shapes(d,T):
            M=2**t-3**a
            base=math.comb(t,a)*ph/(t*M)
            r=pass_frac(d,t,a,W,rng,X)
            rows.append((d,t,a,base,r['least'],r['pack'],r['packX'],r['err']))
    return rows
if __name__=='__main__':
    dlo,dhi,T,W,seed,X=map(int,sys.argv[1:7])
    ds=[d for d in range(dlo,dhi) if d%2 and d%3]
    rows=model(ds,T,W,seed,X)
    json.dump(rows,open(sys.argv[7],'w'))
    print(len(ds),len(rows),max(r[-1] for r in rows))
