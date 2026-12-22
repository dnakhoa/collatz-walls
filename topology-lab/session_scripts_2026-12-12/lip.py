import numpy as np
def build(j):
    n=1<<j; s=np.arange(n,dtype=np.int64); nx=[]
    for a in (0,1):
        x=s+(a<<j); t=np.where(x&1,(3*x+1)>>1,x>>1); nx.append((t%n,(t+2)%n))
    return nx,(s&1).astype(float)
def gplus(nx,r,h,p):
    v=r+h
    return (np.maximum((1-p)*v[nx[0][0]]+p*v[nx[0][1]],(1-p)*v[nx[1][0]]+p*v[nx[1][1]])-h)
def solve(j,p,iters=4000,tol=2e-9):
    nx,r=build(j); h=np.zeros(1<<j)
    for _ in range(iters):
        new=gplus(nx,r,h,p)+h; d=new-h; h=new-new[0]
        if d.max()-d.min()<tol: break
    return nx,r,h
for j,p in ((10,0.13),(16,0.09),(20,0.08)):
    nx,r,h=solve(j,p)
    v=r+h; S=max(np.abs(v[nx[a][1]]-v[nx[a][0]]).max() for a in (0,1))
    hi=gplus(nx,r,h,p).max(); worst=-1
    for pp in np.linspace(max(0,p-0.02),p+0.02,41):
        worst=max(worst, gplus(nx,r,h,pp).max()-(hi+abs(pp-p)*S))
    print(j,p,"hi",hi,"slope",S,"max|h|",np.abs(h).max(),"max violation of Lipschitz bound",worst)
