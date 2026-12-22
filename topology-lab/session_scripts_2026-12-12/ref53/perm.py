import collections, math, numpy as np, random
cyc=collections.defaultdict(list)
for line in open('c300.txt'):
    d,t,a,mn,mx,n0=map(int,line.split()); cyc[d].append(t)
ds=[d for d in range(5,4000,2) if d%3]
def H(k): return sum(1/i for i in range(1,k+1))
def V(k): return sum(1/i-1/i**2 for i in range(1,k+1))
rng=np.random.default_rng(0)
def sim_perm(k):  # cycle lengths of uniform random permutation of k points via stick breaking (Chinese restaurant)
    L=[];r=k
    while r>0:
        c=int(rng.integers(1,r+1)); L.append(c); r-=c
    return L
for lo,hi in [(125,1000),(1000,4000)]:
    sel=[d for d in ds if lo<=d<hi]
    N=np.array([len(cyc[d]) for d in sel]); k=np.array([sum(cyc[d]) for d in sel])
    EN=np.array([H(x) for x in k]); VN=np.array([V(x) for x in k])
    lr=np.array([max(cyc[d])/sum(cyc[d]) for d in sel])
    z=(N.sum()-EN.sum())/math.sqrt(VN.sum())
    print(f"{lo}-{hi}: obs cycles mean {N.mean():.2f}, perm-pred given k {EN.mean():.2f}; z={z:.1f}; obs var(N-EN)={np.var(N-EN):.1f} vs pred {VN.mean():.1f}; longest/k mean {lr.mean():.3f} (GD 0.624); frac d with 1 cycle {np.mean(N==1):.3f} pred {np.mean([1/x for x in k]):.3f}")
# simulate uniform random map with n chosen: cyclic points & cycles
def rmap(n):
    f=rng.integers(0,n,n); 
    # find cyclic points: iterate f n times on all? use standard: points in image of f^m for large m
    x=np.arange(n)
    for _ in range(int(3*math.sqrt(n))+50): x=f[x]
    cyc=np.unique(x)
    seen=set();cnt=0;lens=[]
    for c in cyc:
        if c in seen: continue
        L=0;y=c
        while y not in seen: seen.add(y);y=f[y];L+=1
        cnt+=1;lens.append(L)
    return cnt,sum(lens),max(lens)
for n in [3000*62]:
    S=[rmap(n) for _ in range(150)]
    a=np.array(S); print("uniform random map n=",n,"cycles mean",a[:,0].mean(),"var",a[:,0].var(),"cyclic mean",a[:,1].mean(),"CV",a[:,1].std()/a[:,1].mean(),"longest/cyclic",a[:,2].mean()/a[:,1].mean())
