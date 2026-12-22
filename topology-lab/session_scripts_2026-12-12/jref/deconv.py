# Exact (truncated at total TM) joint law of (X_k mod 3^N, t), iid Geom(2) letters, Tao's F_k.
import numpy as np, itertools
TM=70
def law(k,N):
    mod=3**N; inv2=pow(2,-1,mod)
    P=np.zeros((mod,TM+1)); P[0,0]=1.0   # k=0: X=0,t=0
    for j in range(k):   # append form X_{j+1}=2^{-g}(3X_j+1)
        Q=np.zeros_like(P)
        xs=np.arange(mod)
        for g in range(1,TM+1):
            ig=pow(inv2,g,mod); y=((3*xs+1)*ig)%mod
            np.add.at(Q,(y,slice(g,None)),P[:,:TM+1-g]*2.0**-g)
        P=Q
    return P
def osc(P,N,m0):   # l1 distance of law (mod 3^N, t) to fibre average over 3^m0
    mod=3**N; r=np.arange(mod)%3**m0
    avg=np.zeros((3**m0,P.shape[1]))
    np.add.at(avg,r,P); avg/=3**(N-m0)
    return np.abs(P-avg[r]).sum()
m0=1
print("k  D_k(0)  D_k(1)  3*D_{k+1}(0)  D_k(2)  9*D_{k+2}(0) 3*D_{k+1}(1)")
for k in range(1,7):
    D0=osc(law(k,k),k,m0); D1=osc(law(k,k+1),k+1,m0); D0n=osc(law(k+1,k+1),k+1,m0)
    D2=osc(law(k,k+2),k+2,m0); D0nn=osc(law(k+2,k+2),k+2,m0); D1n=osc(law(k+1,k+2),k+2,m0)
    print(k, "%.4g %.4g %.4g %.4g %.4g %.4g"%(D0,D1,3*D0n,D2,9*D0nn,3*D1n), D1<=3*D0n+1e-12, D2<=3*D1n+1e-12)
# exact identity E_k f = E_{k+1} g, g(y,t')=2f(y-3^k 2^{-t'},t'-1)-f(y-3^k 2^{-t'},t'), random f, a=1
rng=np.random.default_rng(1)
for k in [2,4]:
    N=k+1; mod=3**N; Pk=law(k,N); Pk1=law(k+1,N)
    f=rng.uniform(-1,1,(mod,TM+2))
    Ef=(Pk*f[:,:TM+1]).sum()
    g=np.zeros((mod,TM+1)); ys=np.arange(mod)
    for tp in range(1,TM+1):
        s=(ys-3**k*pow(pow(2,tp,mod),-1,mod))%mod
        g[:,tp]=2*f[s,tp-1]-f[s,tp]
    print("identity k=%d:"%k, Ef, (Pk1*g).sum(), "max|g|",abs(g).max())
    # character version: chi nontrivial on 3^k Z, w(r,t) with r mod 3^m0
    xi=1; chi=np.exp(2j*np.pi*xi*ys/mod); w=rng.uniform(-1,1,(3,TM+2))
    lhs=(Pk*chi[:,None]*w[ys%3][:,:TM+1]).sum()
    th=np.array([np.exp(2j*np.pi*xi*(3**k*pow(pow(2,t,mod),-1,mod)%mod)/mod) for t in range(TM+1)])
    V=np.zeros((3,TM+1),complex); V[:,1:]=2*w[:,:TM]-w[:,1:TM+1]
    W=V/th[None,:]
    rhs=(Pk1*chi[:,None]*W[ys%3]).sum()
    print("  char identity:",abs(lhs-rhs))
