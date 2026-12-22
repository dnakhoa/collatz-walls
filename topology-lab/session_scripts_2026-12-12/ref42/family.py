import numpy as np, math
from zrun import taus, F
for K,js in [(26,[100,109]),(24,[100])]:
    n,a0,tau=taus(K); J=max(js)+1
    Fs={int(b):F(K,int(b),J) for b in np.unique(a0)}
    fam=n%4096; fams=np.unique(fam)
    for j in js:
        Fj=np.array([Fs[int(b)][j] for b in a0],dtype=object)
        alive=tau>K+j
        W=[];M=[]
        for f in fams:
            s=fam==f; W.append(int(alive[s].sum())); M.append(float(sum(Fj[s]))/2**j)
        W=np.array(W);M=np.array(M)
        tot=(W.sum()-M.sum())/math.sqrt(M.sum())
        for cut in (0,5):
            ok=M>=cut if cut else M>0
            z=(W[ok]-M[ok])/np.sqrt(M[ok])
            print(f"K={K} j={j} families {fams.size} used {ok.sum()} (m>={cut}) z_total={tot:.2f} mean z={z.mean():.3f} (SE {1/math.sqrt(ok.sum()):.3f}) mean z^2={np.mean(z*z):.2f} max|z|={np.abs(z).max():.2f}")
# chain-length statistics in S_K
from core import lift_SK
for K in (24,28):
    n,y,a=lift_SK(K); st=set(n.tolist())
    L=[]
    for x in n.tolist():
        T=(3*x+1)//2
        if T in st: continue   # x not a chain top
        l=1
        while x%3==2: x=(2*x-1)//3; l+=1
        L.append(l)
    L=np.array(L); print("K",K,"chains",L.size,"share of |S_K| %.3f"%(L.size/n.size),"E[L]=%.3f E[L^2]/E[L]=%.3f"%(L.mean(),(L*L).mean()/L.mean()), "tops with T(x)>=2^K: %.3f of S_K"%(np.mean((3*n+1)//2>=2**K)))
