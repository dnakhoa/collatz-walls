import numpy as np, math, sys
L2_3=math.log2(3)
def alive(a,s): return a*L2_3> s
def SK(K,sign):
    # residues n mod 2^K (n in [0,2^K)), with T^K(n) integer and a; keep alive at all steps 1..K
    n=np.arange(2**K,dtype=np.int64); x=n.copy(); a=np.zeros_like(n); ok=np.ones(len(n),bool)
    for s in range(1,K+1):
        odd=(x&1)==1
        x=np.where(odd,(3*x+sign)//2,x//2); a+=odd
        ok&= a*L2_3> s
    return x[ok],a[ok]
def gtab(K,j,a0,sign):
    y=np.arange(2**j,dtype=np.int64); x=y.copy(); a=np.full(len(y),a0); ok=np.ones(len(y),bool)
    for t in range(1,j+1):
        odd=(x&1)==1
        x=np.where(odd,(3*x+sign)//2,x//2); a+=odd
        ok&= a*L2_3> K+t
    return ok.astype(np.int64)
def blocks(K,j,sign):
    x,a=SK(K,sign); M=2**j
    W=np.zeros(M,np.int64); sp=0.0; sp2=0.0
    h=np.arange(M,dtype=np.int64)
    for av in np.unique(a):
        g=gtab(K,j,int(av),sign); p=g.mean()
        xs=x[a==av]; cnt=np.bincount(xs% M,minlength=M)
        sp+=cnt.sum()*p; sp2+=cnt.sum()*p*p
        # u-> sum_r cnt[r] g[(r+u)%M]
        corr=np.real(np.fft.ifft(np.conj(np.fft.fft(cnt))*np.fft.fft(g))).round().astype(np.int64)
        u=(pow(3,int(av),M)*h)%M
        # x of n0+2^K h = x0 + 3^a h ; need care: (x0+3^a h) mod M = r+u
        W+=corr[u]
    return W,sp,sp2
if __name__=="__main__":
    for K,j in [(6,18),(12,12),(18,6),(10,18),(14,14),(18,10),(22,6)]:
        W,sp,sp2=blocks(K,j,1); Wm,_,_=blocks(K,j,-1)
        m=W.mean(); v=W.var()
        print(K,j,'mean %.2f var/mean %.3f binom %.3f max %d W0+ %d W0- %d sortedsame %s'%(m,v/m,1-sp2/sp,W.max(),W[0],Wm[0],np.array_equal(np.sort(W),np.sort(Wm))))
