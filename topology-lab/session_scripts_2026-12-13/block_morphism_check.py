# Thue-Morse u (2-uniform), block morphism W with equal length and equal ones; word W(u).
from fractions import Fraction
import sys
def run(W, N=600):
    u=[0]
    while len(u)<2*N: u=[c for a in u for c in ((0,1) if a==0 else (1,0))]
    w=[int(c) for a in u for c in W[a]]; wl=w[:2*N]; w=w[:N]
    # 2-adic xi with parity word w: -3 xi = sum over ones of 2^i/3^{h_i}
    M=1<<N; inv3=pow(3,-1,M); s=0; mu=1
    for i,b in enumerate(w):
        if b: s=(s+mu)%M; mu=mu*2*inv3%M
        else: mu=mu*2%M
    xi=(-s*inv3)%M
    # block identity: sum = sum_a kappa_a g_a(t), t = 2^L/3^O
    L=len(W[0]); O=W[0].count('1'); t=pow(2,L,M)*pow(inv3,O,M)%M
    kap=[]
    for a in (0,1):
        k=0; m=1
        for c in W[a]:
            if c=='1': k=(k+m)%M; m=m*2*inv3%M
            else: m=m*2%M
        kap.append(k)
    s2=0; tk=1
    for k in range(N//L):
        s2=(s2+kap[u[k]]*tk)%M; tk=tk*t%M
    Mb=1<<(N//L*L)
    print(" block identity mod 2^%d:"%(N//L*L), s%Mb==s2%Mb)
    # rational reconstruction
    r0,r1,t0,t1=M,xi,0,1
    while r1.bit_length()>N//2: q=r0//r1; r0,r1=r1,r0-q*r1; t0,t1=t1,t0-q*t1
    if t1%2==0: print(" even denominator: no candidate"); return
    x=Fraction(r1,t1); bad=None
    for i in range(2*N):
        b=x.numerator&1
        if i<2*N and b!=wl[i]: bad=i;break
        x=(3*x+1)/2 if b else x/2
    print(" candidate bits %d/%d; first mismatch at letter %s"%(r1.bit_length(),abs(t1).bit_length(),bad))
for W in (("110","011"),("1101","0111"),("10","01"),("100","001")):
    print("W =",W,"L=%d O=%d"%(len(W[0]),W[0].count('1')), "supercritical" if 3**W[0].count('1')>2**len(W[0]) else "subcritical"); run(W)
