# Independent exact check of item 26 (pure Python ints, Fractions), n = 0 included.
from fractions import Fraction
import sys
def alive_state_ok(L, a): return 3**a > 2**L
def ballot_counts(Lmax):
    SB=[0]; cur={0:1}
    for t in range(1,Lmax+1):
        nxt={}
        for a,c in cur.items():
            for a2 in (a,a+1):
                if 3**a2>2**t: nxt[a2]=nxt.get(a2,0)+c
        cur=nxt; SB.append(sum(cur.values()))
    return SB
def test(K,j):
    Lp=K+j
    N={Lp:{a:1 for a in range(Lp+1) if 3**a>2**Lp}}
    for L in range(Lp-1,K-1,-1):
        N[L]={a:N[L+1].get(a,0)+N[L+1].get(a+1,0) for a in range(L+1) if 3**a>2**L}
    # weights nonnegative everywhere (including dead lower neighbour)
    for L in range(K+1,Lp+1):
        for a in range(L):
            if N[L].get(a+1,0)-N[L].get(a,0)<0: print("NEG weight",L,a); 
    # walk every n in [0,2^K), alive defined with s>=1
    states=[]
    for n in range(0,1<<K):
        y,a,ok=n,0,True
        for s in range(1,K+1):
            if y&1: y=(3*y+1)//2; a+=1
            else: y//=2
            if not 3**a>2**s: ok=False;break
        if ok: states.append((y,a))
    SB=ballot_counts(Lp)
    assert len(states)==SB[K]
    M0=Fraction(sum(N[K][a] for _,a in states),2**j)
    assert M0==Fraction(SB[Lp],2**j)
    rhs=Fraction(0); L=K
    for i in range(j):
        D={}
        new=[]
        for y,a in states:
            if y&1: D[a]=D.get(a,0)+1; y=(3*y+1)//2; a2=a+1
            else: D[a]=D.get(a,0)-1; y//=2; a2=a
            if 3**a2>2**(L+1): new.append((y,a2))
        for a,d in D.items():
            rhs+=Fraction(d,2)*Fraction(N[L+1].get(a+1,0)-N[L+1].get(a,0),2**(j-i-1))
        states=new; L+=1
    W=len(states)
    lhs=W-Fraction(SB[Lp],2**j)
    print(K,j,"W=",W,"model=",float(Fraction(SB[Lp],2**j)),"identity:",lhs==rhs)
for K,j in ((6,30),(9,47),(12,8),(13,60),(16,25)):
    test(K,j)
