from fractions import Fraction
import math
# |S_L| exact lattice path count
Lmax=1300
S=[1]; cnt={0:1}  # cnt[a] = #words of length L alive, with a odd
def ok(a,s): return 3**a>2**s
for s in range(1,Lmax+1):
    new={}
    for a,c in cnt.items():
        for aa in (a,a+1):
            if ok(aa,s): new[aa]=new.get(aa,0)+c
    cnt=new; S.append(sum(cnt.values()))
def model(K,L): return Fraction(2**K*S[L],2**L) if L<=K else Fraction(S[L],2**(L-K))
def Lstar(K):
    L=1
    while model(K,L)>=1: L+=1
    return L
def LX(K):
    L=1
    while model(K,L)>=Fraction(1,K*K): L+=1
    return L
def tau(n):
    a=0;t=0;x=n
    while True:
        t+=1
        if x%2: a+=1; x=(3*x+1)//2
        else: x//=2
        if 3**a<2**t: return t
starts=[27,63728127,12235060455,898696369947,2081751768559,13179928405231,31835572457967,70665924117439,1008932249296231,180352746940718527,1236472189813512351,2602714556700227743,13371194527]
for n in starts:
    K=n.bit_length(); t=tau(n); ls=Lstar(K); lx=LX(K); m=float(model(K,t-1))
    print(n,K,t,ls,lx,'%.3g'%m,'margin %.1f'%(m*K*K),'tau/L* %.3f'%(t/ls),'LX-tau',lx-t, 'tau-L*',t-ls)
