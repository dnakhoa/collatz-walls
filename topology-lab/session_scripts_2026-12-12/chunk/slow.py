from fractions import Fraction
import math
L3=math.log2(3)
def alive_counts(lmax):
    cur={0:1}; out=[1]
    for s in range(1,lmax+1):
        nx={}
        for a,c in cur.items():
            for b in (a,a+1):
                if 3**b > 2**s: nx[b]=nx.get(b,0)+c
        cur=nx; out.append(sum(cur.values()))
    return out
AL=alive_counts(14000)
def limit(K):
    for L in range(K,14001):
        if AL[L]*K*K < 2**(L-K): return L
def build(t,a,j):
    # balanced word, rotated so that the walk a_s*log2(3)-s has its minimum at the start
    e=[((s+1)*a)//t-(s*a)//t for s in range(t)]
    best=None
    for r in range(t):
        w=e[r:]+e[:r]; A=0; mn=0.0
        for s in range(1,t):
            A+=w[s-1]; mn=min(mn,A*L3-s)
        if best is None or mn>best[0]: best=(mn,w)
    w=best[1]; M=2**t-3**a
    c=0; aa=0
    for s in range(t):
        if w[s]: c=3*c+2**s
    # c built as sum 3^(a-1-i) 2^(t_i): recompute directly
    pos=[s for s in range(t) if w[s]]; c=sum(3**(a-1-i)*2**pos[i] for i in range(a))
    x=Fraction(c,M)
    assert w[0]==1
    for _ in range(j): x=(2*x-1)/3            # j odd steps before the cycle
    return x, best[0]
def survive(x):
    n,q=x.numerator,x.denominator; m=n; a=0; s=0
    while True:
        s+=1
        if m&1: m=(3*m+q)//2; a+=1
        else: m//=2
        if 3**a < 2**s: return s-1
print("shape (t,a) | odd steps prepended j | q bits, n bits, K | survival | X' limit L(K) | 3 divides q")
for t,a in ((27,17),(65,41),(485,306)):
    for j in (1,2,3):
        x,dip=build(t,a,j)
        if x<=0 or x.denominator%2==0: continue
        K=max(x.numerator.bit_length(),x.denominator.bit_length())
        sv=survive(x); L=limit(K)
        print((t,a),j,"|",x.denominator.bit_length(),x.numerator.bit_length(),K,"|",sv,"|",L,"| violates" if sv>L else "| holds","| eps=%.5f bits per period"%(t-a*L3))
