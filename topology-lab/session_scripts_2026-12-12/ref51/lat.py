import math, sys
from sec51 import word,cval,survive
def gauss(b1,b2):
    n2=lambda v:v[0]*v[0]+v[1]*v[1]
    if n2(b1)>n2(b2): b1,b2=b2,b1
    while True:
        d=b1[0]*b1[0]+b1[1]*b1[1]
        mu=(b1[0]*b2[0]+b1[1]*b2[1])
        k=(2*mu+d)//(2*d)  # round
        b2=(b2[0]-k*b1[0],b2[1]-k*b1[1])
        if n2(b2)>=n2(b1): return b1,b2
        b1,b2=b2,b1
def v2(x):
    return (x & -x).bit_length()-1
def best_fraction(c,M,S,cands_mode):
    rhoS=c*pow(M,-1,1<<S)%(1<<S)
    b1,b2=gauss((1<<S,0),(rhoS,1))
    g=math.gcd(c,M); cr,Mr=c//g,M//g
    if cands_mode=='gauss':
        combos=[(1,0),(0,1),(1,1),(1,-1)]
    else:
        n1=math.isqrt(b1[0]**2+b1[1]**2) or 1; nb2=math.isqrt(b2[0]**2+b2[1]**2)+1
        B=min(4*nb2//n1+4,200)
        combos=[(k1,k2) for k2 in range(-4,5) for k1 in range(-B,B+1)]
    best=None
    for k1,k2 in combos:
        n=k1*b1[0]+k2*b2[0]; q=k1*b1[1]+k2*b2[1]
        if q<0: n,q=-n,-q
        if q==0 or q%2==0 or n==0: continue
        gg=math.gcd(n,q); n//=gg; q//=gg
        if n*Mr==cr*q: continue
        K=max(abs(n).bit_length(),q.bit_length())
        St=v2(n*M-c*q)
        if best is None or K<best[0] or (K==best[0] and St>best[1]): best=(K,St,n,q)
    return best
if __name__=="__main__":
 for (t,a) in [(27,17),(65,41)]:
     M=2**t-3**a; w=word(t,a)
     for mode in ('gauss','exh'):
         top=None; top10=None; topmin=None; bound_viol=0
         for s0 in range(t):
             v=w[s0:]+w[:s0]; c=cval(v)
             for S in range(1,2*t+41):
                 b=best_fraction(c,M,S,mode)
                 if b is None: continue
                 K,St,n,q=b
                 if St>K+t+1: bound_viol+=1
                 r=St/K
                 rec=(round(r,3),St,K,s0,n,q)
                 if top is None or r>top[0]: top=rec
                 if K>=10 and (top10 is None or r>top10[0]): top10=rec
                 if s0==0 and (topmin is None or r>topmin[0]): topmin=rec
         print((t,a),mode,"max S/K",top,"| K>=10:",top10,"| min-walk rotation only:",topmin,"| cases S>K+t+1:",bound_viol,flush=True)
