import cmath, math
from fractions import Fraction
# (1) expansion check
def e(x): return cmath.exp(2j*math.pi*x)
for b in [3,5]:
    q=3**b
    c=[2/(q*(1+e(-xi/q))) for xi in range(q)]
    err=max(abs(sum(c[xi]*e(xi*x/q) for xi in range(q))-(-1)**x) for x in range(q))
    err2=max(abs(abs(c[xi])-1/(q*abs(math.cos(math.pi*xi/q)))) for xi in range(q))
    print(b,err,err2)
# weight by exact valuation v
b=12;q=3**b
W={}
for xi in range(1,q):
    v=0;t=xi
    while t%3==0: t//=3;v+=1
    W[v]=W.get(v,0)+1/(q*abs(math.cos(math.pi*xi/q)))
for v in range(6): print('v',v,round(W[v],4),'b3^-v',round(b*3**-v,4),'(b-v)3^-v*2ln3/pi',round((b-v)*3**-v*2*math.log(3)/math.pi,4))
print('total',sum(W.values()), 'log q',math.log(q))
# x(w) claim: T^m(n_w) < 3^b and == C_w 2^-m mod 3^b
def T(n): return n//2 if n%2==0 else (3*n+1)//2
bad=0;tot=0
for m in range(1,17):
    for n in range(2**m):
        x=n;b=0;C=0
        for i in range(m):
            if x%2: b+=1; C=3*C+2**i
            x=T(x)
        q=3**b
        # C_w = sum 3^{b-1-k} 2^{p_k}
        tot+=1
        if not (0<=x<q and x%q==(C*pow(2,-m,q))%q and (3**b*n+C)==x*2**m): bad+=1
print('x(w) check words',tot,'bad',bad)
