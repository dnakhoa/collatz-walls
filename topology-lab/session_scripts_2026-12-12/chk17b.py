import math, numpy as np
from scipy.integrate import quad
d=1-0.5*math.log2(3); g=math.log2(1.5)
K=d*math.log((d+g)/d); print("d,g,K,d/(d+g)",d,g,K,d/(d+g))
for b in [1-d,0.5,0.1,0.01]: print("beta",b,"thr",K/math.log(1/b))
for a in [0.5,0.9,0.99]: b=1-d*a; print("a",a,"thr",K/math.log(1/b))
def closed(c,b): al=c/d; return (g*b**al-d*(1-b**al))/c
def numint(c,b):
    al=c/d; xb=(1-b)/d
    I1=quad(lambda x: math.log(1-d*x)*c*(1-d*x)**(al-1),0,xb)[0]
    return I1 + b**al*(math.log(b)+g/c)
rng=np.random.default_rng(1)
def mc(c,b,n=2_000_000):
    # cumulative hazard H; up to xb: H=-(c/d)ln(1-dx); after: from length b, hazard c/(b+g z): H=(c/g)ln(1+gz/b)
    E=rng.exponential(size=n); Hb=(c/d)*math.log(1/b)
    s=np.where(E<Hb, 1-np.exp(-E*d/c), 0.0)
    out=np.where(E<Hb, np.log(1-d*((1-np.exp(-E*d/c))/d)), math.log(b)+(E-Hb)*g/c)
    return out.mean()
for c,b in [(0.3,0.1),(0.1,0.1),(1.3,1-d),(0.06,0.01),(3,0.5)]:
    print(c,b,"closed",closed(c,b),"quad",numint(c,b),"mc",mc(c,b))
