import math
from mpmath import mp, mpf, quad, inf, sqrt, exp, pi, log
ln2, ln3 = math.log(2), math.log(3)
th = ln3/ln2; mu = math.log(4/3)
def logp(k,a):
    if a<k or k<1: return -math.inf
    return math.lgamma(a)-math.lgamma(k)-math.lgamma(a-k+1)-a*ln2
def R_direct(L, closed=True):
    kc=L/mu; s=0.0
    for k in range(max(1,int(kc-60*math.sqrt(kc)-50)), int(kc+60*math.sqrt(kc)+50)):
        x=(L+k*ln3)/ln2
        for a in range(math.floor(x)-2, math.floor(x)+4):
            u=a*ln2-k*ln3-L
            ok = (0<=u<=ln2) if closed else (0<=u<ln2)
            if ok: s+=math.exp(logp(k,a))*2*math.exp(u)
    return s
def R_closed(L):
    kc=L/mu; s=0.0
    for k in range(max(1,int(kc-60*math.sqrt(kc)-50)), int(kc+60*math.sqrt(kc)+50)):
        x=L/ln2+k*th; f=x-math.floor(x)
        s+=math.exp(logp(k,math.ceil(x)))*2**(2-f)
    return s
for L in [320,640,1000.3,5000.7]:
    print(L, R_direct(L), R_closed(L), 2/mu)
# integer x_k case: closed window gives p(a)*2 + p(a+1)*4 ; formula gives p(a)*4
k=400; a=800
print("int case: closed window", math.exp(logp(k,a))*2+math.exp(logp(k+0,a+1))*4, " formula h(0)", 4*math.exp(logp(k,a)), " (0,log2] / floor+1:", 4*math.exp(logp(k,a+1)))
# ratios
k,a=1000,2037
print(math.exp(logp(k+1,a+1)-logp(k,a)), a/(2*k), math.exp(logp(k+1,a+2)-logp(k,a)), a*(a+1)/(4*k*(a+1-k)))
# LLT relative error
for L in [1e3,1e4,1e5,1e6]:
    k=int(L/mu); worst=0
    for d in range(-int(math.sqrt(L)*math.log(L)), int(math.sqrt(L)*math.log(L))+1, 7):
        a=2*k+d
        g=-0.5*math.log(4*math.pi*k)-d*d/(4*k)
        worst=max(worst, abs(math.expm1(logp(k,a)-g)))
    print("LLT", L, worst, worst/(math.log(L)**3/math.sqrt(L)))
# integral identity
mp.dps=30
for Lp,c in [(10,2-th),(500,2-th),(3,1.0),(0.5,0.7)]:
    c=mpf(c); f=lambda k: (4*pi*k)**-0.5*exp(-(Lp-c*k)**2/(4*k))
    v=quad(f,[0,Lp/c/4,Lp/c,4*Lp/c,inf]); print("int", Lp, float(c), v*c)
print("const", 2/(ln2*(2-th)), 2/mu)
