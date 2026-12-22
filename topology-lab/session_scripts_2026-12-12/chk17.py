import math, random
from scipy.integrate import quad
d=1-0.5*math.log2(3); g=math.log2(1.5)
K=d*math.log((d+g)/d); print("d,g,K",d,g,K, d/(d+g))
for b in [1-d,0.5,0.1,0.01]: print(b, K/math.log(1/b))
for a in [0.5,0.9,0.99]: b=1-d*a; print("a",a,"thr",K/math.log(1/b))
# integral check
def model(c,b):
    al=c/d; xb=(1-b)/d
    I1=quad(lambda x: math.log(1-d*x)*c*(1-d*x)**(al-1),0,xb)[0]
    # tail: P(W>w)=w^-(c/g); E ln W = g/c (numeric)
    EW=quad(lambda t: (c/g)*t*math.exp(-(c/g)*t),0,200)[0]
    return I1 + b**al*(math.log(b)+EW), (g*b**al - d*(1-b**al))/c
for c,b in [(0.3,0.1),(1.2,0.7925),(3,0.5),(0.06,0.01)]: print(c,b,model(c,b))
# MC: idealized chain, worst-case after x_beta; c=0.3, beta=0.1 (threshold 0.121)
def mc(c,b,L=4000,n=4000):
    xb=(1-b)/d; s=0
    for _ in range(n):
        l=float(L); t=0
        while True:
            x=t/L
            l = L*(1-d*x) if x<=xb else l+g
            t+=1
            if random.random()<c/l: break
        s+=math.log(l/L)
    return s/n, model(c,b)[1]
random.seed(1)
for c,b in [(0.3,0.1),(0.1,0.1),(1.3,0.7925)]: print("mc",c,b,mc(c,b))
