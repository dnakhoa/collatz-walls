import random, math, sys
random.seed(1)
c,a=3.0,0.9
def cycle(y):
    # y: point with B=1. apply label, run until next B=1
    L=y.bit_length(); J=int(a*math.log2(y)) if L<1000 else int(a*(L-1+math.log2(y>>(L-53))-52))
    u=random.getrandbits(J) if J>0 else 0
    y=(y>>1 if y%2==0 else (3*y+1)>>1)+2*u
    steps=1
    while True:
        Ly=y.bit_length()
        if random.random()<min(1,c/(Ly-1+1e-9)):
            return y,steps
        y=(y>>1 if y%2==0 else (3*y+1)>>1); steps+=1
for name,mk in [("random",lambda L: random.getrandbits(L)|(1<<(L-1))),("allones",lambda L:(1<<L)-1)]:
    L0=int(sys.argv[1]); tot=0;n=0;X=0;neg=0
    for k in range(int(sys.argv[2])):
        y=mk(L0)
        y2,st=cycle(y)
        r=math.log(y2.bit_length()/L0); tot+=r; n+=1; X+=st/L0
    print(name, "mean ln ratio",tot/n,"mean X",X/n)
