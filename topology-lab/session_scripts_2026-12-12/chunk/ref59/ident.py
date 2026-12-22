from fractions import Fraction as Fr
import random
random.seed(1)
def aff(w):  # apply letters left to right: '1' -> (3x+1)/2, '0' -> x/2 ; returns (mult, add) with F(x)=mult*x+add
    m,a=Fr(1),Fr(0)
    for c in w:
        if c=='1': m,a=m*Fr(3,2),(3*a+1)/Fr(2)
        else: m,a=m/2,a/2
    return m,a
def fix(w):
    m,a=aff(w); return a/(1-m)
bad1=bad2=0; ints=0; tot=0; maxbnd=[]
for _ in range(12000):
    v=''.join(random.choice('01') for _ in range(random.randint(1,7)))
    u=''.join(random.choice('01') for _ in range(random.randint(1,8)))
    m=random.randint(1,30)
    lv,cv=aff(v)
    if lv==1: continue
    rho=fix(v)
    # convention A: u applied first, then v^m; x = start point
    x=fix(u+v*m)
    mu,du=aff(u); Fu=mu*x+du
    if x-rho != lv**m*(Fu-rho): bad1+=1
    # convention B: v^m first then u, x start point
    y=fix(v*m+u)
    if y-rho != lv**m*(mu*y+du-rho): bad2+=1
    tot+=1
    if lv<1 and x.denominator==1 and x!=rho:
        ints+=1
        Q=rho.denominator
        import math
        b=math.log(Q*abs(Fu-rho))/math.log(1/lv)
        maxbnd.append((m,round(b,2),u,v,x))
print(tot,'convA fails',bad1,'convB fails',bad2,'int x (any sign)',ints)
print(maxbnd[:20])
# boundedness of F_u(x_m): converge to F_u(rho)
u,v='1101','10'  # v: lambda 3/4
mu,du=aff(u);rho=fix(v)
for m in [1,5,10,20,40,80]:
    x=fix(u+v*m); print(m,float(mu*x+du), float(mu*rho+du))
# lambda>1: negative integer cycles in u v^m? check -1 family: v='1' rho=-1; u fixes -1? u='1'
for u,v in [('1','1'),('10','1'),('110','1'),('1','110'),('0','1')]:
    out=[]
    for m in range(1,40):
        x=fix(u+v*m)
        if x.denominator==1: out.append((m,int(x)))
    print(u,v,aff(v)[0],out[:10])
