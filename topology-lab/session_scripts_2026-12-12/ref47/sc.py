from mpmath import mp, mpf, log
mp.dps=60
def sigc(n, cap=10**6):
    a=0; t=0; p3=1; p2=1
    while t<cap:
        if n&1: n=(3*n+1)//2; a+=1; p3*=3
        else: n//=2
        t+=1; p2*=2
        if p3<p2: return t
    return None
for k in (68,70,100,150):
    n=2**k-1
    print(k, sigc(n), float(mpf(n)**(mpf(1)/15)))
# continued fraction convergents of log2 3
x=log(3)/log(2)
cf=[];y=x
for i in range(25):
    a=int(mp.floor(y)); cf.append(a); y=1/(y-a)
print(cf)
p0,q0,p1,q1=1,0,cf[0],1
conv=[(p1,q1)]
for a in cf[1:]:
    p0,q0,p1,q1=p1,q1,a*p1+p0,a*q1+q0; conv.append((p1,q1))
def nstar(t):
    a=int(mp.floor(t*log(2)/log(3)))
    while 3**a>=2**t if t<200 else False: a-=1
    return (mpf(a)/2)/(mp.power(2,t)/mp.power(3,a)-1), a
for p,q in conv:
    if p>1 and p<3e11:
        ns,a=nstar(p)
        print(p,q,'upper' if mpf(p)/q>x else 'lower', a==q, float(mp.log(ns,2)))
print('log2(630138897)*15 =', float(15*mp.log(630138897,2)))
print('rate 1-H(log3 2)=', float(1-( -(log(2)/log(3))*mp.log(log(2)/log(3),2) - (1-log(2)/log(3))*mp.log(1-log(2)/log(3),2))))
