import math
from fractions import Fraction
l2,l3=math.log(2),math.log(3); mu=2*l2-l3; th=l3/l2
from decimal import Decimal, getcontext
getcontext().prec=60
# high-precision theta via mpmath-free series: use known value
TH=Decimal("1.584962500721156181453738943947816508759814407692481060455")
def dist(j):
    v=TH*j; return float(abs(v-v.to_integral_value()))
for j in [1,2,5,12,41,53,306,665,15601,31867,79335]:
    print(j, f"{dist(j):.3e}", f"amp={0.766/j:.2e}")
def env(L):
    s=0.0
    for j in range(1,200000):
        d=dist(j) if j<2000 or j in (15601,31867,79335,111202,190537) else 0.5
        s+= 0.766/j*math.exp(-2*math.pi**2*d*d*40.4*L)
    return s
for L in [1e1,1e2,1e3,1e4,1e5,1e6,1e7,1e8,1e9]:
    # only j<2000 and convergents beyond
    s=0.0
    for j in list(range(1,2000))+[15601,31867,79335,111202,190537]:
        d=dist(j); s+=0.766/j*math.exp(-2*math.pi**2*d*d*40.4*L)
    print(f"L={L:.0e} envelope(sum of |peak terms|)={s:.3e}  sqrtL*env={s*math.sqrt(L):.3f}")
