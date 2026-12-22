import math
L=math.log2(3)
def H(p): return -p*math.log2(p)-(1-p)*math.log2(1-p)
def D(p): return 1-H(p)  # bits, vs 1/2
alpha=1/L
print('P_t rate D(log_3 2)=',D(alpha),' 1/D=',1/D(alpha))
print('typical time', 1/((1-L/2)), 'mean step', (L-1-1)/2)
def beta(c):
    # mean step > -1/c  <=> B > (1-1/c)/L
    p=(1-1/c)/L
    return c*D(p) if p>0.5 else 0
from scipy.optimize import brentq
for b in (0.085,0.16,1.0):
    print(b, brentq(lambda c: beta(c)-b, 4.83, 200))
for c in (8.68,10.69,28.9): print(c,beta(c))
