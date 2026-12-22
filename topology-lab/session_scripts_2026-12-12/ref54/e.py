import math
from math import comb
L3=math.log2(3)
H=lambda q: -(q*math.log2(q)+(1-q)*math.log2(1-q))
def tail(x,e):  # exact P(Bin(floor x,1/2) > (1/2+e)x)
    k=int(x); return sum(comb(k,j) for j in range(math.floor((0.5+e)*x)+1,k+1))/2**k
for e in (0.03,0.05,0.08,0.1,0.12):
    rho=(0.5+e)*L3; io=1-H(0.5+e)
    xs=[]; x=68/rho
    while x<1e6: xs.append(x); x/=rho
    ch=sum(2**(-io*x) for x in xs); ex=sum(tail(x,e) for x in xs if x<3000)
    print("eps %.2f rho %.4f iota %.5f 2^-68iota %.3f  sum Chernoff %.3f  sum exact tails %.3f  first term exact %.4f"%(e,rho,io,2**(-68*io),ch,ex,tail(xs[0],e)))
