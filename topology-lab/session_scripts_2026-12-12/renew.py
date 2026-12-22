import math
mu=math.log(4/3); l2=math.log(2); l3=math.log(3)
def R(L):
    s=0.0
    for k in range(1,int(3*L/mu)+50):
        # t with t*l2 - k*l3 - L in [0,l2)
        t=math.ceil((L+k*l3)/l2 - 1e-12)
        if t<k: continue
        lg=math.lgamma(t)-math.lgamma(k)-math.lgamma(t-k+1)
        s+=2*math.exp(-L - k*l3 + lg + t*l2 - t*l2)  # 2^t * 2^-t cancel
    return s
print("2/mu=",2/mu)
for L in [5,10,20,40,80,160,320,640,1000.3]:
    print(L, R(L), R(L+0.37))
