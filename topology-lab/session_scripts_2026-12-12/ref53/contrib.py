from math import comb, gcd
import collections
ds=[d for d in range(501,621,2) if d%3]
def phi(n):
    return sum(1 for k in range(1,n+1) if gcd(k,n)==1)
h=collections.defaultdict(float); top=[]
for d in ds:
    ph=phi(d)
    for t in range(151,301):
        for a in range(1,t):
            M=2**t-3**a
            if M<=0: break
            if M%d==0:
                b=comb(t,a)/t*ph/M; r=t/a
                h[round(r,1)]+=b; top.append((b,d,t,a))
print(sorted(h.items()))
top.sort(reverse=True); print(top[:5], sum(x[0] for x in top))
