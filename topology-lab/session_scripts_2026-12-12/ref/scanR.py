import math, random
l2, l3 = math.log(2), math.log(3); mu = 2*l2 - l3; C = 2/mu
lg = math.lgamma
def R(L, width=9.0):
    k0 = L/mu; sd = math.sqrt(2*k0)*l2/mu + 5
    s = 0.0
    for k in range(max(1, int(k0 - width*sd)), int(k0 + width*sd) + 2):
        t = math.ceil((L + k*l3)/l2 - 1e-12)
        if t < k: continue
        s += math.exp(lg(t) - lg(k) - lg(t-k+1) - L - k*l3)
    return 2*s
for L in [320, 640, 1000.3]: print("check", L, R(L))
random.seed(1)
print("decade  max|R-2/mu|  argmaxL  rms  max*sqrt(L)")
for lo, nr, ng in [(1e1,300,200),(1e2,300,200),(1e3,300,200),(1e4,150,100),(1e5,60,40),(1e6,12,8)]:
    Ls = [lo*(1+9*random.random()) for _ in range(nr)] + [2*lo + 3*l2*i/ng for i in range(ng)]
    e = [R(L)-C for L in Ls]
    i = max(range(len(e)), key=lambda j: abs(e[j]))
    rms = math.sqrt(sum(v*v for v in e)/len(e))
    print(f"{lo:8.0e} {abs(e[i]):.3e} {Ls[i]:12.2f} {rms:.3e} {abs(e[i])*math.sqrt(Ls[i]):.3f}", flush=True)
