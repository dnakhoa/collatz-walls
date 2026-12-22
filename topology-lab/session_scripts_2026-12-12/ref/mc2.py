import random, math
l2,l3=math.log(2),math.log(3); mu=2*l2-l3
random.seed(7)
for L in (20.0, 37.3):
    K=int(L/mu + 9*math.sqrt(40.4*L)) ; tot=0.0; tot2=0.0; W=30000
    for _ in range(W):
        S=0.0; s=0.0
        for k in range(K):
            a=1
            while random.random()<0.5: a+=1
            S += a*l2 - l3
            u=S-L
            if 0<=u<l2: s+=2*math.exp(u)
        tot+=s; tot2+=s*s
    m=tot/W; se=math.sqrt(tot2/W-m*m)/math.sqrt(W)
    print("MC R(%.1f)=%.4f +- %.4f  (K=%d)  2/mu=%.4f" % (L, m, se, K, 2/mu))
