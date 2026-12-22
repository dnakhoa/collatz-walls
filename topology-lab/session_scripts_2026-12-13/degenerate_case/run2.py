from rank_on_S import *
import random
sig, pi = EX['ii (02,31,30,12) pi=0001']
d=len(sig); l=len(sig[0]); M=incidence(sig); q=torsion_q(M)
rng=random.Random(5)
for cls in range(q):
    w, r = random_point_on_S(M, pi, q, cls, l, rng)
    g = series_on_curve(sig, w, 400)
    es=list(range(4,17,2))
    N=[relations_dim(g, list(range(d+1)), e, 400) for e in es]
    print('ii class',cls,'e',es,'N',N,'incr/2',[(N[i+1]-N[i])/2 for i in range(len(N)-1)])
bases('i_r0 (01,20,20) pi=001',[2])
bases('i_r2 (01,03,03,21) pi=1110',[3])
bases('ii (02,31,30,12) pi=0001',[3,3])
bases('iii (011,013,031,032) pi=0001',[3])
