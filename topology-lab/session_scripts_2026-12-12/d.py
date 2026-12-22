import numpy as np
rng=np.random.default_rng(0); n=2_000_000; d=np.zeros(n)
for t in range(400):
    o=rng.random(n)<0.5; d=np.where(o,(3*d+1)/2,d/2)
for D in [2,5,10,30,100,300,1000]:
    p=(d>D).mean(); print(D,p,round(p*D,3))
