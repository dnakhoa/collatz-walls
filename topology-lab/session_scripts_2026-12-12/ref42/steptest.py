import numpy as np
from stepterms import run
rng=np.random.default_rng(7)
for K,j in [(20,60),(22,78),(24,100),(26,109),(26,60),(24,140)]:
    run(K,j,label="full ")
    run(K,j,subset=lambda n:n%3!=2,label="A    ")
    for s in range(2):
        run(K,j,subset=lambda n:rng.random(n.size)<2/3,label="rand ")
