import os, sys, numpy as np, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
import quenched_bit_lab as Q, depth_game_deep as D
worst = 0
for j in (2,3,4,5,6,7,10,14):
    for p in (0.0, 0.03, 0.07, 0.12, 0.25, 0.5):
        for iters in (1, 2, 7, 4000):
            a = Q.depth_game(np, j, p, iters=iters, tol=2e-9, with_slope=True)
            b = D.gain(j, p, np.float64, iters=iters, tol=2e-9, with_slope=True)
            d = max(abs(x-y) for x,y in zip(a,b)); worst = max(worst, d)
            if d > 1e-12: print("DIFF", j, p, iters, a, b)
        if j in (6,10,14) and p in (0.07,0.12,0.25):
            print(j, p, "ref", a, "deep", b)
print("max abs diff", worst)
# default settings (deep tol 2e-8, iters 3000) vs reference defaults
for j in (6,10,14):
    for p in (0.07, 0.1):
        print("defaults", j, p, Q.depth_game(np,j,p,with_slope=True), D.gain(j,p,np.float64,with_slope=True))
