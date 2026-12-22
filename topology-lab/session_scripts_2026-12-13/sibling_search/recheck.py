import sys
sys.argv=['x']
exec(open('search.py').read().split("rng = random.Random")[0])
import random
rng = random.Random(20261213)
cases = [gen(rng) for _ in range(200)]
for idx in (16, 19):
    d,l,sig,pi = cases[idx]
    w = word(sig, pi, 60000)
    # check eventual periodicity on 60000 letters with period <= 20000, preperiod <= 20000
    n=len(w); found=None
    for p in range(1, 20001):
        i=n-p-1
        while i>=0 and w[i]==w[i+p]: i-=1
        if i+1 <= 20000: found=(p,i+1); break
    print(idx, sig, pi, 'eventually periodic on 60000 letters:', found)
