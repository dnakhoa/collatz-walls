import sys, math, numpy as np
from collections import defaultdict
def factor(n):
    f={};d=2
    while d*d<=n:
        while n%d==0: f[d]=f.get(d,0)+1; n//=d
        d+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def divisors(n):
    ds=[1]
    for p,e in factor(n).items():
        ds=[d*p**k for d in ds for k in range(e+1)]
    return sorted(ds)
def phi(n):
    r=n
    for p in factor(n): r=r//p*(p-1)
    return r
def load(fn):
    D=defaultdict(list)
    for line in open(fn):
        t,a,c,w=line.split(); D[(int(t),int(a))].append((int(c),int(w)))
    return D
