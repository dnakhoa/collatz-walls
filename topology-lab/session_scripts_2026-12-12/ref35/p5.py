def sig(n):
    x=n;t=0
    while True:
        t+=1; x=(3*x+1)//2 if x%2 else x//2
        if x<n: return t
from p4 import starts, tau
for n in starts: print(n, tau(n), sig(n))
