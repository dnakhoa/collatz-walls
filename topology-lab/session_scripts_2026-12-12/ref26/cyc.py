from itertools import product
def T(n): return n//2 if n%2==0 else (3*n+1)//2
cyc=set()
for t in range(1,17):
    for w in product((0,1),repeat=t):
        a=sum(w); C=0; k=0
        # C_w: T^t(n) = (3^a n + C)/2^t ; build by iterating affine map
        num_a,num_c,den=1,0,1  # T^s(n) = (num_a n + num_c)/den
        for b in w:
            if b: num_a*=3; num_c=3*num_c+den
            den*=2
        D=den-num_a
        if num_c % D==0:
            n=num_c//D
            # verify parity word and period
            x=n; ok=True
            for b in w:
                if x%2!=b: ok=False;break
                x=T(x)
            if ok and x==n:
                orb=[n];x=T(n)
                while x!=n: orb.append(x);x=T(x)
                cyc.add((min(orb),len(orb),sum(v%2 for v in orb)))
print(sorted(cyc))
# words giving -17 cycle at (11,7)
