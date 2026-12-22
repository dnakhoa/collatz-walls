# Points 1-3: digit identity, dictionary (exact counts), one-gap step.
import itertools, collections, random
def T(n): return (3*n+1)//2 if n%2 else n//2
def word(n,J):
    bits=[];x=n
    for _ in range(J): bits.append(x%2); x=T(x)
    return bits,x
def gaps_from_bits(bits):
    J=len(bits); pos=[i for i,b in enumerate(bits) if b]
    return [ (pos[i+1] if i+1<len(pos) else J)-pos[i] for i in range(len(pos))], (pos[0] if pos else J)
def F(gaps,mod):  # Tao (1.5): sum_m 3^{k-m} 2^{-a_[m,k]}, a_1 first in time
    k=len(gaps); inv2=pow(2,-1,mod); s=0
    for m in range(k):
        s+= pow(3,k-1-m,mod)*pow(inv2,sum(gaps[m:]),mod)
    return s%mod
bad=0; tot=0
for J in range(1,15):
    A=3
    cnt=collections.Counter()
    for n in range(2**J):
        bits,y=word(n,J); k=sum(bits); g,z=gaps_from_bits(bits)
        assert z+sum(g)==J
        c=2**J*y-3**k*n
        mod=3**(k+A); X=(c*pow(2,-J,mod))%mod
        tot+=1
        if X!=F(g,mod): bad+=1
        if y!=X%3**k: bad+=1
        for a in range(1,A+1):
            u=(X//3**k)%3**a
            if n%3**a != (-(2**J)*u)%3**a: bad+=1
        cnt[(k,X)]+=1
    # dictionary: count of n with (k, X mod 3^{k+A}) = #gap tuples with sum t<=J, k gaps, offset X (k=0: one tuple, t=0)
    cnt2=collections.Counter()
    for k in range(0,J+1):
        mod=3**(k+A)
        # compositions of t into k positive parts, t<=J
        def comps(t,k):
            if k==0:
                if t==0: yield ()
                return
            for f in range(1,t-k+2):
                for r in comps(t-f,k-1): yield (f,)+r
        for t in range(k,J+1):
            for g in comps(t,k):
                cnt2[(k,F(list(g),mod))]+=1
    if cnt!=cnt2: print("dictionary mismatch at J",J); bad+=1
print("cases",tot,"failures",bad)
# one-gap step (prepend earliest-in-time gap) and law equality with append form
mod=3**12; bad=0
for _ in range(3000):
    k=random.randint(0,9); g=[random.randint(1,6) for _ in range(k)]; a0=random.randint(1,6); t=sum(g)
    if F([a0]+g,mod)!=(F(g,mod)+3**k*pow(pow(2,a0+t,mod),-1,mod))%mod: bad+=1
    if F(g+[a0],mod)!=(pow(pow(2,a0,mod),-1,mod)*(3*F(g,mod)+1))%mod: bad+=1
print("one-gap failures",bad)
