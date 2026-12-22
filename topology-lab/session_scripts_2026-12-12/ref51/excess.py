import math
from lat import best_fraction, word, cval
for (t,a) in [(27,17),(65,41)]:
    M=2**t-3**a; w=word(t,a); mx=None
    for s0 in range(t):
        v=w[s0:]+w[:s0]; c=cval(v)
        for S in range(1,2*t+41):
            b=best_fraction(c,M,S,'gauss')
            if b is None: continue
            K,St,n,q=b
            e=St-K-t
            if mx is None or e>mx[0]: mx=(e,St,K,s0,n,q,c.bit_length(),M.bit_length(),round(math.log2(abs(n)*M+c*q),2))
    print((t,a),"max St-K-t =",mx[0],"example (St,K,rot,n,q,bits c,bits M, log2(|n|M+cq))",mx[1:])
