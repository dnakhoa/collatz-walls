import mpmath as mp
mp.mp.dps=60
from fractions import Fraction
for (t,a) in [(2,1),(5,3),(8,5),(11,7),(27,17)]:
    b=mp.mpf(3)**(mp.mpf(a)/t)
    P=mp.mpf(1)
    for j in range(t):
        P*= (2-mp.exp(2j*mp.pi*j/t)*b)
    print((t,a),mp.nstr(mp.re(P),12),mp.nstr(mp.im(P),3),2**t-3**a)
def words(t,a):
    # balanced (Christoffel) word: letter k is 1 iff floor((k+1)a/t)-floor(k a/t)==1 ; all rotations
    w=''.join('1' if ((k+1)*a)//t-(k*a)//t else '0' for k in range(t))
    return [w[i:]+w[:i] for i in range(t)]
for (t,a) in [(5,3),(8,5),(27,17)]:
    M=2**t-3**a
    b=mp.mpf(3)**(mp.mpf(a)/t)
    seen=set()
    for w in words(t,a):
        if w in seen: continue
        seen.add(w)
        pos=[i for i,c in enumerate(w) if c=='1']
        cw=sum(3**(a-1-i)*2**p for i,p in enumerate(pos))
        vals=[];N=mp.mpc(1);Nq=mp.mpc(1)
        for j in range(t):
            z=mp.exp(2j*mp.pi*j/t)*b
            q=sum(3**(a-1-i)*z**p for i,p in enumerate(pos))
            N*=q; vals.append(abs(q/(2-z)))
        print((t,a),w,'cw%M',cw%M,'real',mp.nstr(vals[0],4),'others min/max',mp.nstr(min(vals[1:]),3),mp.nstr(max(vals[1:]),3),'log2|N(Q)|',mp.nstr(mp.log(abs(N),2),5),'log2|M|',mp.nstr(mp.log(abs(M),2),4))
