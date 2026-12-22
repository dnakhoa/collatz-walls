from census import *
import pickle
o=pickle.load(open('o48.pkl','rb'))
low=[r for r in o if 0<r[4]<0.2]
import collections
cnt=collections.Counter()
for t,a,q,E,Ec,F in sorted(low,key=lambda r:-r[4])[:40]:
    M=2**t-3**a; Lq=M//q; cs=[int(c) for c in S[(t,a)] if c>=Lq]
    ratios=sorted(c/Lq for c in cs)
    print(t,a,q,'L=',Lq,'Np=',len(cs),'Ec=%.3f'%Ec,'F=',F,'gcd',math.gcd(t,a),'k-range %.2f..%.2f'%(ratios[0],ratios[-1]))
# overall: distribution of floor(c/L) among passing necklaces in low triples
for t,a,q,E,Ec,F in low:
    M=2**t-3**a; Lq=M//q
    for c in S[(t,a)]:
        c=int(c)
        if c>=Lq: cnt[min(int(c/Lq),50)]+=1
print(sorted(cnt.items())[:20], 'tot',sum(cnt.values()))
