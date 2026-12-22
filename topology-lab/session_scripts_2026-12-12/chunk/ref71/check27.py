import json,sys
from arith import *
d=json.load(open(sys.argv[1]))
rules=[tuple(r) for r in d['rules']]
rem=list(range(len(rules)))
for rd in d['rounds']:
    print(rd['kind'],rd['dim'],rd['reversed'],rd['removed'])
    if rd['kind']=='natural':
        D=rd['dim']; I=rd['interpretation']
        assert all(I[a]['M'][0][0]>=1 for a in I)
        def nw(s):
            M=[[int(i==j) for j in range(D)] for i in range(D)]; v=[0]*D
            for a in s:
                A=I[a]['M']; va=I[a]['v']
                v=[sum(M[i][k]*va[k] for k in range(D))+v[i] for i in range(D)]
                M=[[sum(M[i][k]*A[k][j] for k in range(D)) for j in range(D)] for i in range(D)]
            return M,v
        for k in rem:
            l,r=rules[k]
            if rd['reversed']: l,r=l[::-1],r[::-1]
            (Ml,vl),(Mr,vr)=nw(l),nw(r)
            assert all(Ml[i][j]>=Mr[i][j] for i in range(D) for j in range(D)) and all(vl[i]>=vr[i] for i in range(D)),k
            if k in rd['removed']: assert vl[0]>vr[0],k
        rem=[k for k in rem if k not in rd['removed']]; continue
    I={a:v['M'] for a,v in rd['interpretation'].items()}; D=rd['dim']
    assert all(I[a][0][0] is not None for a in I)
    for k in rem:
        l,r=rules[k]
        if rd['reversed']: l,r=l[::-1],r[::-1]
        Ml,Mr=word(I,l,D),word(I,r,D)
        w=all(ge(Ml[i][j],Mr[i][j]) for i in range(D) for j in range(D))
        s=all(gg(Ml[i][j],Mr[i][j]) for i in range(D) for j in range(D))
        assert w,(k,)
        if k in rd['removed']: assert s,(k,)
    rem=[k for k in rem if k not in rd['removed']]
print('remaining',rem)
