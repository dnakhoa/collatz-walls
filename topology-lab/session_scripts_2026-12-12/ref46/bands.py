import pickle,math
rows=pickle.load(open('rows.pkl','rb'))
bands=[0,0.01,0.05,0.1,0.15,0.2,0.25,0.3,0.5,1,5,1e18]
def pois_le(k,lam): return sum(math.exp(-lam)*lam**i/math.factorial(i) for i in range(k+1))
for key in ('E1','Ea','Eb'):
    print('==',key)
    z=[r for r in rows if r[key]==0]; print(' zero',len(z),sum(r['F'] for r in z))
    for lo,hi in zip(bands,bands[1:]):
        s=[r for r in rows if r[key]>0 and lo<=r[key]<hi]
        print(' %g-%g'%(lo,hi),len(s),round(sum(r[key] for r in s),2),sum(r['F'] for r in s))
    s=[r for r in rows if r['E1']>0 and r['E1']<0.2]
    print(' old<0.2 triples: E1 %.2f %s %.2f F %d'%(sum(r['E1'] for r in s),key,sum(r[key] for r in s),sum(r['F'] for r in s)))
    s=[r for r in rows if 0<r[key]<0.2]; lam=sum(r[key] for r in s); F=sum(r['F'] for r in s)
    print(' own<0.2: n=%d E=%.2f F=%d P(<=F)=%.3f'%(len(s),lam,F,pois_le(F,lam)))
