import pickle,math
rows=pickle.load(open('rows.pkl','rb'))
h=[r for r in rows if r['F']>0]
print('min uniform E with hit',min((r['Euni'],r['t'],r['a'],r['q']) for r in h))
print('min corrected E with hit',min((r['E1'],r['t'],r['a'],r['q']) for r in h))
print('min Ea with hit',min((r['Ea'],r['t'],r['a'],r['q']) for r in h))
s=[r for r in rows if r['q']<=3000 and 0<r['E1']<0.2]
print('q<=3000 E1<0.2: n',len(s),'E1 %.2f Ea %.2f F %d'%(sum(r['E1'] for r in s),sum(r['Ea'] for r in s),sum(r['F'] for r in s)))
s=[r for r in rows if r['q']<=3000 and 0<r['Ea']<0.2]
print('q<=3000 own Ea<0.2: n',len(s),'Ea %.2f F %d'%(sum(r['Ea'] for r in s),sum(r['F'] for r in s)))
# uniform-model sum over shapes at q=1
from math import comb, log2
for t in (40,100,400,1000):
    am=max(a for a in range(t) if 3**a<2**t)
    s=sum(comb(t,a)/t/(2**t-3**a) for a in range(1,am))
    print('t',t,'sum_{a<amax} N/M = %.4g'%s,' 1/t=%.4g'%(1/t))
D=0.05004
for t in (100,200,300,400,1000):
    m=max(comb(t,a)/t for a in range(t) if 3**a<2**t); print('t',t,'log2 max_a N =%.1f'%log2(m),'(1-D)t=%.1f'%((1-D)*t))
th=1-(-(log2(3)**-1)*log2(1/log2(3))-(1-1/log2(3))*log2(1-1/log2(3))); print('1-H(log3 2)=',th)
f=lambda t:13.3*log2(t)-D*t
lo,hi=1000,10000
for _ in range(60):
    mid=(lo+hi)/2
    if f(mid)>0: lo=mid
    else: hi=mid
print('crossover t=%.0f; at 4300: 13.3log2t=%.1f Dt=%.1f'%(lo,13.3*log2(4300),D*4300))
g=lambda t:13.3*log2(t)-D*t+log2(5)
lo,hi=1000,10000
for _ in range(60):
    mid=(lo+hi)/2
    if g(mid)>0: lo=mid
    else: hi=mid
print('t where t^13.3 2^-Dt < 1/5: %.0f'%lo)
