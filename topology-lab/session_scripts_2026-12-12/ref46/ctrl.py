import pickle,math,numpy as np
from an import divisors,phi
SH=pickle.load(open('SH.pkl','rb')); rows=pickle.load(open('rows.pkl','rb'))
def adm(q,n):
    out=[];k=1
    while len(out)<n:
        if math.gcd(k,6*q)==1: out.append(k)
        k+=1
    return np.array(out)
# item 8 size check: t<=24, q<=3000
r3=[r for r in rows if r['q']<=3000]; print('q<=3000 triples',len(r3),'E1 %.1f F %d'%(sum(r['E1'] for r in r3),sum(r['F'] for r in r3)))
for j in (1,2,3,4):
  tot=0; imp=0; totA=0
  for r in rows:
    if not (0<r['E1']<0.2): continue
    C=SH[(r['t'],r['a'])]; L=r['L']; q=r['q']
    c=C[:,0]+2*j
    h=(c>=L)&(c%L==0)
    for i in np.nonzero(h)[0]:
        k=int(c[i])//L
        if math.gcd(k,q)!=1: continue
        tot+=1
        A=adm(q,r['a'])
        if not np.all(C[i]>=A*L): imp+=1
  print('shift +%d: control hits in E1<0.2 triples'%(2*j),tot,'of which in necklaces failing packing (a):',imp)
# class splits under Ea
cls={'a<=3':lambda r:r['a']<=3,'a>=4,a/t<1/2':lambda r:r['a']>=4 and 2*r['a']<r['t'],'a/t>=1/2':lambda r:2*r['a']>=r['t'],'gcd=1':lambda r:math.gcd(r['t'],r['a'])==1,'gcd>1':lambda r:math.gcd(r['t'],r['a'])>1,'L<1000':lambda r:r['L']<1000,'L>=1000':lambda r:r['L']>=1000}
for n,f in cls.items():
    s=[r for r in rows if f(r) and 0<r['E1']<0.2]
    print(n,'E1 %.2f Ea %.2f F %d'%(sum(r['E1'] for r in s),sum(r['Ea'] for r in s),sum(r['F'] for r in s)))
s=[r for r in rows if 0.2<=r['E1']<1]; print('E1 0.2-1: E1 %.1f Ea %.1f F %d'%(sum(r['E1'] for r in s),sum(r['Ea'] for r in s),sum(r['F'] for r in s)))
