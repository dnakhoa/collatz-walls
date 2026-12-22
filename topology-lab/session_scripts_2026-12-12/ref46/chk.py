import pickle,math,numpy as np
from an import divisors,phi
SH=pickle.load(open('SH.pkl','rb')); rows=pickle.load(open('rows.pkl','rb'))
def adm(q,n):
    out=[];k=1
    while len(out)<n:
        if math.gcd(k,6*q)==1: out.append(k)
        k+=1
    return out
bad=0
for r in rows:
    if r['F']==0: continue
    C=SH[(r['t'],r['a'])]; L=r['L']; q=r['q']
    for row in C:
        c=int(row[0])
        if c%L==0 and math.gcd(c//L,q)==1:
            ks=[int(x)//L for x in row]
            assert all(int(x)%L==0 for x in row)
            A=adm(q,r['a'])
            okA=all(k>=A[i] for i,k in enumerate(ks)); okB=all(ks[i+1]-ks[i]>=2 for i in range(len(ks)-1))
            if not(okA and okB): bad+=1
print('hits violating',bad)
for r in rows:
    if r['F']>0 and r['Eb']<0.25: print(r['t'],r['a'],r['q'],'L',r['L'],'E1 %.3f Ea %.3f Eb %.3f F %d'%(r['E1'],r['Ea'],r['Eb'],r['F']))
