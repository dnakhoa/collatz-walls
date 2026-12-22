from census import *
import pickle
for inc in (False,True):
    o=census(24,10**6,inc)
    print('incM',inc,len(o),round(sum(r[4] for r in o),1),sum(r[5] for r in o))
    bands=[0,0.01,0.05,0.1,0.15,0.2,0.25,0.3,0.5,1,5,1e18]
    s=[r for r in o if r[4]==0]; print('  zero',len(s),sum(r[5] for r in s))
    for lo,hi in zip(bands,bands[1:]):
        s=[r for r in o if r[4]>0 and lo<=r[4]<hi]; print('  corr',lo,hi,len(s),round(sum(r[4] for r in s),2),sum(r[5] for r in s))
    s=[r for r in o if 0<r[4]<0.2]; print(' below0.2',len(s),round(sum(r[4] for r in s),2),sum(r[5] for r in s),[r for r in s if r[5]])
    if not inc: pickle.dump(o,open('o48.pkl','wb'))
o=census(26 if False else 24,3000,False)
