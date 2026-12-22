from census import *
for inc in (True,False):
    o=census(24,500,inc)
    print('incM',inc,len(o),round(sum(r[3] for r in o),1),sum(r[5] for r in o))
    bands=[0,0.05,0.2,1,5,1e9]
    for lo,hi in zip(bands,bands[1:]):
        s=[r for r in o if lo<=r[3]<hi]; print(' uni',lo,hi,len(s),round(sum(r[3] for r in s),2),sum(r[5] for r in s))
    o=[r for r in o if r[0]<=22]
    print(' corr t<=22',len(o),round(sum(r[4] for r in o),1),sum(r[5] for r in o))
    s=[r for r in o if r[4]==0]; print('  zero',len(s),sum(r[5] for r in s))
    for lo,hi in zip(bands,bands[1:]):
        s=[r for r in o if lo<r[4]<hi or (lo==0 and 0<r[4]<hi)]; s=[r for r in o if r[4]>0 and lo<=r[4]<hi]; print('  corr',lo,hi,len(s),round(sum(r[4] for r in s),2),sum(r[5] for r in s))
