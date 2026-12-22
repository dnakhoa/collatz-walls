from common import *
for K in [10,16]:
    row=[]
    for q in [1,5,7,11,13]:
        best=(-1,None)
        for n in range(1,1<<K):
            s,_=lastalive(n,q)
            if s>best[0]: best=(s,n)
        row.append((q,best))
    print(K,Lof(K),row)
# cycle through 187 for q=5
m=187; cyc=[m]
while True:
    m = (3*m+5)//2 if m&1 else m//2
    if m==187: break
    cyc.append(m)
print(len(cyc), sum(c&1 for c in cyc), min(cyc), 3**17/2**27)
m=171; seen=[]
for i in range(60):
    seen.append(m); m=(3*m+5)//2 if m&1 else m//2
print(seen[:40], [i for i,v in enumerate(seen) if v in set(cyc)][:3])
