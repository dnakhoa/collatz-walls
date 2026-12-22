import itertools,sys
B=int(sys.argv[1]); V=range(2**B)
C=[("f>",">"),("t>","2>"),("f0","0f"),("f1","0t"),("f2","1f"),("t0","1t"),("t1","2f"),("t2","2t")]
P=[("0","t"),("1","ff"),("2","ft")]
sysname=sys.argv[2]
if sysname=="3n-1": C=[("f>",">"),("t>","1>")]+C[2:]
if sysname=="minus_t": C=[r for r in C if r!=("t>","2>")]
def ev(I,s):
    m,v=1,0
    for a in reversed(s): am,av=I[a]; m,v=am*m,am*v+av
    return m,v
order="ft012>"
rules_by=[]
for i in range(len(order)):
    known=set(order[:i+1])
    rules_by.append([r for r in C+P if set(r[0]+r[1])<=known and not set(r[0]+r[1])<=set(order[:i])])
best=0; cnt=0
def rec(i,I):
    global best,cnt
    if i==len(order):
        cnt+=1
        k=sum(ev(I,l)[1]>ev(I,r)[1] for l,r in P); best=max(best,k); return
    for mv in itertools.product(V,V):
        I[order[i]]=mv
        ok=True
        for l,r in rules_by[i]:
            a,b=ev(I,l),ev(I,r)
            if a[0]<b[0] or a[1]<b[1]: ok=False;break
        if ok: rec(i+1,I)
    del I[order[i]]
rec(0,{})
print(sysname,"d=1 b=%d"%B,"weakly compatible",cnt,"max strict pairs",best)
