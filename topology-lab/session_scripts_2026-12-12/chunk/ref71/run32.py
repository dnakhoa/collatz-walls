import sys, os, json
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','dp','arc.py')).read().split("def prove")[0]
exec(src)
C=rt.COLLATZ_RULES
rules=[r for r in C if r!=("<2","<ft")]
rv=[(l[::-1],r[::-1]) for l,r in rules]
P=[x for x in rv if x[0][0]==">"]; R=[x for x in rv if x[0][0]!=">"]
print("P",P); print("R",R)
which=sys.argv[4]; d,b=int(sys.argv[5]),int(sys.argv[6])
PP=[p for p in P if p[0]==which] if which!="both" else P
st,strict,I,dt=round_(PP,R,d,b,"me_%s_%d_%d"%(which.replace('>','G'),d,b))
print(st,dt,strict)
if I:
    json.dump({"P":PP,"R":R,"I":{a:I[a]["M"] for a in I}},open("cert_%s_%d_%d.json"%(which.replace('>','G'),d,b),"w"))
    print({a:I[a]["M"] for a in I})
