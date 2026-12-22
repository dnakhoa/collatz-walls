import sys, os
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','dp','arc.py')).read().split("def prove")[0]
exec(src)

C=rt.COLLATZ_RULES
rules=[r for r in C if r!=("<2","<ft")]
P=[x for x in rules if x[0][0]=="<"]; R=[x for x in rules if x[0][0]!="<"]
print("P",P)
while P:
    done=False
    for d,b in [(1,2),(2,1),(2,2),(3,1),(2,3),(3,2)]:
        st,strict,I,dt=round_(P,R,d,b,"unrev_%d_%d_%d"%(len(P),d,b))
        print(len(P),d,b,st,"%.1f"%dt,flush=True)
        if st=="SAT":
            print("  strict",[P[k] for k in strict],I); P=[p for k,p in enumerate(P) if k not in strict]; done=True; break
    if not done: print("STUCK",P); break
else: print("ALL REMOVED")
