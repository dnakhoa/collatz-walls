import sys, os
sys.argv[0]=sys.argv[0].replace("arcrev3.py","arcrev.py")
src=open(sys.argv[0]).read().split("def go")[0]
exec(src)
C=rt.COLLATZ_RULES; S=[(1,2),(2,2),(3,1),(2,3),(4,1),(3,2)]
for k,rule in enumerate(C):
    rules=[r for r in C if r!=rule]
    rv=[(l[::-1],r[::-1]) for l,r in rules]; P=[x for x in rv if x[0][0]==">"]; R=[x for x in rv if x[0][0]!=">"]
    log=[]; ok=True
    while P and ok:
        ok=False
        for d,b in S:
            st,strict,I,dt=round_(P,R,d,b,"o_%d_%d_%d_%d"%(k,len(P),d,b))
            if st=="SAT":
                log.append("%s at (%d,%d)"%(",".join(P[j][0][::-1]+"->"+P[j][1][::-1] for j in strict),d,b)); P=[p for j,p in enumerate(P) if j not in strict]; ok=True; break
            if st=="TIMEOUT": log.append("timeout(%d,%d)"%(d,b))
    print("without %-10s: %s | %s"%(rule[0]+"->"+rule[1], "ALL PAIRS REMOVED" if not P else "STUCK with %d pair(s)"%len(P), "; ".join(log)),flush=True)
