import sys, os
src=open(sys.argv[0].replace("rev.py","dp.py")).read().split("def prove")[0]
exec(src)
T=int(sys.argv[3])
def go(name, rules, sizes):
    rv=[(l[::-1],r[::-1]) for l,r in rules]
    P=[x for x in rv if x[0][0]==">"]; R=[x for x in rv if x[0][0]!=">"]
    print(name,"pairs",P,flush=True)
    while P:
        done=False
        for d,b in sizes:
            st,strict,I,dt=round_(P,R,d,b,T,"r_%s_%d_%d_%d"%(name,len(P),d,b))
            print("   %d pairs left, d=%d b=%d: %s (%.0fs)"%(len(P),d,b,st,dt),flush=True)
            if st=="SAT":
                print("      strict:",[P[k] for k in strict],I); P=[p for k,p in enumerate(P) if k not in strict]; done=True; break
        if not done: print("   STUCK with",P); return
    print("   ALL PAIRS REMOVED")
C=rt.COLLATZ_RULES
S=[(1,2),(1,4),(2,1),(2,2),(3,1),(2,3),(3,2),(4,1)]
go("minus_<2",[r for r in C if r!=("<2","<ft")],S)
go("minus_t",[r for r in C if r!=("t>","2>")],S[:4])
go("3n-1",rt.THREE_N_MINUS_ONE_RULES,S[:5])
go("collatz",C,S)
