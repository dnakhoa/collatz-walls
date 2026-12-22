import sys, os
here=os.path.dirname(os.path.abspath(sys.argv[0]))
src=open(os.path.join(here,"arc.py")).read().split("def prove")[0]
exec(src)
C=rt.COLLATZ_RULES
def one(tag,rules,top,d,b):
    P=[x for x in rules if x[0][0]==top]; R=[x for x in rules if x[0][0]!=top]
    st,strict,I,dt=round_(P,R,d,b,"q_%s_%d_%d"%(tag,d,b)); print("%s d=%d b=%d: %s (%.0fs)"%(tag,d,b,st,dt),flush=True)
    if st=="SAT": print("   strict:",[P[k] for k in strict],{a:I[a]["M"] for a in I})
rv=[(l[::-1],r[::-1]) for l,r in C]
one("reversed",rv,">",2,4); one("unreversed",C,"<",2,4); one("reversed",rv,">",3,4); one("unreversed",C,"<",3,3)
