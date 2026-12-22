import sys, os
sys.argv[0]=sys.argv[0].replace("arcrev2.py","arcrev.py")
src=open(sys.argv[0]).read().split("C=rt.COLLATZ_RULES")[0]
exec(src)
C=rt.COLLATZ_RULES
rv=[(l[::-1],r[::-1]) for l,r in C]; P=[x for x in rv if x[0][0]==">"]; R=[x for x in rv if x[0][0]!=">"]
for d,b in [(5,1),(3,3),(4,2),(6,1)]:
    st,strict,I,dt=round_(P,R,d,b,"big_%d_%d"%(d,b)); print("collatz reversed arctic d=%d b=%d: %s (%.0fs)"%(d,b,st,dt),flush=True)
    if st=="SAT": print([P[k] for k in strict],{a:I[a]["M"] for a in I})
