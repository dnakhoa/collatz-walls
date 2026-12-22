import sys, runpy
sys.argv=[sys.argv[0]]+sys.argv[1:]
src=open(sys.argv[0].replace("dp2.py","dp.py")).read().split("sizes=[")[0]
exec(src)
T=int(sys.argv[3])
rules=rt.COLLATZ_RULES; P=[x for x in rules if x[0][0]=="<"]; R=[x for x in rules if x[0][0]!="<"]
for d,b in [(2,3),(4,1),(3,2)]:
    st,strict,I,dt=round_(P,R,d,b,T,"long_%d_%d"%(d,b)); print("collatz d=%d b=%d: %s (%.0fs)"%(d,b,st,dt),flush=True)
    if st=="SAT": print(strict,I)
