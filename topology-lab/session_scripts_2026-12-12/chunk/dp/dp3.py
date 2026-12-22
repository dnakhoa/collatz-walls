import sys, os
src=open(sys.argv[0].replace("dp3.py","dp.py")).read().split("def round_")[0]
exec(src)
T=int(sys.argv[3])
rules=rt.COLLATZ_RULES; P=[x for x in rules if x[0][0]=="<"]; R=[x for x in rules if x[0][0]!="<"]
def run(d,b,cond):
    path=os.path.join(rt.SCRATCH,"cnf","c_%d_%d_%d.cnf"%(d,b,cond)); cnf=rt.CNF(path)
    enc=DPEnc(cnf, rt.alphabet_of(P+R), d, b); lits=[]
    for l,r in P: cnf.clause([enc.weak(l,r)]); lits.append(enc.strict(l,r))
    for l,r in R: cnf.clause([enc.weak(l,r)])
    cnf.clause(lits)
    if cond: cnf.clause([-enc.weak("t>","1>")])          # necessary condition of Section 69
    cnf.finish(); st,model,dt=rt.run_solver(path,T,"kissat"); os.remove(path)
    print("d=%d b=%d condition=%s: %s (%.0fs)"%(d,b,bool(cond),st,dt),flush=True)
    if st=="SAT": print(enc.decode(model))
run(2,2,0); run(2,2,1); run(2,3,1); run(4,1,1); run(3,2,1)
