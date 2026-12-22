import sys, os
sys.path.insert(0, sys.argv[1]); import rewrite_termination as rt
rt.SCRATCH = sys.argv[2]; os.makedirs(os.path.join(rt.SCRATCH,"cnf"),exist_ok=True); T=int(sys.argv[3])
class Arc(rt.ArcticEncoder):
    def top(self, l, r, strict):                       # compare first rows only (top symbol is a row vector)
        c, d = self.c, self.d; Ml, Mr = self.interp(l), self.interp(r); lits=[]
        for j in range(d):
            (fa, va), (fb, vb) = Ml[0][j], Mr[0][j]
            if strict: lits.append(c.OR(c.AND(-fa, -fb), c.AND(fa, c.OR(-fb, c.gt(va, vb)))))
            else:      lits.append(c.OR(-fb, c.AND(fa, c.ge(va, vb))))
        return c.ANDN(lits)
def gt(x,y): return (x is None and y is None) or (x is not None and (y is None or x>y))
def ge(x,y): return y is None or (x is not None and x>=y)
def round_(P,R,d,b,tag):
    path=os.path.join(rt.SCRATCH,"cnf",tag+".cnf"); cnf=rt.CNF(path); enc=Arc(cnf, rt.alphabet_of(P+R), d, b); lits=[]
    for l,r in P: cnf.clause([enc.top(l,r,False)]); lits.append(enc.top(l,r,True))
    for l,r in R: cnf.clause([enc.weak(l,r)])
    cnf.clause(lits); cnf.finish(); st,model,dt=rt.run_solver(path,T,"kissat"); os.remove(path)
    if st!="SAT": return st,None,None,dt
    I=enc.decode(model); enc.crosscheck(model,I); strict=[]
    for k,(l,r) in enumerate(P):
        A,B=rt.arc_eval(I,l,d)[0],rt.arc_eval(I,r,d)[0]
        assert all(ge(x,y) for x,y in zip(A,B)); 
        if all(gt(x,y) for x,y in zip(A,B)): strict.append(k)
    for l,r in R: assert rt.rule_status("arctic",I,l,r,d)[0]
    assert strict and all(I[a]["M"][0][0] is not None for a in I)
    return st,strict,I,dt
def prove(name,rules,sizes):
    P=[x for x in rules if x[0][0]=="<"]; R=[x for x in rules if x[0][0]!="<"]
    while P:
        done=False
        for d,b in sizes:
            st,strict,I,dt=round_(P,R,d,b,"a_%s_%d_%d_%d"%(name,len(P),d,b))
            print("%s: %d pairs left, d=%d b=%d: %s (%.0fs)"%(name,len(P),d,b,st,dt),flush=True)
            if st=="SAT":
                print("    strict:",[P[k] for k in strict]," M:",{a:I[a]["M"] for a in I}); P=[p for k,p in enumerate(P) if k not in strict]; done=True; break
        if not done: print("   STUCK with",P); return
    print("   ALL PAIRS REMOVED")
C=rt.COLLATZ_RULES
prove("minus_t",[r for r in C if r!=("t>","2>")],[(1,1),(1,2),(2,1),(2,2)])
prove("3n-1",rt.THREE_N_MINUS_ONE_RULES,[(1,2),(2,1),(2,2),(3,1)])
prove("collatz",C,[(1,2),(1,3),(2,1),(2,2),(3,1),(2,3),(3,2),(4,1)])
