import sys, os, time
sys.path.insert(0, sys.argv[1]); import rewrite_termination as rt
rt.SCRATCH = sys.argv[2]; os.makedirs(os.path.join(rt.SCRATCH,"cnf"),exist_ok=True)
class DPEnc(rt.NaturalEncoder):
    def __init__(self, cnf, alphabet, d, b):
        self.c, self.d, self.b = cnf, d, b; self.base = {}
        for a in alphabet:
            M = [[cnf.vars(b) for _ in range(d)] for _ in range(d)]; v = [cnf.vars(b) for _ in range(d)]
            self.base[a] = (M, v)                    # no (M_a)_11 >= 1: weak monotonicity only
        self.memo = {}
def round_(P, R, d, b, timeout, tag):
    path = os.path.join(rt.SCRATCH,"cnf",tag+".cnf"); cnf = rt.CNF(path)
    enc = DPEnc(cnf, rt.alphabet_of(P+R), d, b); lits=[]
    for l,r in P: cnf.clause([enc.weak(l,r)]); lits.append(enc.strict(l,r))
    for l,r in R: cnf.clause([enc.weak(l,r)])
    cnf.clause(lits); cnf.finish()
    st, model, dt = rt.run_solver(path, timeout, "kissat"); os.remove(path)
    if st != "SAT": return st, None, None, dt
    I = enc.decode(model); enc.crosscheck(model, I)
    for l,r in P+R: assert rt.rule_status("natural", I, l, r, d)[0]
    strict=[k for k,(l,r) in enumerate(P) if rt.rule_status("natural", I, l, r, d)[1]]; assert strict
    return st, strict, I, dt
def prove(name, rules, sizes, timeout):
    P=[x for x in rules if x[0][0]=="<"]; R=[x for x in rules if x[0][0]!="<"]
    print(name, "pairs", P)
    while P:
        done=False
        for d,b in sizes:
            st, strict, I, dt = round_(P,R,d,b,timeout,"%s_%d_%d_%d"%(name,len(P),d,b))
            print("   %d pairs left, d=%d b=%d: %s (%.1fs)"%(len(P),d,b,st,dt), flush=True)
            if st=="SAT":
                print("      strict:", [P[k] for k in strict]); print("      interp:", I)
                P=[p for k,p in enumerate(P) if k not in strict]; done=True; break
        if not done: print("   STUCK with", P); return False
    print("   ALL PAIRS REMOVED"); return True
sizes=[(1,2),(1,4),(2,1),(2,2),(2,3),(3,1),(3,2),(4,1),(3,3),(4,2),(5,1)]
T=int(sys.argv[3])
# control that must succeed: the system without the dynamic rule t> -> 2>  (certified terminating in Section 27)
prove("minus_t", [r for r in rt.COLLATZ_RULES if r!=("t>","2>")], sizes, T)
# control that must fail: 3n-1
prove("3n-1", rt.THREE_N_MINUS_ONE_RULES, sizes[:8], T)
prove("collatz", rt.COLLATZ_RULES, sizes, T)
