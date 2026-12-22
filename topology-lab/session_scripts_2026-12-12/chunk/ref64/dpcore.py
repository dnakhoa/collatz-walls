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
for name,rules in (("collatz",rt.COLLATZ_RULES),("minus_t",[r for r in rt.COLLATZ_RULES if r!=("t>","2>")])):
    P=[x for x in rules if x[0][0]=="<"]; R=[x for x in rules if x[0][0]!="<"]
    for d,b in ((1,2),(2,1)):
        st,strict,I,dt=round_(P,R,d,b,20,"ref_%s_%d_%d"%(name,d,b)); print(name,d,b,st,strict,"%.1fs"%dt)
