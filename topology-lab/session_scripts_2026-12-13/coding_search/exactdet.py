import sympy as sp, search as s
from classify import detA_poly
cases=[([[0,2],[3,1],[3,0],[1,2]],[0,0,0,1]),([[0,1,3,2],[0,2,3,0],[3,1,0,2],[3,2,3,0]],[0,1,0,1]),([[0,2,1],[2,1,3],[2,3,3],[0,2,3]],[0,1,1,0])]
for sig,pi in cases:
    d=len(sig); l=len(sig[0])
    P,z=detA_poly(sig)
    M=sp.Matrix([[sig[a].count(b) for b in range(d)] for a in range(d)])
    print(sig,pi,'eig',M.eigenvals(),'det poly terms',len(P.terms()))
    v=sp.Matrix(pi); out=[]
    for k in range(5):
        if k: v=M*v
        pt={z[i]:sp.Integer(2)**(l**k)/sp.Integer(3)**int(v[i]) for i in range(d)}
        out.append(P.as_expr().subs(pt)==0)
    u=s.fixed_word(sig,3000); w=[pi[a] for a in u]
    print('  exact zero at k=0..4:',out,' pi(u) ev.periodic:',s.ev_periodic(w,1000,400))
