import itertools, sys
C=[("f>",">"),("t>","2>"),("f0","0f"),("f1","0t"),("f2","1f"),("t0","1t"),("t1","2f"),("t2","2t"),("<0","<t"),("<1","<ff"),("<2","<ft")]
SYS={"collatz":C,"minus_t":[r for r in C if r!=("t>","2>")],"3n-1":[("f>",">"),("t>","1>")]+C[2:]}
LET="ft012"
def term(s,keep):                      # drop leading '<', erase collapsed letters, end with constant '>' or variable 'x'
    body=[c for c in s if c in keep]
    return tuple(body)+(('>',) if s.endswith('>') else ('x',))
def mk(rank):
    from functools import lru_cache
    @lru_cache(None)
    def gt(s,t):
        if s[0]=='x': return False
        if t[0]=='x': return len(s)>1 and s[-1]=='x'
        if s[0]=='>':  return False                      # constant: minimal among ground forms unless precedence says otherwise
        s1=s[1:]
        if ge(s1,t): return True
        if t[0]=='>': return rank[s[0]]>rank['>'] 
        if rank[s[0]]>rank[t[0]]: return gt(s,t[1:])
        if rank[s[0]]==rank[t[0]]: return gt(s1,t[1:])
        return False
    def ge(s,t):
        if len(s)==len(t) and s[-1]==t[-1] and all(rank[a]==rank[b] for a,b in zip(s[:-1],t[:-1])): return True
        return gt(s,t)
    return gt,ge
def search(rules):
    P=[(l[1:],r[1:]) for l,r in rules if l[0]=="<"]; R=[x for x in rules if x[0][0]!="<"]
    best=0; wit=None; nsol=0
    for m in range(32):
        keep={LET[i] for i in range(5) if m>>i&1}; ks=sorted(keep)
        for rk in itertools.product(range(len(ks)+1),repeat=len(ks)):
            for rc in range(0,len(ks)+2):
                rank=dict(zip(ks,[2*v+1 for v in rk])); rank['>']=2*rc       # constant never equivalent to a unary symbol
                gt,ge=mk(rank)
                if not all(ge(term(l,keep),term(r,keep)) for l,r in R): continue
                if not all(ge(term(l,keep),term(r,keep)) for l,r in P): continue
                k=sum(gt(term(l,keep),term(r,keep)) for l,r in P)
                nsol+=1
                if k>best: best=k; wit=(ks,dict(rank))
    return nsol,best,wit
for name in ("minus_t","3n-1","collatz"):
    n,b,w=search(SYS[name]); print("%-8s: weakly compatible (filter, precedence) choices %d; most pairs strict at once %d; witness %s"%(name,n,b,w))
