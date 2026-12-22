import itertools
from functools import lru_cache
C=[("f>",">"),("t>","2>"),("f0","0f"),("f1","0t"),("f2","1f"),("t0","1t"),("t1","2f"),("t2","2t"),("<0","<t"),("<1","<ff"),("<2","<ft")]
SYS={"collatz":C,"minus_t":[r for r in C if r!=("t>","2>")],"3n-1":[("f>",">"),("t>","1>")]+C[2:]}
LET="ft012"
def term(s,filt):   # filt[a] in {'K','C','D'} keep / collapse / drop-argument (constant)
    out=[]
    for c in s:
        if c=='>': out.append('>'); return tuple(out)
        f=filt[c]
        if f=='C': continue
        if f=='D': out.append(c+'#'); return tuple(out)   # constant
        out.append(c)
    out.append('x'); return tuple(out)
def weak_orders(syms):
    n=len(syms)
    for rk in itertools.product(range(n),repeat=n):
        used=sorted(set(rk))
        if used!=list(range(len(used))): continue
        yield dict(zip(syms,rk))
def arity(a): return 0 if (a=='>' or a.endswith('#')) else 1
def mk(rank):
    @lru_cache(None)
    def gt(s,t):
        if s==('x',): return False
        if t==('x',): return 'x' in s
        f,g=s[0],t[0]; sa=s[1:] if arity(f) else (); ta=t[1:] if arity(g) else ()
        if sa and ge(sa,t): return True
        if rank[f]>rank[g]: return (not ta) or gt(s,ta)
        if rank[f]==rank[g] and arity(f)==arity(g) and ta:
            return gt(sa,ta)            # lex on the single argument; s>ta follows
        return False
    @lru_cache(None)
    def eq(s,t):
        if len(s)!=len(t): return False
        for a,b in zip(s,t):
            if a=='x' or b=='x':
                if a!=b: return False
            elif rank[a]!=rank[b] or arity(a)!=arity(b): return False
        return True
    def ge(s,t): return eq(s,t) or gt(s,t)
    return gt,ge
def search(rules):
    P=[(l[1:],r[1:]) for l,r in rules if l[0]=="<"]; R=[x for x in rules if x[0][0]!="<"]
    nsol=0; best=0; wit=None; hist={}
    for fl in itertools.product('KCD',repeat=5):
        filt=dict(zip(LET,fl))
        TR=[(term(l,filt),term(r,filt)) for l,r in R]; TP=[(term(l,filt),term(r,filt)) for l,r in P]
        syms=sorted({a for tl,tr in TR+TP for a in tl+tr if a!='x'})
        for rank in weak_orders(syms):
            # equivalence only within same arity
            if any(rank[a]==rank[b] and arity(a)!=arity(b) for a in syms for b in syms): continue
            gt,ge=mk(rank)
            if not all(ge(l,r) for l,r in TR): continue
            if not all(ge(l,r) for l,r in TP): continue
            k=sum(gt(l,r) for l,r in TP); nsol+=1; hist[k]=hist.get(k,0)+1
            if k>best: best=k; wit=(filt,rank)
    return nsol,best,wit,hist
for name in ("minus_t","3n-1","collatz"):
    print(name, search(SYS[name]))
