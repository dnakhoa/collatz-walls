import itertools
AUX=[("f0","0f"),("f1","0t"),("f2","1f"),("t0","1t"),("t1","2f"),("t2","2t")]
P=[("0","t"),("1","ff"),("2","ft")]
SYS={"collatz":[("f>",">"),("t>","2>")]+AUX,"3nm1":[("f>",">"),("t>","1>")]+AUX,"ctrl":[("f>",">")]+AUX}
L="ft012"
def filt(s,F):
    syms=[]; tail='x'
    for c in s:
        if c=='>': tail='>'; break
        m=F[c]
        if m=='K': syms.append(c)
        elif m=='D': tail=c; break
    return (tuple(syms),tail)
def hasx(t): return t[1]=='x'
def usable(R,F):
    # usable rules wrt filter: rules of root of regarded subterms of pair rhs, closed
    rl={c:[r for r in R if r[0][0]==c] for c in 'ft'}
    res=set(); todo=[]
    def visit(s):
        for c in s:
            if c=='>': return
            if c in 'ft':
                for r in rl[c]:
                    if r not in res: res.add(r); todo.append(r[1])
            if F[c]=='D': return
    for l,r in P: visit(r)
    while todo: visit(todo.pop())
    return [r for r in R if r in res]
def run(name,R,use_usable,WMAX=3):
    found=[]
    for Fv in itertools.product("KCD",repeat=5):
        F=dict(zip(L,Fv))
        RR=usable(R,F) if use_usable else R
        rules=[(filt(l,F),filt(r,F)) for l,r in RR]
        pairs=[(filt(l,F),filt(r,F)) for l,r in P]
        if any(hasx(r) and not hasx(l) for l,r in rules+pairs): continue
        kept=[c for c in L if F[c]=='K']; consts=['>']+[c for c in L if F[c]=='D']
        syms=kept+consts
        for w0 in (1,2):
            for wk in itertools.product(range(WMAX+1),repeat=len(kept)):
                for wc in itertools.product(range(w0,w0+WMAX+1),repeat=len(consts)):
                    w=dict(zip(kept,wk)); w.update(zip(consts,wc))
                    def wt(t): return sum(w[c] for c in t[0])+(w0 if t[1]=='x' else w[t[1]])
                    # weight prefilter
                    if any(wt(l)<wt(r) for l,r in rules+pairs): continue
                    for perm in itertools.permutations(syms):
                        pr={c:i for i,c in enumerate(perm)}
                        zero=[c for c in kept if w[c]==0]
                        if len(zero)>1: break
                        if zero and pr[zero[0]]!=len(syms)-1: continue
                        def gt(s,t):
                            if hasx(t) and not hasx(s): return False
                            a,b=wt(s),wt(t)
                            if a!=b: return a>b
                            if t==((),'x'): return s!=t
                            if s==((),'x'): return False
                            hs=s[0][0] if s[0] else s[1]; ht=t[0][0] if t[0] else t[1]
                            if hs!=ht: return pr[hs]>pr[ht]
                            if not s[0]: return False
                            return gt((s[0][1:],s[1]),(t[0][1:],t[1]))
                        ge=lambda s,t: s==t or gt(s,t)
                        if all(ge(l,r) for l,r in rules+pairs):
                            ns=sum(gt(l,r) for l,r in pairs)
                            if ns: found.append((Fv,w0,w,perm,ns))
    return found
for name,R in SYS.items():
    for u in (False,True):
        f=run(name,R,u)
        print(name,"usable" if u else "all8",len(f), max([x[-1] for x in f],default=0), f[:2])
