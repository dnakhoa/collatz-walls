import sys
sys.setrecursionlimit(100000)
AUX=[("f0","0f"),("f1","0t"),("f2","1f"),("t0","1t"),("t1","2f"),("t2","2t")]
B=[("<0","<t"),("<1","<ff"),("<2","<ft")]
SYS={"3nm1":[("f>",">"),("t>","1>")]+AUX+B,"collatz":[("f>",">"),("t>","2>")]+AUX+B}
def val(s):
    v=1
    for c in s[1:-1]:
        v = 2*v+(c=='t') if c in 'ft' else 3*v+int(c)
    return v
def succ(s,R):
    for i,(l,r) in enumerate(R):
        j=s.find(l)
        while j!=-1:
            yield i,s[:j]+r+s[j+len(l):]
            j=s.find(l,j+1)
def bin_(n): return '<'+''.join('t' if b=='1' else 'f' for b in bin(n)[3:])+'>'
import networkx as nx
for name in ["3nm1","collatz"]:
    R=SYS[name]
    starts=[5,17] if name=="3nm1" else [1]
    for st in starts:
        G=nx.DiGraph(); seen={bin_(st)}; stack=[bin_(st)]
        while stack:
            s=stack.pop()
            for i,t in succ(s,R):
                G.add_edge(s,t,rule=i)
                if t not in seen: seen.add(t); stack.append(t)
        used=set()
        for comp in nx.strongly_connected_components(G):
            if len(comp)>1:
                for a,b,d in G.subgraph(comp).edges(data=True): used.add(R[d['rule']])
        print(name,st,len(seen),"rules on cycles:",sorted(u for u in used if u[0][0]=='<'), "values", sorted({val(s) for s in seen})[:20])
