import sys, os
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','dp','arc.py')).read().split("def prove")[0]
exec(src)
# small non-terminating systems, pairs = rules headed by '<' (tuple symbol '<' read as first row)
tests = {
 "loop_ba": ([("<a","<ba")], [("b","")]),
 "swap_loop": ([("<ab","<ba")], [("ba","ab")]),
 "grow": ([("<a","<ca")], [("ca","a")]),
 "rot": ([("<ab","<b")], [("b","ab")]),
 # wrong-end test: pair would be strict if the string were read with '<' innermost
 "wrongend": ([("<a","<ab")], [("ab","a"), ("b","bb")]),
}
for name,(P,R) in tests.items():
    for d,b in [(1,3),(2,2),(3,1),(3,2)]:
        st,strict,I,dt=round_(P,R,d,b,"loop_%s_%d_%d"%(name,d,b))
        print(name,d,b,st,"%.1fs"%dt, I and {a:I[a]["M"] for a in I}, flush=True)
