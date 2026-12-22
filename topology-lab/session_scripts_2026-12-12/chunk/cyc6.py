import sys, os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'cyc3.py')).read().split("def rep(col,name):")[0])
hits=sorted([r for r in rows if r[5]],key=lambda r:r[4])
print("triples %d, with a cycle %d; smallest corrected expectations among those with a cycle (t,a,q,M/q,E',cycles):"%(len(rows),len(hits)))
for r in hits[:14]: print("  ",r[0],r[1],r[2],(2**r[0]-3**r[1])//r[2],round(r[4],4),r[5])
below=[r for r in rows if 0<r[4]<0.2]
print("triples with 0<E'<0.2: %d, expected %.1f, cycles %d"%(len(below),sum(r[4] for r in below),sum(r[5] for r in below)))
