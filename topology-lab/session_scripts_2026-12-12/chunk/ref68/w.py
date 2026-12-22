import itertools
from fractions import Fraction
AUX=[("f0","0f"),("f1","0t"),("f2","1f"),("t0","1t"),("t1","2f"),("t2","2t")]
P=[("0","t"),("1","ff"),("2","ft")]
SYS={"collatz":[("f",""),("t","2")]+AUX,"3nm1":[("f",""),("t","1")]+AUX,"ctrl":[("f","")]+AUX}
L="ft012"
def W(s,w): return sum(w[L.index(c)] for c in s)
for name,R in SYS.items():
    adm=0;strict=0
    for w in itertools.product(range(7),repeat=5):
        if all(W(l,w)>=W(r,w) for l,r in R+P):
            adm+=1
            if any(W(l,w)>W(r,w) for l,r in P): strict+=1
    print(name,adm,strict)
# LP over reals: maximise sum of weights subject to constraints and sum<=1
from scipy.optimize import linprog
for name,R in SYS.items():
    A=[];b=[]
    for l,r in R+P:
        row=[0]*5
        for c in r: row[L.index(c)]+=1
        for c in l: row[L.index(c)]-=1
        A.append(row);b.append(0)
    A.append([1]*5);b.append(1)
    res=linprog([-1]*5,A_ub=A,b_ub=b,bounds=[(0,None)]*5)
    print(name,"LP max sum",-res.fun)
