from an import *
import bisect
D=load('neck_le24.txt')
S={}
for k,v in D.items():
    cs=np.array(sorted(c for c,w in v),dtype=object); S[k]=cs
PH={}
def ph(q):
    if q not in PH: PH[q]=phi(q)
    return PH[q]
def census(tmax,qmax,includeM,shift=0):
    out=[]
    for (t,a),cs in S.items():
        if t>tmax: continue
        M=2**t-3**a; N=len(cs)
        csl=[int(c)+shift for c in cs]
        csl.sort()
        for q in divisors(M):
            if q==1 or q>qmax: continue
            if q==M and not includeM: continue
            Lq=M//q
            Np=len(csl)-bisect.bisect_left(csl,Lq)
            E=N*ph(q)/M; Ec=Np*ph(q)/M
            F=sum(1 for c in csl if c%Lq==0 and math.gcd(c//Lq,q)==1)
            out.append((t,a,q,E,Ec,F))
    return out
