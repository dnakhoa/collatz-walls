from an import *
import pickle, collections
SH=collections.defaultdict(list)
for line in open('all_le24.txt'):
    v=line.split(); t=int(v[0]); a=int(v[1])
    SH[(t,a)].append(sorted(int(x) for x in v[3:]))
SH={k:np.array(v,dtype=np.int64) for k,v in SH.items()}
pickle.dump(SH,open('SH.pkl','wb'))
def adm(q,n):
    out=[];k=1
    while len(out)<n:
        if math.gcd(k,6*q)==1: out.append(k)
        k+=1
    return np.array(out,dtype=np.int64)
rows=[]
for (t,a),C in SH.items():
    M=2**t-3**a; N=len(C)
    for q in divisors(M):
        if q==1 or q>10**6 or q==M: continue
        L=M//q; f=phi(q)/M
        A=adm(q,a)
        p1=C[:,0]>=L
        pa=np.all(C>=A[None,:]*L,axis=1)
        gaps=np.diff(C,axis=1) if a>1 else np.zeros((N,0),dtype=np.int64)
        pb=pa & np.all(gaps>=2*L,axis=1)
        hit=(C[:,0]%L==0)
        hits=[c//L for c in C[hit,0].tolist() if math.gcd(c//L,q)==1]
        F=len(hits)
        rows.append(dict(t=t,a=a,q=q,L=L,E1=p1.sum()*f,Ea=pa.sum()*f,Eb=pb.sum()*f,F=F,Euni=N*f))
pickle.dump(rows,open('rows.pkl','wb'))
print(len(rows), sum(r['E1'] for r in rows), sum(r['Ea'] for r in rows), sum(r['Eb'] for r in rows), sum(r['F'] for r in rows))
