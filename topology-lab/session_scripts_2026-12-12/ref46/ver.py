import pickle,math
SH=pickle.load(open('SH.pkl','rb'))
def U(m,q): return m//2 if m%2==0 else (3*m+q)//2
for (t,a,q) in [(14,8,11),(24,15,13),(22,2,119837),(6,2,11),(16,3,601),(23,12,31)]:
    M=2**t-3**a; L=M//q; assert M%q==0
    for row in SH[(t,a)]:
        c=int(row[0])
        if c%L==0 and math.gcd(c//L,q)==1:
            k=c//L; m=k; odd=0; seen=[]
            for s in range(t):
                seen.append(m); odd+=m%2; m=U(m,q)
                if m==k and s<t-1: print('early return',s)
            print((t,a,q),'k_min',k,'returns',m==k,'odd steps',odd,'min member',min(seen),'all coprime',all(math.gcd(x,q)==1 for x in seen),'odd members',sorted(x for x in seen if x%2))
