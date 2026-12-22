import math
D=0.05004
def word(t,a): return [((s+1)*a)//t-(s*a)//t for s in range(t)]
def gauss(u,v):
    n2=lambda x:x[0]*x[0]+x[1]*x[1]
    if n2(u)<n2(v): u,v=v,u
    while True:
        m=(2*(u[0]*v[0]+u[1]*v[1])+n2(v))//(2*n2(v))
        u=(u[0]-m*v[0],u[1]-m*v[1])
        if n2(u)>=n2(v): return v,u
        u,v=v,u
for t,a in ((27,17),(65,41),(485,306),(1054,665)):
    M=2**t-3**a; e=word(t,a); best=(0,None); worst=1e9
    for r in range(t):
        w=e[r:]+e[:r]; pos=[s for s in range(t) if w[s]]
        c=sum(3**(a-1-i)*2**pos[i] for i in range(a))
        for S in range(8,2*t+40,1 if t<100 else 7):
            mod=1<<S; rho=c*pow(M,-1,mod)%mod
            for vec in gauss((mod,0),(rho,1)):
                n,q=vec
                if q<0: n,q=-n,-q
                if q%2==0 or n==0 or n*M==c*q: continue
                K=max(abs(n).bit_length(),q.bit_length())
                ratio=S/K
                if ratio>best[0]: best=(ratio,(r,S,K))
    print("shape",(t,a),": largest (digits of agreement S)/(height K) over all rotations and S, fractions other than the cycle point itself: %.3f at rotation,S,K=%s ; X'' needs S/K above about %.0f"%(best[0],best[1],2/D))
