def T(y): return y//2 if y%2==0 else (3*y+1)//2
# 1. formula: for k odd, orbits of 2^k-1 and 2^(k+1)-1 both pass through (3^(k+1)-1)/4
ok=True
for k in range(1,200,2):
    y=(3**(k+1)-1)//4
    a=2**k-1
    for _ in range(k+2): a=T(a)
    b=2**(k+1)-1
    for _ in range(k+3): b=T(b)
    ok&=(a==y and b==y)
print("k odd <200: T^(k+2)(2^k-1) = T^(k+3)(2^(k+1)-1) = (3^(k+1)-1)/4 :",ok)
# 2. for odd k: first depth i at which the orbit of n=2^k-1 meets the orbit of some m<n (backward search depth J), vs drop time
def back(x,J,n):
    best=None; lvl={x}
    for j in range(1,J+1):
        nx=set()
        for v in lvl:
            if 2*v < n*64: nx.add(2*v)
            if v%3==2: nx.add((2*v-1)//3)
        lvl=nx
        for v in lvl:
            if v<n and (best is None or v<best[0]): best=(v,j)
        if best: return best
    return None
print("k, drop time, first merge depth i, partner steps j, partner m, m/n, (n - m) factor form")
for k in range(5,62,2):
    n=2**k-1; y=n; drop=None; t=0
    orb=[n]
    while drop is None:
        y=T(y); t+=1; orb.append(y)
        if y<n: drop=t
    found=None
    for i in range(1,drop+1):
        r=back(orb[i],28,n) if orb[i]>=n else (orb[i],0)
        if r and r[0]!=n: found=(i,r); break
    i,(m,j)=found
    print(k,drop,i,j,m,"%.4f"%(m/n), "m+1=2^%d*%d"%(((m+1)&-(m+1)).bit_length()-1,(m+1)>>(((m+1)&-(m+1)).bit_length()-1)) if k<40 else "")
