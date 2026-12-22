from math import comb, log2
def Tm(n): return n>>1 if n%2==0 else (3*n-1)>>1
# 3x-1: set of starts not reaching 1 up to 30000*2
X=70000
st={}
def reaches1(n):
    seen=[];z=n
    while z not in st:
        if z==1: res=True;break
        if z in seen: res=False;break
        seen.append(z); z=Tm(z)
    else: res=st[z]
    for s in seen: st[s]=res
    return res
D=[0]*(X+1)
for n in range(1,X+1): D[n]=0 if reaches1(n) else 1
import itertools
pre=list(itertools.accumulate(D))
pre2=[0]*(X+1)
for n in range(1,X+1): pre2[n]=pre2[n-1]+(D[n] if n%3==1 else 0)
for x in (100,1000,4096,10007,30000):
    xo=x if x%2 else x-1
    print(x,pre[x],pre[x//2]+pre2[(3*xo-1)//2])
x=30000
print("dens",pre[x]/x,[sum(D[n] for n in range(1,x+1) if n%3==r)/(x/3) for r in (0,1,2)])
# item 57: 5x+1
def T5(n): return n>>1 if n%2==0 else (5*n+1)>>1
def Pt(t):
    L=log2(5)
    return sum(comb(t,a) for a in range(t+1) if a*L>t)/2**t
for K in (10,12,14,16):
    ts=(K,50,100,200); cnt={t:0 for t in ts}; tot=0
    for n in range(3,2**K):
        z=n; tot+=1; left=False
        for t in range(1,201):
            z=T5(z)
            if z>=2**56: left=True
            if t in cnt and (left or z>n): cnt[t]+=1
            if left:
                for tt in ts:
                    if tt>t: cnt[tt]+=1
                break
    print(K,[(t,round(cnt[t]/tot,3),round(Pt(t),3)) for t in ts])
