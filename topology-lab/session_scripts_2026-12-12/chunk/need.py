import sys
N=int(sys.argv[1])
E=[0]*(N+1); O=[0]*(N+1)
bestE=(0,0); bestO=(0,0); rowsE=[]; rowsO=[]
def L(n):
    l=0; p=1
    while n>=2*p: p*=3; l+=1
    return l
for n in range(2,N+1):
    m=n; e=o=0
    while m>=n and m!=1:
        if m&1: m=(3*m+1)>>1; o+=1
        else: m>>=1; e+=1
    while m>N:                                   # cannot happen (m<n) but keep safe
        pass
    e+=E[m]; o+=O[m]; E[n]=e; O[n]=o
    l=L(n)+2
    if e/l>bestE[0]: bestE=(e/l,n); rowsE.append((n,e,l))
    if o/l>bestO[0]: bestO=(o/l,n); rowsO.append((n,o,l))
print("largest even-steps/(length+2): %.2f at n=%d (even steps %d, length+2 %d)"%(bestE[0],*rowsE[-1]))
print("largest odd-steps/(length+2):  %.2f at n=%d (odd steps %d, length+2 %d)"%(bestO[0],*rowsO[-1]))
print("27: even %d odd %d length+2 %d"%(E[27],O[27],L(27)+2))
