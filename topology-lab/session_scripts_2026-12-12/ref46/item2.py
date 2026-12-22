from an import *
D=load('neck_le24.txt'); D.update(load('neck_crit_25_27.txt'))
rows=[];totE=0;totF=0;sE0=0
for t in range(9,28):
    a=max(a for a in range(t) if 3**a<2**t); M=2**t-3**a
    L=D[(t,a)]; N=len(L)
    sE0+=N/M
    for q in divisors(M):
        if q==1 or q>200 or q==M: continue
        Lq=M//q
        E=N*phi(q)/M
        F=sum(1 for c,w in L if c%Lq==0 and math.gcd(c//Lq,q)==1)
        rows.append((t,a,q,E,F)); totE+=E; totF+=F
for r in rows: print(r[0],r[1],r[2],round(r[3],3),r[4])
print(len(rows),round(totE,2),totF,'q=1 sum',round(sE0,3))
print('E<0.2',[(r[0],r[2],round(r[3],3),r[4]) for r in rows if r[3]<0.2])
