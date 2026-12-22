import math, random
# Lemma A: exact TV (Tao's convention: sum of |diff|) of U_y mod 2^k vs uniform on odd residues
worst=0
for trial in range(300):
    y=random.uniform(50,10**6); k=random.randint(1,int(math.log2(y)))
    lo=math.ceil(y); hi=math.floor(2*y)
    S=[N for N in range(lo,hi+1) if N%2]
    cnt={}
    for N in S: cnt[N%2**k]=cnt.get(N%2**k,0)+1
    tv=sum(abs(cnt.get(r,0)/len(S)-2/2**k) for r in range(1,2**k,2))
    worst=max(worst, tv/(2**k/len(S)))
print("max TV/(2^k/#S) =",worst)
print("sum_{a>=1} 2^{-a/2} =",sum(2**(-a/2) for a in range(1,200)), " sum a 2^-a =",sum(a*2**-a for a in range(1,200)))
