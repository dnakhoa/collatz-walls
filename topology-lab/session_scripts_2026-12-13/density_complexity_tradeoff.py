"""Section 171: how many coded uniform-substitution words does the elementary
bound p(n) >= tau_n (Theorem C / Dubickas) already exclude, for multiplier q?
Window fixed before running: 300 random cases, seed 20261213, 3-4 letters,
block length 2-4, N=30000 letters, n in [40,160].
usage: python3 density_complexity_tradeoff.py"""
import random, math
random.seed(20261213)
N=30000; LO,HI=40,160
def word(rule,n):
    u=[0]
    while len(u)<n:
        u=[b for a in u for b in rule[a]]
    return u[:n]
def run(q):
    res={"periodic":0,"subcritical":0,"tradeoff":0,"survive":0}
    cases=0; rnd=random.Random(20261213)
    while cases<300:
        d=rnd.choice([3,4]); l=rnd.choice([2,3,4])
        rule=[[rnd.randrange(d) for _ in range(l)] for _ in range(d)]
        if rule[0][0]!=0 or len(set(rule[0]))<2: 
            rule[0][0]=0
            if len(set(rule[0]))<2: continue
        code=[rnd.randrange(2) for _ in range(d)]
        if sum(code) in (0,d): continue
        w=''.join(str(code[a]) for a in word(rule,N))
        cases+=1
        p=[len({w[i:i+n] for i in range(N-n+1)}) for n in range(LO,HI+2)]
        if any(p[i]==p[i+1] for i in range(len(p)-1)): res["periodic"]+=1; continue
        rho=w.count('1')/N; g=rho*math.log2(q)-1
        if g<=0: res["subcritical"]+=1; continue
        ratio=min(p[i]/(LO+i) for i in range(len(p)-1))
        res["tradeoff" if ratio<1/g else "survive"]+=1
    return res
for q in (3,5,7): print(q, run(q))
