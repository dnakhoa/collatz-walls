import random, collections, statistics as st
def run(L,J1,draws,times,seed):
    R=random.Random(seed); h=R.randrange(1<<(L-J1-1),1<<(L-J1))
    tm=max(times); snaps={t:[] for t in times}; Ks={t:[] for t in times}; diffs={t:[] for t in times}
    for _ in range(draws):
        n=R.randrange(1<<J1); y=n+(h<<J1); K=0
        for t in range(1,tm+1):
            if y&1: K+=1; y=(3*y+1)>>1
            else: y>>=1
            if t in snaps:
                snaps[t].append(y); Ks[t].append(K)
                A=(3**K*h<<J1)>>t if t<=J1 else (3**K*h)>>(t-J1)
                diffs[t].append(y-A)
    for t in times:
        c=collections.Counter(snaps[t]); top=c.most_common(1)[0][1]
        d=diffs[t]; share=sum(1<=x<=10 for x in d)/len(d)
        print(f"L={L} t={t}: distinct {len(c)}, top share {top/draws:.3f}, K mean {st.mean(Ks[t]):.1f} sd {st.pstdev(Ks[t]):.1f}, typical bits {L-0.2075*t:.0f}, diff in[1,10] {share:.2f}, min diff {min(d)}")
for seed in [1,2,3]:
    run(200,101,3000,[100,300,480,583],seed)
run(200,101,1000,[480,583],7)
