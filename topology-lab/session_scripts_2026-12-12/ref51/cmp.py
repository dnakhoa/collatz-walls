from lat import best_fraction, word, cval
import sys
t,a=map(int,sys.argv[1:3]); M=2**t-3**a; w=word(t,a)
smallerK=0; higherS=0; tot=0; worst=None
for s0 in range(t):
    v=w[s0:]+w[:s0]; c=cval(v)
    for S in range(1,2*t+41):
        g=best_fraction(c,M,S,'gauss'); e=best_fraction(c,M,S,'exh')
        if g is None or e is None: continue
        tot+=1
        if e[0]<g[0]:
            smallerK+=1
            if worst is None or g[0]-e[0]>worst[0]: worst=(g[0]-e[0],S,s0,g[:2],e[:2])
        elif e[0]==g[0] and e[1]>g[1]: higherS+=1
print((t,a),"cases",tot,"exh smaller K",smallerK,"same K higher S",higherS,"worst",worst)
