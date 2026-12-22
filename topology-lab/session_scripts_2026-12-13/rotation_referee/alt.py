import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mismatch import *
for al_name in ['golden','sqrt2-1']:
    al = dec_alpha(al_name); a = toint(al); qs = cf_convergents(al, 40000)
    for lab, beta_f in [('beta=0', lambda a: 0), ('beta=.95-4a', lambda a: (H(.95)-4*a)%M), ('beta=.95+4a (endpoint not visited)', lambda a: (H(.95)+4*a)%M)]:
        I=[(0,H(.95),True,False)]; b=beta_f(a)
        N=qs[-1]+qs[-2]+5
        w=[1 if member((b+i*a)%M,I) else 0 for i in range(N)]
        rs=[]
        for k in range(4,len(qs)-1):
            q,Q=qs[k],qs[k+1]
            if Q+q>N or q>12000: break
            rs.append(sum(w[i]!=w[i+q] for i in range(Q)))
        print(al_name, lab, 'r_k for k>=4:', rs)
