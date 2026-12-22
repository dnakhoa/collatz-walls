from common import Lof
import math
print('L(136) exact', Lof(136), '41*68', 41*68)
# Chernoff/H bound check at L=2788,K=136: log2 sum_{k>thL} C(L,k)
th=math.log(2)/math.log(3); L=2788
tail=sum(math.comb(L,k) for k in range(math.floor(th*L)+1,L+1))
print('log2 binomial tail at L=2788', math.log2(tail), 'H*L', (1-0.05004447)*L, 'model exponent w/ tail', 136-L+math.log2(tail), 'need <', -2*math.log2(136))
