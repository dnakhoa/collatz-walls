"""Exponent differences nu.M^k pi (nu of degree 0) for the complex-eigenvalue example: they are
non-zero but not monotone; |nu.v_k| / 2^k (2 = modulus of the complex pair) oscillates. This is
why plain 3-adic dominance would need a growth theorem here, while the rank-one unit lemma does not."""
from sympy import Matrix
sig = [[0,1,1,1],[2,1,0,2],[0,0,0,2]]
M = Matrix([[w.count(b) for b in range(3)] for w in sig]); pi = Matrix([1,0,0])
for nu in ([1,-1,0],[0,1,-1],[1,0,-1]):
    seq = [int((Matrix([nu])*(M**k)*pi)[0]) for k in range(40)]
    ratios = [abs(x)/2**k for k, x in enumerate(seq)]
    print(nu, 'first values', seq[:12], ' min |.|/2^k over 10<=k<40 = %.4f, max = %.4f' % (min(ratios[10:]), max(ratios[10:])))
