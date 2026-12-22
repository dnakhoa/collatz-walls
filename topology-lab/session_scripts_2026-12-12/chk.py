from math import log, comb, lgamma, exp, sqrt
mu=log(4/3); a=1.001
# exponents
print("1.19 exponent:", a*a - 0.1*(1.9-log(3)/log(2)), "3^n0 exp:", 0.1*log(3)/log(2))
print("n max coeff (y=x^a^2):", (a*a-1)/mu, "3^n exp:", (a*a-1)/mu*log(3), "n min coeff:", (a-1)/mu, "2m0 coeff:", 2*(a-1)/100, "n0 coeff:", 1/(10*log(2)))
# tail: P(|Geom(2)^m| > s) = P(Bin(s,1/2) <= m-1), in log-x exponent
for L in [1e7,1e8,1e9]:
    m=int((a-1)*L/100); s=int(0.5*L/log(2))
    # log P approx = log sum_{j<m} C(s,j) 2^-s ; dominated by j=m-1
    lp = max(lgamma(s+1)-lgamma(j+1)-lgamma(s-j+1) for j in [m-1]) - s*log(2) + log(m)
    n=(a*a-1)/mu*L + L**0.8 + log(2)/mu
    print(L, m, "tail exp", lp/L, "with 3^n", (lp+n*log(3))/L)
# sum over positive tuples of 2^-|a| a_m = 2, of 2^-|a| = 1
print(sum(k*2**-k for k in range(1,200)))
print("(1+sqrt2), (2+sqrt2) per coordinate:", 1/(sqrt(2)-1), 1/(1-2**-0.5))
