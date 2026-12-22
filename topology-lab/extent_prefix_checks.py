# Exact checks (rational arithmetic where it matters, floats for probabilities) of the three
# probabilistic facts used in Proposition 29.A':
#  (V) P(B and Z >= m) <= 0.87^m, Z = number of indices i < alpha-2 with k_i = c_i.
#  (La) psi(n) = P(Surv | F_tau, g = n) is non-increasing in n.
#  (Lb) Q(g = 3 | F_tau) >= 0.1 when the height x at tau exceeds 1.
import math
from fractions import Fraction

L23 = math.log2(3)


def c(i):
    return math.floor(i * L23)


def check_visits(t):
    alpha = math.ceil(t / L23)
    if not (0 < alpha * L23 - t < 3):
        return None
    theta = alpha / t
    # DP over positions: state (a, z) -> number of ballot prefixes with a odd letters, z visits
    cur = {(0, 0): 1}
    for tau in range(t):
        nxt = {}
        for (a, z), cnt in cur.items():
            # even letter at position tau: prefix of length tau+1 has a odd letters
            if a * L23 > tau + 1:
                nxt[(a, z)] = nxt.get((a, z), 0) + cnt
            # odd letter at position tau: it is the odd letter of index a, k_a = tau
            if (a + 1) * L23 > tau + 1 and a + 1 <= alpha:
                z2 = z + (1 if (tau == c(a) and a < alpha - 2) else 0)
                nxt[(a + 1, z2)] = nxt.get((a + 1, z2), 0) + cnt
        cur = nxt
    w = theta ** alpha * (1 - theta) ** (t - alpha)
    byz = {}
    for (a, z), cnt in cur.items():
        if a == alpha:
            byz[z] = byz.get(z, 0) + cnt
    total = sum(byz.values())
    worst = 0.0
    zmax = max(byz)
    for m in range(1, zmax + 1):
        p = sum(v for z, v in byz.items() if z >= m) * w
        worst = max(worst, p / 0.87 ** m)
    return alpha, total, zmax, worst


def check_L(nstar, theta):
    # surv[p][a] = P(ballot holds at all positions p+1..nstar | a odd letters among first p)
    surv = [[0.0] * (nstar + 3) for _ in range(nstar + 2)]
    for a in range(nstar + 3):
        surv[nstar][a] = 1.0
    for p in range(nstar - 1, -1, -1):
        for a in range(p + 2):
            s = 0.0
            if (a + 1) * L23 > p + 1:
                s += theta * surv[p + 1][a + 1]
            if a * L23 > p + 1:
                s += (1 - theta) * surv[p + 1][a]
            surv[p][a] = s

    def S(p, a):
        return 1.0 if p >= nstar else surv[p][a]

    def psi(tau, a, n):
        # letters at tau..tau+n-1: g'-1 evens, odd, g''-1 evens, odd ; g' uniform on 1..n-1
        tot = 0.0
        for g1 in range(1, n):
            ok = True
            # heights after each letter, positions p = tau+1 .. tau+n, only checked while p <= nstar
            aa = a
            for r in range(1, n + 1):
                p = tau + r
                if r == g1 or r == n:
                    aa += 1
                if p <= nstar and not (aa * L23 > p):
                    ok = False
                    break
            if ok:
                tot += S(tau + n, a + 2)
        return tot / (n - 1)

    worst_mono = 0.0      # max of psi(n+1) - psi(n), should be <= 0
    worst_b = 1.0         # min of Q(g=3 | F_tau) over states with x > 1
    nstates = 0
    NMAX = 60
    for tau in range(1, nstar + 1):
        for a in range(1, tau + 1):
            if not (a * L23 > tau):
                continue          # the prefix must be ballot at tau (necessary condition only)
            x = a * L23 - tau
            ps = [psi(tau, a, n) for n in range(2, NMAX)]
            if ps[0] == 0.0:
                continue
            nstates += 1
            for u in range(len(ps) - 1):
                worst_mono = max(worst_mono, ps[u + 1] - ps[u])
            if x > 1:
                # P(g = n) = (n-1) theta^2 (1-theta)^(n-2)
                den = sum((n - 1) * theta ** 2 * (1 - theta) ** (n - 2) * ps[n - 2] for n in range(2, NMAX))
                q3 = 2 * theta ** 2 * (1 - theta) * ps[1] / den
                worst_b = min(worst_b, q3)
    return nstates, worst_mono, worst_b


if __name__ == '__main__':
    print('(V) visits: t, alpha, |B(t,alpha)|, max Z, max_m P(B, Z>=m)/0.87^m')
    for t in (20, 40, 80, 160, 320):
        for dt in range(0, 3):
            r = check_visits(t + dt)
            if r:
                a, tot, zmax, worst = r
                print(f'  t={t+dt} alpha={a} |B|~2^{math.log2(tot):.1f} maxZ={zmax} worst ratio={worst:.3e}')
    print('(L) prefix lemma: n*, theta, states, max psi(n+1)-psi(n), min Q(g=3) over x>1')
    for nstar in (30, 60, 120):
        for theta in (0.6, math.log(2, 3), 0.66):
            ns, wm, wb = check_L(nstar, theta)
            print(f'  n*={nstar} theta={theta:.4f} states={ns} mono viol={wm:.2e} min Q(g=3)={wb:.4f}  (2 theta^4 (1-theta)={2*theta**4*(1-theta):.4f})')
