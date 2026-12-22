#!/usr/bin/env python3
"""Stage 26 lab: the Global Carry on average.

Checks the exact identities of GLOBAL_CARRY_STAGE26.md, Sections 1-3, by brute
force on every parity word up to a small length.  Runs in a few seconds.

  Experiment 1  Theorem 26.1: address identity, range of the endpoint,
                Syracuse form of the endpoint, address gap on ballot words.
  Experiment 2  Theorem 26.2: n < 2^K with sigma_c(n) > K + j  <=>  ballot word
                of length K + j with small Syracuse residue.
  Experiment 3  Theorem 26.3: the Fourier recursion and the bit formula.
  Experiment 4  Arithmetic of the conditional Theorem 26.4 (exponents only).
  Experiment 5  Theorem 26.5 (gluing) and Lemmas 26.A, 26.B on enumerated
                ballot sets.
  Experiment 6  Theorem 26.6: the window inequality for small s, and the
                explicit bound A(s) in exact rational arithmetic.
  Experiment 7  Section 5.4: the supremum of the prefix sum over all unit
                frequencies does not decay; it sits at xi = +-2^(s-2).
                Needs numpy; skipped if numpy is missing.
  Experiment 8  Theorem 26.5' (symmetric gluing), Proposition 26.8 (bounds at
                every length from the deaths), and the near-coincidence
                sizes of Section 5.7.
  Experiment 9  Section 5.8: Lemmas 26.D, 26.E (a class is a product of
                intervals once the even-indexed odd steps are frozen; the
                resulting bound on class sums) and Lemma 26.F (runs).
  Experiment 10 Theorem 26.11: K |S_K| = sum_k N_k |S_(K-k)| in exact integers,
                and the two-sided bound of Corollary 26.12.
  Experiment 11 Section 5.10: the label thresholds of Lemma 26.H, the survival
                bound of Lemma 26.I(a), and the frozen product of Lemma 26.E on
                uniform samples of lowest classes.
  Experiment 12 Section 5.11: depth of near-coincidences over all pairs up to a
                scale, the gap principle of Lemma 26.J, and the three-place
                reduction of Proposition 26.17.
  Experiment 13 Section 5.12: at the moving frequency m 2^t the sum over a lowest
                class is a real characteristic function and does not decay.
  Experiment 14 Section 5.13: a label spans a bounded ratio of columns (Lemma 26.K),
                and the monotonicity of the ballot conditioning (Lemma 26.L), exactly.
"""
import cmath
import math
import sys
import time

ETA = 1 - (-(math.log(2) / math.log(3)) * math.log2(math.log(2) / math.log(3))
           - (1 - math.log(2) / math.log(3)) * math.log2(1 - math.log(2) / math.log(3)))


def T(x):
    return x // 2 if x % 2 == 0 else (3 * x + 1) // 2


def trace(r, K):
    """Return (x, a, ks, ballot) for the first K steps of r."""
    x, a, ks, ballot = r, 0, [], True
    for t in range(K):
        if x & 1:
            ks.append(t)
            a += 1
        x = T(x)
        if 3 ** a <= 2 ** (t + 1):
            ballot = False
    return x, a, ks, ballot


def carry_constant(a, ks):
    return sum(3 ** (a - 1 - i) * 2 ** ks[i] for i in range(a))


def ballot_set(K):
    return [r for r in range(2 ** K) if trace(r, K)[3]]


def e(t):
    return cmath.exp(2j * math.pi * t)


def exp1(kmax=16):
    print("Experiment 1: Theorem 26.1 on every word of length <= %d" % kmax)
    words = ballots = 0
    for K in range(1, kmax + 1):
        for r in range(2 ** K):
            x, a, ks, ballot = trace(r, K)
            C = carry_constant(a, ks)
            words += 1
            assert 2 ** K * x - 3 ** a * r == C          # (a)
            assert 0 <= x < 3 ** a                       # (b)
            if a:                                        # (c) Syracuse form
                gaps = [K - ks[a - 1]] + [ks[a - m + 1] - ks[a - m] for m in range(2, a + 1)]
                F = B = 0
                for m in range(1, a + 1):
                    B += gaps[m - 1]
                    F += 3 ** (m - 1) * pow(2, -B, 3 ** a)
                assert F % 3 ** a == x
            if ballot:                                   # (d) address gap, exact rationals
                ballots += 1
                # u - r/2^K = C / (3^a 2^K), and 1/3 <= C/3^a <= a/3
                assert 3 ** a <= 3 * C <= a * 3 ** a
    print("  %d words, %d ballot words, all four parts hold" % (words, ballots))


def exp2(kmax=12, jmax=6):
    print("Experiment 2: Theorem 26.2 for K <= %d, j <= %d" % (kmax, jmax))
    cells = 0
    for K in range(4, kmax + 1):
        for j in range(1, jmax + 1):
            Kp = K + j
            lo = mid = hi = 0
            for r in ballot_set(Kp):
                x, a, ks, _ = trace(r, Kp)
                # u < 2^-j   <=>   x * 2^j < 3^a
                if x * 2 ** j < 3 ** a:
                    lo += 1
                if r < 2 ** K:
                    mid += 1
                # u < 2^-j + a/(3 * 2^Kp)
                if 3 * x * 2 ** Kp < 3 ** a * (3 * 2 ** K + a):
                    hi += 1
            assert lo <= mid <= hi
            cells += 1
    print("  %d cells: lower count <= W(K,j) <= upper count in every cell" % cells)


def exp3(kmax=14):
    print("Experiment 3: Theorem 26.3 for K <= %d" % kmax)
    worst = 0.0
    bits = 0
    for K in range(3, kmax + 1):
        SK, SK1 = ballot_set(K), ballot_set(K + 1)
        low = []
        for r in SK:
            x, a, _, _ = trace(r, K)
            if 3 ** a < 2 ** (K + 1):
                low.append((r, x))
        for l in (1, 2, 3, 4, 5, 6, 7, 12, 20):
            lhs = sum(e(l * r / 2 ** (K + 1)) for r in SK1)
            rhs = (1 + (-1) ** l) * sum(e(l * r / 2 ** (K + 1)) for r in SK) \
                - sum((-1) ** (l * x) * e(l * r / 2 ** (K + 1)) for r, x in low)
            worst = max(worst, abs(lhs - rhs))
        # bit formula: bit_i(r) = parity_i(r) XOR parity_i(r mod 2^i)
        for r in SK1:
            for i in range(K + 1):
                xi_full = trace(r, i)[0] & 1
                xi_trunc = trace(r % 2 ** i, i)[0] & 1
                assert (r >> i) & 1 == xi_full ^ xi_trunc
                bits += 1
    assert worst < 1e-9
    print("  recursion: max abs error %.1e;  bit formula: %d bits checked" % (worst, bits))


def exp4():
    print("Experiment 4: exponents in Theorem 26.4 (eta = %.8f)" % ETA)
    assert abs(ETA - 0.05004447) < 1e-8
    print("  gamma    exceptional-set exponent 1 - eta/(1-gamma)")
    for gamma in (0.0, 0.01, 0.036, 0.1, 0.25, (1 - ETA) / 2):
        print("  %.4f   %.5f" % (gamma, 1 - ETA / (1 - gamma)))
    print("  model horizon: survivors below 2^K vanish at K' ~ K/eta = %.2f K" % (1 / ETA))


LOG3_OVER_LOG15 = math.log(3) / math.log(1.5)


def enumerate_ballot(kmax):
    """Levels 1..kmax of the lifting tree: lists of (r, x, a)."""
    level = [(1, 2, 1)]
    out = {1: level}
    for k in range(1, kmax):
        nxt = []
        for r, x, a in level:
            for m in (0, 1):
                y = x + m * 3 ** a
                a2 = a + (y & 1)
                if 3 ** a2 > 2 ** (k + 1):
                    nxt.append((r + m * 2 ** k, T(y), a2))
        level = nxt
        out[k + 1] = level
    return out


def ballot_counts(s):
    """|B(s, alpha)| for all alpha, by dynamic programming."""
    c = {0: 1}
    for t in range(1, s + 1):
        n = {}
        for a, v in c.items():
            for p in (0, 1):
                if 3 ** (a + p) > 2 ** t:
                    n[a + p] = n.get(a + p, 0) + v
        c = n
    return c


def dgap(alpha, alpha0):
    return 0 if alpha0 >= alpha else math.ceil((alpha - alpha0) * LOG3_OVER_LOG15 - 1e-12)


def omega(s):
    from fractions import Fraction
    B = ballot_counts(s)
    return B, {al: 1 / sum(Fraction(b0, 2 ** dgap(al, a0)) for a0, b0 in B.items()) for al in B}


def A_bound(s, e=0):
    from fractions import Fraction
    B, om = omega(s)
    return sum(b * om[al] * min(Fraction(1), Fraction(3 ** (e + 1), 2) * (Fraction(al, 6) + 1) / b)
               for al, b in B.items())


def word_of(r, K):
    w, x = [], r
    for _ in range(K):
        w.append(x & 1)
        x = T(x)
    return w


def data_of_word(w):
    r = x = a = 0
    for t, p in enumerate(w):
        if (x & 1) != p:
            r += 2 ** t
            x += 3 ** a
        a += p
        x = T(x)
    return r, x, a


def exp5(levels):
    from fractions import Fraction
    import random
    print("Experiment 5: gluing and the lemmas")
    random.seed(26)
    for _ in range(5000):                         # Theorem 26.5 on arbitrary words
        s, L = random.randint(1, 14), random.randint(1, 14)
        p = [1] + [random.randint(0, 1) for _ in range(s - 1)]
        v = [random.randint(0, 1) for _ in range(L)]
        rp, xp, al = data_of_word(p)
        rv, xv, av = data_of_word(v)
        rw, xw, aw = data_of_word(p + v)
        m = 3 ** al
        inv = pow(2, -L, m)
        y = rw
        for _ in range(s):
            y = T(y)
        assert y % m == xp and y % 2 ** L == rv and 0 <= y < 2 ** L * m
        rhs = Fraction((xp * inv) % m, m) + Fraction(xv, 3 ** aw) - Fraction((rv * inv) % m, m)
        assert (Fraction(xw, 3 ** aw) - rhs).denominator == 1
    kmax = max(levels)
    biggest = 0                                   # Lemma 26.A
    for s in range(1, kmax + 1):
        fibre = {}
        for r, x, a in levels[s]:
            fibre[(a, x)] = fibre.get((a, x), 0) + 1
        for (a, x), c in fibre.items():
            assert c <= a / 6 + 1
            biggest = max(biggest, c)
    worst = 0.0                                   # Lemma 26.B through the weight bound of Step 2
    for s in (2, 3, 4, 5, 6):
        B, om = omega(s)
        for K in range(s + 1, kmax + 1):
            cnt = {}
            for r, x, a in levels[K]:
                al = sum(word_of(r % 2 ** s, s))
                cnt[al] = cnt.get(al, 0) + 1
            for al, c in cnt.items():
                assert c % B[al] == 0             # B(K) is a product over each alpha
                ratio = Fraction(c // B[al], len(levels[K]))
                assert ratio <= om[al]
                worst = max(worst, float(ratio / om[al]))
    print("  gluing: 5000 random pairs exact;  largest fibre up to s = %d: %d;" % (kmax, biggest))
    print("  weight bound |V|/|B(K)| <= omega: largest ratio %.4f" % worst)


def exp6(levels):
    print("Experiment 6: Theorem 26.6")
    kmax = max(levels)

    def nu_hat(K, h):
        return sum(e(h * x / 3 ** a) for r, x, a in levels[K]) / len(levels[K])

    print("   s   P    h  window     mean |nu_hat|^2   bound A_e(s)")
    for s, h in ((2, 1), (2, 2), (2, 5), (2, 3), (3, 1), (3, 2), (3, 7), (3, 3)):
        P = 2 * 3 ** (s - 1)
        ee, hh = 0, h
        while hh % 3 == 0:
            hh //= 3
            ee += 1
        for K0 in sorted({s + 1, kmax - P + 1}):
            if K0 <= s or K0 + P - 1 > kmax:
                continue
            mean = sum(abs(nu_hat(K, h)) ** 2 for K in range(K0, K0 + P)) / P
            bound = float(A_bound(s, ee))
            assert mean <= bound
            print("  %2d %3d  %3d  [%2d,%2d]    %.3e        %.4f" % (s, P, h, K0, K0 + P - 1, mean, bound))
    print("   s      A(s)       log2(A)/s")
    prev = None
    for s in (10, 20, 40, 80, 120, 160, 200):
        a = float(A_bound(s))
        if prev is not None:
            assert a < prev
        prev = a
        print("  %3d  %.4e   %.4f" % (s, a, math.log2(a) / s))
    kappa = LOG3_OVER_LOG15
    beta = 2 ** kappa / (1 + 2 ** kappa)
    H2 = -beta * math.log2(beta) - (1 - beta) * math.log2(1 - beta)
    c = H2 - kappa * (1 - beta)
    assert abs(beta - 0.8674) < 1e-3 and abs(c - 0.205) < 1e-3
    print("  kappa = %.4f, beta* = %.4f, c = %.4f, window exponent c/log2(3) = %.4f"
          % (kappa, beta, c, c / math.log2(3)))


def exp7(levels):
    try:
        import numpy as np
    except ImportError:
        print("Experiment 7: skipped (numpy not available)")
        return
    print("Experiment 7: supremum of |Phi_{s,alpha}| over unit frequencies")
    print("   s  alpha    |B|   sup/|B|   at xi        |sum e((r+c_p)/4)|/|B|")
    for s in (11, 14, 17, 20):
        if s not in levels:
            continue
        classes = {}
        for r, x, a in levels[s]:
            classes.setdefault(a, []).append((r, x))
        for a in sorted(classes):
            pts = classes[a]
            n = 3 ** a
            if n > 3 ** 14 or len(pts) < 30:
                continue
            arr = np.zeros(n)
            for r, x in pts:
                arr[x] += 1
            F = np.abs(np.fft.rfft(arr))
            idx = np.arange(len(F))
            F[idx % 3 == 0] = 0.0
            j = int(np.argmax(F))
            sup = F[j] / len(pts)
            target = pow(2, s - 2, n)
            assert j in (target, n - target)
            # exact identity: x/3^a = (r + c_p)/2^s, so at xi = 2^(s-2) the phase is (r + c_p)/4
            direct = abs(sum(e((r + (2 ** s * x - n * r) / n) / 4) for r, x in pts)) / len(pts)
            assert abs(direct - sup) < 1e-9
            assert sup > 0.75
            print("  %2d   %3d  %6d   %.4f   +-2^%-2d       %.4f" % (s, a, len(pts), sup, s - 2, direct))


def exp8(levels, quick):
    from fractions import Fraction
    import random
    print("Experiment 8: symmetric gluing, every-length bounds, near-coincidences")
    random.seed(8)
    for _ in range(5000):                         # Theorem 26.5'
        s, L = random.randint(1, 14), random.randint(1, 14)
        p = [1] + [random.randint(0, 1) for _ in range(s - 1)]
        v = [random.randint(0, 1) for _ in range(L)]
        rp, xp, al = data_of_word(p)
        rv, xv, av = data_of_word(v)
        rw, xw, aw = data_of_word(p + v)
        m3, m2 = 3 ** al, 2 ** L
        ks = [i for i, b in enumerate(v) if b]
        cv = sum(3 ** (av - 1 - i) * 2 ** k for i, k in enumerate(ks))
        rhs = (Fraction((xp * pow(2, -L, m3)) % m3, m3) + Fraction((rv * pow(3, -al, m2)) % m2, m2)
               + Fraction(cv, m2 * 3 ** aw))
        assert (Fraction(xw, 3 ** aw) - rhs).denominator == 1
    kmax = min(max(levels), 20)
    size = {K: len(levels[K]) for K in levels}
    worst = 0.0
    for K in range(6, kmax + 1):                  # Proposition 26.8 (a), (b)
        for l in range(1, 33):
            m = (l & -l).bit_length() - 1
            if m > K - 2:
                continue
            mu = abs(sum(e(l * r / 2 ** K) for r, x, a in levels[K])) / size[K]
            bound = 2 ** (m + 1) * size[K - m - 1] / size[K] - 1
            assert mu <= bound + 1e-9
            if bound == 0:
                assert mu < 1e-9
            else:
                worst = max(worst, mu / bound)
    for K in range(3, kmax):                      # (c)
        t_k = sum((-1) ** x for r, x, a in levels[K] if 3 ** a < 2 ** (K + 1))
        w1 = sum(1 for r, x, a in levels[K + 1] if r < 2 ** K)
        assert 2 * w1 == size[K + 1] - t_k
    for K in range(3, kmax - 3):                  # (d)
        for j in (1, 2, 3):
            w = sum(1 for r, x, a in levels[K + j] if r < 2 ** K)
            low = sum(1 for r, x, a in levels[K] if 3 ** a < 2 ** (K + j))
            assert abs(w - size[K + j] / 2 ** j) <= low
    print("  26.5' exact on 5000 pairs; 26.8 (a)-(d) hold for K <= %d; largest |mu|/bound = %.3f" % (kmax, worst))
    counts = [1]                                  # exact |S_K| by dynamic programming
    c = {0: 1}
    top = 600 if quick else 3000
    for t in range(1, top + 1):
        n = {}
        for a, v in c.items():
            for p in (0, 1):
                if 3 ** (a + p) > 2 ** t:
                    n[a + p] = n.get(a + p, 0) + v
        c = n
        counts.append(sum(c.values()))
    delta = [2 * counts[K - 1] / counts[K] - 1 for K in range(45, top + 1)]
    zero = sum(1 for d in delta if d == 0) / len(delta)
    print("  death fraction delta_K for 45 <= K <= %d: mean %.4f, max %.4f, zero for %.1f%% of K (2^eta - 1 = %.4f)"
          % (top, sum(delta) / len(delta), max(delta), 100 * zero, 2 ** ETA - 1))
    assert max(delta) < 0.15 and abs(zero - (1 - 1 / math.log2(3))) < 0.02
    log23 = math.log2(3)                          # Section 5.7
    for K, width in ((500, 60),) if quick else ((500, 60), (1500, 100)):
        best, pts = 0.0, 0
        for k in range(3, int(K / log23) + 1):
            mod = 3 ** k
            b_lo = max(1, int(K - (k - 1) * log23) + 1)
            z = pow(2, -b_lo, mod)
            for B in range(b_lo, min(K, b_lo + width) + 1):
                d = min(z, mod - z)
                best = max(best, k * log23 - (d.bit_length() - 1))
                pts += 1
                z = (z + mod) // 2 if z & 1 else z // 2
        assert best < math.log2(pts) + 6          # no near-coincidence far beyond chance
        print("  K = %d: %d points, largest near-coincidence 2^-%.1f, log2(points) = %.1f"
              % (K, pts, best, math.log2(pts)))


def exp9(levels, quick):
    import random
    print("Experiment 9: structure of a class and the alternating freeze")
    log23 = math.log2(3)
    print("   K  alpha     |B|   |F|/|B|   E[prod rho]   |B|^(-1/2)")
    for K in ((10, 14) if quick else (10, 14, 18)):
        classes = {}
        for r, x, a in levels[K]:
            classes.setdefault(a, []).append((r, x))
        a = min(al for al, pts in classes.items() if len(pts) >= 20)
        pts = classes[a]
        cap = [0] + [math.floor(i * log23) for i in range(1, a)]
        h = 1
        ph = [[(h * pow(2, j - K, 3 ** (i + 1)) % 3 ** (i + 1)) / 3 ** (i + 1) for j in range(K)]
              for i in range(a)]
        groups, total = {}, 0
        for r, x in pts:
            ks = [pos for pos, bit in enumerate(word_of(r, K)) if bit]
            assert len(ks) == a and ks[0] == 0 and all(ks[i] <= cap[i] for i in range(1, a))   # 26.D(a)
            prod = 1
            for i, k in enumerate(ks):
                prod *= e(ph[i][k])
            assert abs(prod - e(h * x / 3 ** a)) < 1e-8                                       # 26.D(b)
            total += prod
            groups.setdefault(tuple(ks[0::2]), []).append(ks)
        bound, check = 0.0, 0
        for members in groups.values():
            full = members[0]
            val, cnt, cval = 1.0, 1, 1
            for i in range(0, a, 2):
                cval *= e(ph[i][full[i]])
            for i in range(1, a, 2):
                lo = full[i - 1] + 1
                hi = min((full[i + 1] - 1) if i + 1 < a else K - 1, cap[i])
                part = sum(e(ph[i][j]) for j in range(lo, hi + 1))
                val *= abs(part)
                cnt *= hi - lo + 1
                cval *= part
            assert cnt == len(members)                                                        # 26.D(c)
            bound += val
            check += cval
        assert abs(check - total) < 1e-6 and abs(total) <= bound + 1e-9                       # 26.E
        print("  %2d   %3d  %6d   %.4f     %.4f       %.4f"
              % (K, a, len(pts), abs(total) / len(pts), bound / len(pts), len(pts) ** -0.5))
    random.seed(9)                                                                            # 26.F
    eps = 1.0 / 16
    g = math.floor(math.log2(1 / (4 * eps)))
    runs = 0
    for _ in range(300):
        k = random.randint(5, 60)
        mod = 3 ** k
        z = random.randrange(1, mod, 1)
        while z % 3 == 0:
            z = random.randrange(1, mod, 1)
        norms = []
        for _ in range(400):                      # successive j: the phase doubles
            norms.append(min(z, mod - z) / mod)
            z = 2 * z % mod
        delta = min(norms)
        m = math.ceil(math.log2(eps / delta)) if delta < eps else 0
        j = 0
        while j < len(norms):
            if norms[j] < eps:
                start = j
                while j < len(norms) and norms[j] < eps:
                    j += 1
                assert j - start <= m
                if j + g <= len(norms):
                    assert all(v >= eps for v in norms[j:j + g])
                runs += 1
            else:
                j += 1
    print("  Lemma 26.F: %d black runs in 300 random columns, all within the stated lengths" % runs)


def exp10(quick):
    from math import comb
    print("Experiment 10: the exact recursion for |S_K|")
    top = 400 if quick else 1200
    counts, c = [1], {0: 1}
    for t in range(1, top + 1):                   # ballot counts by dynamic programming
        n = {}
        for a, v in c.items():
            for p in (0, 1):
                if 3 ** (a + p) > 2 ** t:
                    n[a + p] = n.get(a + p, 0) + v
        c = n
        counts.append(sum(c.values()))
    ends = [0]                                    # N_k: endpoint above the line, no path condition
    for k in range(1, top + 1):
        a_min = next(a for a in range(k + 1) if 3 ** a > 2 ** k)
        ends.append(sum(comb(k, a) for a in range(a_min, k + 1)))
    rec = [1]
    for K in range(1, top + 1):
        total = sum(ends[k] * rec[K - k] for k in range(1, K + 1))
        assert total % K == 0
        rec.append(total // K)
    assert rec == counts

    def log2_big(n):
        shift = max(0, n.bit_length() - 900)
        return shift + math.log2(n >> shift)

    ratios = [2 ** (log2_big(counts[K]) - (1 - ETA) * K + 1.5 * math.log2(K)) for K in range(200, top + 1)]
    assert 5 < min(ratios) and max(ratios) < 12
    print("  recursion exact for K <= %d;  |S_K| K^1.5 / 2^((1-eta)K) in [%.2f, %.2f] for 200 <= K <= %d"
          % (top, min(ratios), max(ratios), top))


def exp11(quick):
    import random
    from fractions import Fraction
    print("Experiment 11: Lemmas 26.H, 26.I and the frozen product on samples")

    def label(h, k, B):
        m3 = 3 ** k
        n = ((h * pow(2, -B, m3)) % m3) << B
        full = m3 << B
        return n if 2 * n <= full else n - full

    eps0 = Fraction(1, 64)
    stay = jump = 0
    for h in (1, 5, 7, 11):
        for k in range(1, 18 if quick else 26):
            for B in range(3, 50 if quick else 70):
                n = label(h, k, B)
                full = (3 ** k) << B
                if abs(n) >= eps0 * full:
                    continue
                rho = Fraction(abs(n), full)
                for g in range(2, B):
                    n2 = label(h, k + 2, B - g)
                    if abs(n2) >= eps0 * ((3 ** (k + 2)) << (B - g)):
                        continue
                    if n2 == n:
                        stay += 1
                        assert 2 ** g < 9 * eps0 / rho                  # 26.H(a)
                    else:
                        jump += 1
                        assert 2 ** g > (1 - 9 * eps0) / rho            # 26.H(b)
    print("  26.H: %d same-label steps and %d label changes between black points, thresholds hold" % (stay, jump))

    top = 400 if quick else 1600                                        # 26.I(a)
    theta = math.log(2) / math.log(3) + 1.5 / top
    cur, worst = {0: 1.0}, 0.0
    for t in range(1, top + 1):
        nxt = {}
        for a, pr in cur.items():
            if 3 ** (a + 1) > 2 ** t:
                nxt[a + 1] = nxt.get(a + 1, 0.0) + pr * theta
            if 3 ** a > 2 ** t:
                nxt[a] = nxt.get(a, 0.0) + pr * (1 - theta)
        cur = nxt
        worst = max(worst, math.sqrt(t) * sum(cur.values()))
    assert worst < 1.0
    print("  26.I(a): max over n <= %d of sqrt(n) P(S_1..S_n > 0) = %.3f" % (top, worst))

    random.seed(7)                                                      # frozen product
    for t in ((40, 80) if quick else (40, 80, 160)):
        alpha = next(a for a in range(t + 1) if 3 ** a > 2 ** t)
        cnt = [dict() for _ in range(t + 1)]
        cnt[t] = {alpha: 1}
        for tau in range(t - 1, -1, -1):
            for a in range(alpha + 1):
                if tau > 0 and not 3 ** a > 2 ** tau:
                    continue
                c = sum(cnt[tau + 1].get(a + b, 0) for b in (0, 1) if a + b <= alpha and 3 ** (a + b) > 2 ** (tau + 1))
                if c:
                    cnt[tau][a] = c
        logs = []
        for _ in range(100):
            a, ks = 0, []
            for tau in range(t):
                w1 = cnt[tau + 1].get(a + 1, 0) if 3 ** (a + 1) > 2 ** (tau + 1) else 0
                w0 = cnt[tau + 1].get(a, 0) if 3 ** a > 2 ** (tau + 1) else 0
                if random.randrange(w0 + w1) < w1:
                    ks.append(tau)
                    a += 1
            lp = 0.0
            for i in range(1, alpha, 2):
                lo = ks[i - 1] + 1
                hi = min((ks[i + 1] if i + 1 < alpha else t) - 1, (3 ** i).bit_length() - 1)
                m3 = 3 ** (i + 1)
                v = pow(2, -(t - lo), m3)
                tot = 0j
                for _j in range(lo, hi + 1):
                    tot += cmath.exp(2j * math.pi * (v / m3))
                    v = (2 * v) % m3
                lp += math.log(max(abs(tot) / (hi - lo + 1), 1e-300))
            logs.append(lp)
        est = math.log2(sum(math.exp(v) for v in logs) / len(logs))
        assert est < -0.1 * t
        print("  t = %3d: log2 of the sample mean of prod rho_i = %7.1f  (100 uniform words, frequency 1)" % (t, est))


def exp12(quick):
    from fractions import Fraction
    print("Experiment 12: coincidence depth over all pairs, the gap principle, the three-place reduction")

    def pabs(x, p):                                              # p-adic absolute value of a Fraction
        if x == 0:
            return Fraction(0)
        v, a, b = 0, abs(x.numerator), x.denominator
        while a % p == 0:
            a //= p
            v += 1
        while b % p == 0:
            b //= p
            v -= 1
        return Fraction(1, p ** v) if v >= 0 else Fraction(p ** (-v))
    top = 400 if quick else 1500
    lg3 = math.log2(3)

    def lg(x):
        shift = max(0, x.bit_length() - 60)
        return shift + math.log2(x >> shift)

    for h in ((1, 5) if quick else (1, 5, 7, 11, 13)):
        best, pairs, deep = 0.0, 0, {}
        k, m3 = 1, 3
        while k * lg3 + 1 <= top:
            inv2, x, lgm = (m3 + 1) // 2, h % m3, lg(m3)
            for B in range(1, int(top - k * lg3) + 1):
                x = (x * inv2) % m3
                y = min(x, m3 - x)
                d = lgm - lg(y)
                pairs += 1
                best = max(best, d)
                if d >= 9 and B + k * lg3 <= 300:               # labels for the gap principle
                    n = (x << B) if 2 * x <= m3 else (x << B) - (m3 << B)
                    deep[n] = None
            k += 1
            m3 *= 3
        assert best < math.log2(2 * pairs) + 4                   # no deeper than chance allows
        labels, reduced = [], 0
        for n in deep:                                           # true apex of each label
            b2 = (n & -n).bit_length() - 1
            k3, q = 0, n - h
            while q % 3 == 0:
                q //= 3
                k3 += 1
            dn = b2 + k3 * lg3 - lg(abs(n))
            labels.append((abs(n), b2, k3, dn))
            # Proposition 26.17: beta = n/(2h - n), targets -1 (real), 0 (2-adic), 1 (3-adic)
            beta = Fraction(n, 2 * h - n)
            prod = min(1, abs(beta + 1)) * min(1, pabs(beta, 2)) * min(1, pabs(beta - 1, 3))
            assert prod <= Fraction(4 * h, abs(n - 2 * h) * 2 ** b2 * 3 ** k3)
            kap = dn / lg(abs(n))
            if lg(abs(n)) > (2 / kap) * math.log2(27 * h):       # then beta solves (1.4) with delta = kappa/2
                height2 = beta.numerator ** 2 + beta.denominator ** 2    # Evertse's height is Euclidean
                assert lg(prod.denominator) - lg(prod.numerator) > (2 + kap / 2) * lg(height2) / 2
                reduced += 1
        labels.sort()
        checked = 0
        for i, (n1, b1, k1, d1) in enumerate(labels):            # Lemma 26.J on all pairs of labels
            for n2, b2, k2, d2 in labels[i + 1:]:
                if n1 == n2:
                    continue
                checked += 1
                assert not (b2 <= b1 and k2 <= k1)
                if b1 <= b2 and k1 <= k2:
                    assert lg(n2) >= lg(n1) + d1 - 1 - 1e-9
                else:
                    assert min(b1, b2) + min(k1, k2) * lg3 <= lg(n2) + 1 + 1e-9
        print("  h = %2d: %d pairs up to scale %d, largest depth %.2f (random: %.1f); gap principle on %d pairs of labels; "
              "reduction checked on %d labels, strict inequality on %d"
              % (h, pairs, top, best, math.log2(2 * pairs), checked, len(labels), reduced))


def exp13(quick):
    print("Experiment 13: aliasing at the moving frequency m 2^t (Proposition 26.19)")
    import cmath
    from fractions import Fraction
    l2, l3 = math.log(2), math.log(3)

    def lowest(tt):
        a = 0
        while 3 ** a <= 2 ** tt:
            a += 1
        return a

    # (i) exact identity on every word of a small lowest class
    tt = 12
    al, words = lowest(tt), 0
    for code in range(1 << tt):
        bits = [(code >> j) & 1 for j in range(tt)]
        if sum(bits) != al:
            continue
        a, ok = 0, True
        for j, b in enumerate(bits, 1):
            a += b
            if 3 ** a <= 2 ** j:
                ok = False
                break
        if not ok:
            continue
        r = 0                                                    # the residue with this parity word, by lifting
        for length in range(1, tt + 1):
            for cand in (r, r + (1 << (length - 1))):
                y, good = cand, True
                for j in range(length):
                    if (y & 1) != bits[j]:
                        good = False
                        break
                    y = (3 * y + 1) // 2 if y & 1 else y // 2
                if good:
                    r = cand
                    break
        x = r
        for _ in range(tt):
            x = (3 * x + 1) // 2 if x & 1 else x // 2
        ks = [j for j, b in enumerate(bits) if b]
        cw = sum(3 ** (al - 1 - i) * 2 ** k for i, k in enumerate(ks))
        assert 2 ** tt * x - 3 ** al * r == cw
        for m in (1, 2, 5):
            assert Fraction(m * 2 ** tt * x, 3 ** al) % 1 == Fraction(m * cw, 3 ** al) % 1
        words += 1
    print("  identity e(m 2^t x / 3^alpha) = e(m C_w / 3^alpha) checked on all %d words of B(%d, %d)" % (words, tt, al))

    # (ii) the normalised sum at frequency m 2^t, by dynamic programming over (length, number of odd letters)
    def ratios(tt, ms):
        al = lowest(tt)
        cnt, sums = {0: 1}, {0: [1 + 0j] * len(ms)}
        for j in range(1, tt + 1):
            ncnt, nsum = {}, {}
            for a, c in cnt.items():
                for b in (0, 1):
                    a2 = a + b
                    if a2 > al or 3 ** a2 <= (1 << j):
                        continue
                    ncnt[a2] = ncnt.get(a2, 0) + c
                    y = math.exp((j - 1) * l2 - (a + 1) * l3) if b else 0.0   # 2^k / 3^(i+1), a real number
                    cur = nsum.setdefault(a2, [0j] * len(ms))
                    for q, m in enumerate(ms):
                        cur[q] += sums[a][q] * cmath.exp(2j * math.pi * m * y)
            cnt, sums = ncnt, nsum
        return al, cnt[al], [abs(v) / cnt[al] for v in sums[al]]

    for tt in ((80, 160) if quick else (160, 320, 640)):
        al, size, vals = ratios(tt, (1, 2, 5))
        assert vals[0] > 2e-3 and vals[0] > 1e5 * size ** -0.5         # no square-root cancellation
        print("  t = %3d, alpha = %3d, |B| = 2^%.0f: |F(m 2^t)|/|B| = %.5f, %.5f, %.5f for m = 1, 2, 5  (|B|^(-1/2) = 2^-%.0f)"
              % (tt, al, math.log2(size), vals[0], vals[1], vals[2], math.log2(size) / 2))


def exp14(quick):
    print("Experiment 14: span of a label in columns, and monotonicity under ballot conditioning")
    from fractions import Fraction
    lg3 = math.log2(3)

    # (i) Lemma 26.K: v_3(n - h) against log_3 of the odd cofactor of the label
    top = 400 if quick else 1200
    worst, nlab = 0.0, 0
    for h in ((1, 5) if quick else (1, 5, 7, 11, 13)):
        seen = set()
        k, m3 = 1, 3
        while k * lg3 + 1 <= top:
            inv2, x = (m3 + 1) // 2, h % m3
            for B in range(1, int(top - k * lg3) + 1):
                x = (x * inv2) % m3
                if (min(x, m3 - x) << 10) < m3:                      # black, eps_0 = 2^-10
                    n = (x << B) if 2 * x <= m3 else (x << B) - (m3 << B)
                    if n in seen:
                        continue
                    seen.add(n)
                    a = abs(n)
                    m0 = a >> ((a & -a).bit_length() - 1)
                    assert m0 < m3                                   # |m_0| < 3^k, as in the proof
                    k0, d = 0, n - h
                    while d % 3 == 0:
                        d //= 3
                        k0 += 1
                    assert k0 >= k
                    worst = max(worst, k0 / max(1.0, math.log(max(m0, h, 3), 3)))
            k += 1
            m3 *= 3
        nlab += len(seen)
    assert worst < 12
    print("  %d labels of black pairs up to scale %d: largest v_3(n-h)/log_3 max(m_0,h,3) = %.2f" % (nlab, top, worst))

    # (ii) Lemma 26.L, in exact rational arithmetic
    th = Fraction(63, 100)
    nstar = 30 if quick else 44
    surv = {}                                    # surv[(tau, a)] = P(ballot at tau+1..nstar | a odd letters among the first tau)

    def sv(tau, a):
        if tau >= nstar:
            return Fraction(1)
        key = (tau, a)
        if key not in surv:
            v = Fraction(0)
            if 3 ** (a + 1) > 2 ** (tau + 1):
                v += th * sv(tau + 1, a + 1)
            if 3 ** a > 2 ** (tau + 1):
                v += (1 - th) * sv(tau + 1, a)
            surv[key] = v
        return surv[key]

    def s_of(tau, a, n):                          # P(Surv | g = n) from the state (tau, a): g' uniform on 1..n-1
        tot = Fraction(0)
        for g1 in range(1, n):
            ok, tt, aa = True, tau, a
            for step in range(n):
                tt += 1
                if step == g1 - 1 or step == n - 1:
                    aa += 1
                if tt <= nstar and 3 ** aa <= 2 ** tt:
                    ok = False
                    break
            if ok:
                tot += sv(tt, aa)
        return tot / (n - 1)

    def pg(n):                                    # P(g = n), g a sum of two geometric gaps
        return (n - 1) * th ** 2 * (1 - th) ** (n - 2)

    states = checks = 0
    low = Fraction(1)
    for tau in range(1, nstar - 12):
        for a in range(1, tau + 1):
            if 3 ** a <= 2 ** tau or sv(tau, a) == 0:
                continue
            ss = [s_of(tau, a, n) for n in range(2, 16)]
            assert all(ss[i + 1] <= ss[i] for i in range(len(ss) - 1))          # s is non-increasing
            states += 1
            if a * lg3 - tau > 1.0001:                                           # height x > 1: part (b)
                tail = sum(pg(n) * s_of(tau, a, n) for n in range(2, 60))
                qg3 = pg(3) * ss[1] / tail                                       # >= Q(g = 3 | state), tail truncated
                assert ss[1] >= th ** 2 * ss[0]
                low = min(low, qg3)
                checks += 1
    assert low >= 2 * th ** 4 * (1 - th)
    print("  Lemma 26.L on %d states (prefix length %d, theta = 0.63): s(n) non-increasing; "
          "Q(g = 3) >= %.3f at the %d states of height > 1 (bound 2 theta^4 (1-theta) = %.3f)"
          % (states, nstar, float(low), checks, float(2 * th ** 4 * (1 - th))))


if __name__ == "__main__":
    t0 = time.time()
    quick = "--quick" in sys.argv
    exp1(12 if quick else 16)
    exp2(9 if quick else 12)
    exp3(10 if quick else 13)
    exp4()
    lv = enumerate_ballot(21 if quick else 24)
    exp5(lv)
    exp6(lv)
    exp7(lv)
    exp8(lv, quick)
    exp9(lv, quick)
    exp10(quick)
    exp11(quick)
    exp12(quick)
    exp13(quick)
    exp14(quick)
    print("All assertions passed in %.1fs." % (time.time() - t0))
