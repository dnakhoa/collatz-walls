#!/usr/bin/env python3
"""Stage 38 lab: Collatz with a coin attached to every integer.

For a function w: N -> {0,1} put

    G_w(y) = T(y) + 2*w(y),   T(y) = y/2 (y even), (3y+1)/2 (y odd).

So even y goes to y/2 or y/2 + 2 and odd y to (3y+1)/2 or (3y+5)/2, the choice
being fixed once and for all by the bit attached to y.  w = 0 is the Collatz map.

Checks (each prints PASS/FAIL; exit status 0 only if all pass):
  1. the identity  parity(T(y)) = bit 1 of y  for all y < 2^16, hence
     parity(G_w(G_w(y))) = bit1(T(y)) XOR w(y);
  2. for pseudo-random w with P(w = 1) = p: every n <= N has an eventually
     periodic orbit; the cycles are listed.  Parities are then sampled on
     windows of fixed length from 200 pseudo-random 1000-bit starts (no stopping
     rule, which would bias them; far apart, because neighbouring starts merge):
     fair and uncorrelated at p = 1/2;
  3. each cycle found satisfies 0 < L*log2 - k*log3 <= 4L/m (L steps, k odd,
     least element m), the inequality the finiteness proof uses;
  4. the two partial-randomisation games of the write-up have worst-case
     frequencies of odd steps 2/3 and 3/4 (value iteration);
  5. a w supported on one orbit makes that orbit increase for ever (300 steps
     checked), so members with a divergent orbit sit next to w = 0;
  6. block kicks (w uniform in [0, 2^J) with probability p, else 0): a uniform
     kick makes each of the next J parities fair (exhaustive, J = 7), and the
     orbits of 1..20000 settle at p = 0.1, J = 14;
  7. the depth game: an opponent sets bit j of the value at every step, the
     coin flips bit 1 with probability p.  Its value is 1 - p at depth 2 and
     crosses log_3 2 between the two listed p at depths 4, 8, 12, 16 (numpy);
  9. the opponent that wins the depth game at depth 16, p = 0.085 keeps the
     state, read as a signed integer, on the negative cycles -1 and -5, -7, -10
     (printed after check 7);
  13. Hypothesis S of item 17 on structured top halves (evidence, not proof);
  12. the drift bounds of items 15 and 17 and the labelled chain at (3, 0.9);
  11. with no opponent, the largest bias of the parity 24 steps ahead and the
     state that attains it (it falls into the cycle 1, 2);
  10. labels that thin out (probability 3/log2 y, uniform below y^0.9): the
     orbits of 1..20000 settle and 2000-bit starts shrink;
  8. the same fair coin on 3x - 1 (all orbits of 1..20000 settle) and on
     5x + 1 (a positive share of 1..2000 passes 2^400).

       python3 quenched_bit_lab.py cover   certifies the depth-game value below
       log_3 2 on whole intervals of p: depth 12 on [0.118, 0.5], depth 18 on
       [0.085, 0.118], depth 22 on [0.074, 0.085] (numpy; minutes; under 1 GB)
Usage: python3 quenched_bit_lab.py [N]      (default N = 200000; about 40 s)
The pseudo-random bits come from a fixed 64-bit mixer, so runs are repeatable.
Nothing here is a proof; the proofs are in OPEN_BARRIER.md, Section 38.
"""
import math
import sys

MASK = (1 << 64) - 1


def mix(x):
    """splitmix64 finaliser."""
    x = (x + 0x9E3779B97F4A7C15) & MASK
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK
    return x ^ (x >> 31)


def make_w(p, seed):
    """A fixed pseudo-random bit for every positive integer, P(bit = 1) = p.
    The whole integer is hashed, limb by limb: a bit that depended only on
    y mod 2^64 would be shared by integers with the same low limbs, and orbits
    of structured starts (10^300 + j, say) do share them for a while."""
    thr = int(p * (1 << 64))
    s = mix(seed + 12345)

    def w(y):
        h = mix((y & MASK) ^ s)
        y >>= 64
        while y:
            h = mix(h ^ (y & MASK))
            y >>= 64
        return 1 if h < thr else 0

    return w


def make_block_w(p, J, seed):
    """Block kicks: with probability p the value is uniform in [0, 2^J), else 0."""
    thr = int(p * (1 << 64))
    s1, s2 = mix(seed + 777), mix(seed + 999)

    def h(y, s):
        v = mix((y & MASK) ^ s)
        y >>= 64
        while y:
            v = mix(v ^ (y & MASK))
            y >>= 64
        return v

    def w(y):
        if h(y, s1) >= thr:
            return 0
        return h(y, s2) >> (64 - J)

    return w


def depth_game(np, j, p, iters=4000, tol=2e-9, with_slope=False):
    """Largest long-run frequency of odd values when an opponent chooses bit j of
    the current value at every step and bit 1 of the next value is flipped with
    probability p.  State: the value mod 2^j.  Returns (lower, upper) bounds on
    the optimal average reward from relative value iteration: for any h, the
    optimum lies between min and max of (Th - h)."""
    n = 1 << j
    s = np.arange(n, dtype=np.int64)
    nx = []
    for a in (0, 1):
        x = s + (a << j)
        t = np.where(x & 1, (3 * x + 1) >> 1, x >> 1)
        nx.append((t % n, (t + 2) % n))
    r = (s & 1).astype(float)
    h = np.zeros(n)
    lo = hi = 0.0
    for _ in range(iters):
        v = r + h
        new = np.maximum((1 - p) * v[nx[0][0]] + p * v[nx[0][1]],
                         (1 - p) * v[nx[1][0]] + p * v[nx[1][1]])
        d = new - h
        lo, hi = float(d.min()), float(d.max())
        h = new - new[0]
        if hi - lo < tol:
            break
    # report the bounds for the final h itself, so that the slope below and the
    # upper bound refer to the same function
    v = r + h
    d = np.maximum((1 - p) * v[nx[0][0]] + p * v[nx[0][1]],
                   (1 - p) * v[nx[1][0]] + p * v[nx[1][1]]) - h
    lo, hi = float(d.min()), float(d.max())
    if not with_slope:
        return lo, hi
    slope = max(float(np.abs(v[nx[a][1]] - v[nx[a][0]]).max()) for a in (0, 1))
    return lo, hi, slope


def cover(j, a, b):
    """Certify value(depth j, p) < log_3 2 for every p in [a, b].  With h fixed,
    the upper bound max(Th - h) moves by at most |p' - p| * slope when p moves,
    slope = max |v(next with flip) - v(next without)|, v = parity + h.  So each
    evaluation at p covers [p, p + (log_3 2 - upper) / (2 slope)], on which the
    bound stays at least half the margin below log_3 2."""
    import numpy as np
    th = math.log(2, 3)
    p, n, worst = a, 0, 1.0
    while p < b:
        _, hi, slope = depth_game(np, j, p, with_slope=True)
        n += 1
        margin = th - hi - 1e-9
        if margin <= 0:
            print(f"cover depth {j}: FAIL at p = {p:.6f}, upper bound {hi:.6f}")
            return False
        worst = min(worst, margin)
        p += margin / (2 * slope)      # keeps half the margin on the interval
    print(f"cover depth {j}: value < log_3 2 for all p in [{a}, {b}] "
          f"({n} evaluations, smallest margin {worst:.5f}): PASS", flush=True)
    return True


def T(y):
    return y >> 1 if y % 2 == 0 else (3 * y + 1) >> 1


def survey(w, N, cap_bits=200, cap_steps=100000):
    """Orbits of 1..N under G_w.  Returns (cycles, stats) where cycles maps the
    least element of each cycle to (length, number of odd elements)."""
    cycles = {}
    bad = 0            # orbits that hit a cap: neither periodic nor below n
    max_steps = 0
    cap = 1 << cap_bits
    for n in range(1, N + 1):
        y = n
        seen = {}
        t = 0
        while True:
            if y < n:
                break                      # joins an orbit already settled
            if y in seen:                  # closed a cycle with all values >= n
                start = seen[y]
                cyc = [v for v, i in seen.items() if i >= start]
                m = min(cyc)
                cycles[m] = (len(cyc), sum(v & 1 for v in cyc))
                break
            if y > cap or t > cap_steps:
                bad += 1
                break
            seen[y] = t
            y = T(y) + 2 * w(y)
            t += 1
        max_steps = max(max_steps, t)
    return cycles, dict(bad=bad, max_steps=max_steps)


def window_parities(w, starts, steps):
    """Parities at steps 2..steps-1 of the orbits of the given starts (fixed
    length, no stopping).  The starts must be far apart: under G_w neighbouring
    integers merge within a few steps (an even y with w(y) = 1 and y + 4 with
    w(y+4) = 0 have the same image), and merged orbits are not independent
    samples.  Returns (frequency of odd, lag-1 correlation, largest
    |frequency at one step - 1/2| over the steps, number of distinct end values)."""
    pair = [[0, 0], [0, 0]]
    col = [0] * steps
    ends = set()
    for n in starts:
        y = n
        prev = None
        for t in range(steps):
            if t >= 2:
                e = y & 1
                col[t] += e
                if prev is not None:
                    pair[prev][e] += 1
                prev = e
            y = T(y) + 2 * w(y)
        ends.add(y)
    tot = sum(map(sum, pair))
    p1 = (pair[0][1] + pair[1][1]) / tot
    corr = (pair[1][1] / tot - p1 * p1) / (p1 * (1 - p1))
    dev = max(abs(c / len(starts) - 0.5) for c in col[2:])
    return p1, corr, dev, len(ends)


def worst_case_frequency(random_after, iters=4000):
    """Average-reward value iteration for the game: the state is the last two
    parities (a, b); if random_after(a, b) the next parity is a fair coin,
    otherwise an adversary chooses it.  Reward = the parity."""
    states = [(a, b) for a in (0, 1) for b in (0, 1)]
    h = {s: 0.0 for s in states}
    g = 0.0
    for _ in range(iters):
        new = {}
        for (a, b) in states:
            vals = [e + h[(b, e)] for e in (0, 1)]
            new[(a, b)] = 0.5 * (vals[0] + vals[1]) if random_after(a, b) else max(vals)
        g = new[(0, 0)] - h[(0, 0)]
        base = new[(0, 0)]
        h = {s: v - base for s, v in new.items()}
    return g


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "cover":
        # python3 quenched_bit_lab.py cover [depth a b ...]: interval certificates
        args = sys.argv[2:] or ["12", "0.118", "0.5", "18", "0.085", "0.118",
                                "22", "0.074", "0.085"]
        good = True
        for i in range(0, len(args), 3):
            good &= cover(int(args[i]), float(args[i + 1]), float(args[i + 2]))
        print("ALL PASS" if good else "SOME CHECK FAILED")
        sys.exit(0 if good else 1)
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
    ok = True

    # 1. parity identity
    good = all((T(y) & 1) == ((y >> 1) & 1) for y in range(1, 1 << 16))
    w = make_w(0.5, 7)
    good2 = True
    for y in range(1, 1 << 16):
        g1 = T(y) + 2 * w(y)
        g2 = T(g1) + 2 * w(g1)
        if (g2 & 1) != (((T(y) >> 1) & 1) ^ w(y)):
            good2 = False
            break
    print(f"1. parity(T(y)) = bit1(y) for y < 2^16: {'PASS' if good else 'FAIL'};"
          f" parity(G(G(y))) = bit1(T(y)) xor w(y): {'PASS' if good2 else 'FAIL'}")
    ok &= good and good2

    # 2, 3. surveys
    print(f"2. orbits of 1..{N} under G_w, w pseudo-random with P(w=1) = p")
    print("   p      seed  not-settled  cycles  largest least element  longest run"
          "   | 200 pseudo-random 1000-bit starts, 1500 steps: freq(odd)  "
          "corr(lag 1)  max dev per step  distinct ends")
    starts = []
    for j in range(200):                      # 200 pseudo-random 1000-bit starts
        v = 1
        for i in range(16):
            v = (v << 64) | mix(1000003 * j + i)
        starts.append(v >> 25)
    for p in (0.5, 0.4, 0.25, 0.1, 0.02, 0.0):
        for seed in ((0, 1, 2) if p > 0 else (0,)):
            wf = make_w(p, seed) if p > 0 else (lambda y: 0)
            cyc, st = survey(wf, N)
            f, corr, dev, ends = window_parities(wf, starts, 1500)
            print(f"   {p:<5}  {seed:<4}  {st['bad']:<11}  {len(cyc):<6}  "
                  f"{max(cyc):<21}  {st['max_steps']:<13} | {f:.4f}     "
                  f"{corr:+.4f}      {dev:.4f}            {ends}")
            ok &= st["bad"] == 0
            for m, (L, k) in sorted(cyc.items()):
                lam = L * math.log(2) - k * math.log(3)
                if not (0 < lam <= 4 * L / m + 1e-12):
                    print(f"   FAIL cycle inequality at m={m}, L={L}, k={k}")
                    ok = False
            if p == 0.5:
                # 200 orbits x 1498 steps: standard error about 0.0009 for the
                # frequency, 0.0018 for the correlation, 0.035 for one step
                ok &= (abs(f - 0.5) < 0.004 and abs(corr) < 0.008 and dev < 0.16
                       and ends == len(starts))
            if p == 0.5 and seed == 0:
                print("      cycles (least element: length, odd elements):",
                      ", ".join(f"{m}: {L}, {k}" for m, (L, k) in sorted(cyc.items())))
    print("3. all orbits settled, every cycle found satisfies "
          "0 < L log 2 - k log 3 <= 4L/m, parities fair at p = 1/2:",
          "PASS" if ok else "FAIL")

    # 4. partial randomisation games
    g_odd = worst_case_frequency(lambda a, b: a == 1)        # coin two steps after an odd step
    g_11 = worst_case_frequency(lambda a, b: a == 1 and b == 1)  # coin after two odd steps
    g_all = worst_case_frequency(lambda a, b: True)
    t4 = abs(g_odd - 2 / 3) < 1e-6 and abs(g_11 - 3 / 4) < 1e-6 and abs(g_all - 0.5) < 1e-6
    print(f"4. worst-case frequency of odd steps: coin everywhere {g_all:.6f}, "
          f"coin after an odd step {g_odd:.6f} (2/3), coin after two odd steps "
          f"{g_11:.6f} (3/4); log_3 2 = {math.log(2, 3):.6f}: {'PASS' if t4 else 'FAIL'}")
    ok &= t4

    # 5. a member with an increasing orbit, differing from w = 0 on one orbit only
    y = 7
    support = []
    steps = 300
    inc = True
    for _ in range(steps):
        t = T(y)
        # choose w(y) so that the value after next is odd: bit 1 of G(y) must be 1
        b = 0 if (t >> 1) & 1 else 1
        if b:
            support.append(y)
        nxt = t + 2 * b
        if _ >= 2 and not (y & 1):
            inc = False
        y = nxt
    below = sum(1 for v in support if v <= 10 ** 6)
    t5 = inc and y.bit_length() > 150
    print(f"5. forcing every parity from step 2 on to be odd from 7: after {steps} "
          f"steps the value has {y.bit_length()} bits; w = 1 at {len(support)} "
          f"points, {below} of them below 10^6: {'PASS' if t5 else 'FAIL'}")
    ok &= t5

    # 6. block kicks: a uniform J-bit kick makes each of the next J parities fair
    J = 7
    t6 = True
    for v in range(1 << (J + 1)):
        cnt = [0] * (J + 1)
        for u in range(1 << J):
            y = v + 2 * u
            for k in range(1, J + 1):
                y = T(y)
                cnt[k] += y & 1
        if any(c != 1 << (J - 1) for c in cnt[1:]):
            t6 = False
            break
    pb, Jb = 0.1, 14
    wb = make_block_w(pb, Jb, 0)
    cyc, st = survey(wb, min(N, 20000))
    bound = 0.5 * (1 + (1 - pb) ** Jb)
    t6 &= st["bad"] == 0 and bound < math.log(2, 3)
    print(f"6. block kicks: for every v mod 2^{J + 1} and 1 <= k <= {J}, exactly half "
          f"of the u < 2^{J} make T^k(v + 2u) odd: {'yes' if t6 else 'NO'}; p = {pb}, "
          f"J = {Jb}: bound (1 + (1-p)^J)/2 = {bound:.4f} < log_3 2, orbits of "
          f"1..{min(N, 20000)} not settled: {st['bad']}, cycles: {len(cyc)}: "
          f"{'PASS' if t6 else 'FAIL'}")
    ok &= t6

    # 7. the game where the opponent sets only bit j of the current value
    try:
        import numpy as np
    except ImportError:
        np = None
    if np is None:
        print("7. depth game: skipped (numpy not installed)")
    else:
        th = math.log(2, 3)
        lo2, hi2 = depth_game(np, 2, 0.3)
        t7 = abs(hi2 - 0.7) < 1e-9 and abs(lo2 - 0.7) < 1e-9
        rows = []
        for j, p_ok, p_no in ((4, 0.26, 0.25), (8, 0.165, 0.155), (12, 0.118, 0.110),
                              (16, 0.092, 0.088)):
            _, hi_ok = depth_game(np, j, p_ok)
            lo_no, _ = depth_game(np, j, p_no)
            t7 &= hi_ok < th - 1e-6 and lo_no > th + 1e-6
            rows.append(f"depth {j}: value <= {hi_ok:.4f} at p = {p_ok}, "
                        f">= {lo_no:.4f} at p = {p_no}")
        print(f"7. depth game (opponent sets bit j, coin flips bit 1 with probability "
              f"p); value at depth 2, p = 0.3: {hi2:.6f} (= 1 - p); "
              + "; ".join(rows) + f"; log_3 2 = {th:.4f}: {'PASS' if t7 else 'FAIL'}")
        ok &= t7

        # 9. where the winning opponent keeps the state (depth 16, p = 0.085)
        j9, p9, n9 = 16, 0.085, 1 << 16
        s9 = np.arange(n9, dtype=np.int64)
        nx9 = []
        for a9 in (0, 1):
            x9 = s9 + (a9 << j9)
            t9 = np.where(x9 & 1, (3 * x9 + 1) >> 1, x9 >> 1)
            nx9.append((t9 % n9, (t9 + 2) % n9))
        r9 = (s9 & 1).astype(float)
        h9 = np.zeros(n9)
        for _ in range(3000):
            v9 = r9 + h9
            q0 = (1 - p9) * v9[nx9[0][0]] + p9 * v9[nx9[0][1]]
            q1 = (1 - p9) * v9[nx9[1][0]] + p9 * v9[nx9[1][1]]
            new9 = np.maximum(q0, q1)
            d9 = new9 - h9
            h9 = new9 - new9[0]
            if d9.max() - d9.min() < 1e-9:
                break
        pol = (q1 > q0).astype(np.int64).tolist()
        tab = [[nx9[a9][f].tolist() for f in (0, 1)] for a9 in (0, 1)]
        thr9 = int(p9 * (1 << 64))
        st, steps9, odd9, at_m1, at_c5, neg = 1, 500000, 0, 0, 0, 0
        for t in range(steps9):
            sg = st - n9 if st >= n9 // 2 else st
            odd9 += st & 1
            at_m1 += sg == -1
            at_c5 += sg in (-5, -7, -10)
            neg += -200 <= sg < 0
            st = tab[pol[st]][1 if mix(t + 424242) < thr9 else 0][st]
        f9 = odd9 / steps9
        t9ok = (f9 > math.log(2, 3) and at_m1 / steps9 > 0.2 and at_c5 / steps9 > 0.12
                and neg / steps9 > 0.5)
        print(f"9. optimal opponent at depth {j9}, p = {p9}, {steps9} steps: odd frequency "
              f"{f9:.4f}; state read as a signed integer is -1 for {at_m1 / steps9:.3f} of "
              f"the time, on -5, -7, -10 for {at_c5 / steps9:.3f}, in [-200, 0) for "
              f"{neg / steps9:.3f}: {'PASS' if t9ok else 'FAIL'}")
        ok &= t9ok

    # 11. bias of the parity j steps ahead with no opponent, and its slow mode
    if np is not None:
        import itertools
        p11, J11 = 0.1, 24
        bb = np.array([1.0, -1.0])
        sup11 = {}
        for i in range(1, J11 + 1):
            half = 1 << i
            w11 = (1 - p11) * bb + p11 * np.roll(bb, -2)
            nb = np.empty(2 * half)
            kk = np.arange(half)
            nb[0::2] = w11                  # start 2k   -> k
            nb[1::2] = w11[(3 * kk + 2) % half]   # start 2k+1 -> 3k+2
            bb = nb
            sup11[i] = float(np.abs(bb).max())
        x11 = int(np.argmax(np.abs(bb)))

        def word(y, flips=()):
            out = []
            for t in range(J11 + 1):
                out.append(y & 1)
                y = T(y) + (2 if t in flips else 0)
            return out

        base = word(x11)
        one = sum(word(x11, (t,))[J11] != base[J11] for t in range(J11 - 1))
        two = sum(word(x11, c)[J11] != base[J11]
                  for c in itertools.combinations(range(J11 - 1), 2))
        path = [x11]
        for _ in range(4):
            path.append(T(path[-1]))
        t11 = (abs(sup11[24] - 0.5534) < 5e-4 and abs(sup11[8] - 0.7349) < 5e-4
               and [v % 1024 for v in path[1:4]] == [4, 2, 1] and one == 2 and two == 45)
        print(f"11. no opponent, p = {p11}: largest bias of the parity j steps ahead is "
              f"{sup11[8]:.4f}, {sup11[16]:.4f}, {sup11[24]:.4f} at j = 8, 16, 24; at j = 24 "
              f"it is attained at x = {x11}, whose path mod 1024 continues "
              f"{[v % 1024 for v in path[1:5]]}; single flips changing the parity at step "
              f"24: {one} of 23, pairs: {two} of 253; odd share of the path "
              f"{sum(base) / len(base):.2f}: {'PASS' if t11 else 'FAIL'}")
        ok &= t11

    # 10. thinning labels: nonzero with probability 3/log2(y), then uniform below
    # 2^J with J = floor(0.9 log2 y); the labelled set has density zero
    s1, s2 = mix(31337), mix(31338)

    def hh(y, sd):
        v = mix((y & MASK) ^ sd)
        y >>= 64
        while y:
            v = mix(v ^ (y & MASK))
            y >>= 64
        return v

    def w_thin(y):
        L = y.bit_length()
        if L < 4 or hh(y, s1) >= int(min(1.0, 3.0 / L) * (1 << 64)):
            return 0
        J = (9 * L) // 10
        v, need, k = 0, J, 0
        while need > 0:                       # J pseudo-random bits
            v = (v << 64) | hh(y, s2 + k)
            need -= 64
            k += 1
        return v >> (-need)

    cyc10, st10 = survey(w_thin, min(N, 20000))
    # long windows from 40 pseudo-random 2000-bit starts: odd frequency and
    # the share of labelled points met
    odd10 = lab10 = tot10 = 0
    drop10 = 0
    for jj in range(40):
        y = 1
        for i in range(32):
            y = (y << 64) | mix(555 * jj + i)
        b0 = y.bit_length()
        for _ in range(3000):
            odd10 += y & 1
            tot10 += 1
            wv = w_thin(y)
            lab10 += wv != 0
            y = T(y) + 2 * wv
        drop10 += y.bit_length() < b0
    f10 = odd10 / tot10
    t10 = st10["bad"] == 0 and f10 < math.log(2, 3) - 0.05 and drop10 == 40
    print(f"10. thinning labels (probability 3/log2 y, size below y^0.9): orbits of "
          f"1..{min(N, 20000)} not settled: {st10['bad']}, cycles: {len(cyc10)}; from 40 "
          f"2000-bit starts over 3000 steps: odd frequency {f10:.4f}, labelled share "
          f"{lab10 / tot10:.4f}, starts that ended shorter: {drop10}/40: "
          f"{'PASS' if t10 else 'FAIL'}")
    ok &= t10

    # 8. the same coin on the sibling maps 3x - 1 and 5x + 1
    def escapes(mult, add, w, top, cap_bits=400):
        # fate[n] = 1 if the orbit of n passes 2^cap_bits; an orbit that falls
        # below its start inherits the fate of the smaller number
        fate = [0] * (top + 1)
        for n in range(1, top + 1):
            y, seen = n, set()
            while True:
                if y < n:
                    fate[n] = fate[y]
                    break
                if y in seen:
                    break
                if y.bit_length() > cap_bits:
                    fate[n] = 1
                    break
                seen.add(y)
                y = ((mult * y + add) // 2 if y & 1 else y // 2) + 2 * w(y)
        return sum(fate)

    w8 = make_w(0.5, 0)
    e_minus = escapes(3, -1, w8, 20000)
    e_five = escapes(5, 1, w8, 2000)
    t8 = e_minus == 0 and e_five > 200
    print(f"8. fair coin on the siblings: 3x - 1, starts 1..20000 exceeding 2^400: "
          f"{e_minus}; 5x + 1, starts 1..2000 exceeding 2^400: {e_five} "
          f"(drift (log 5)/2 - log 2 = {math.log(5) / 2 - math.log(2):+.3f} per step): "
          f"{'PASS' if t8 else 'FAIL'}")
    ok &= t8

    # 12. drift of ln(bit length) from one label to the next (item 15, passes 3-4;
    #     item 17): closed forms, and the labelled chain itself at (3, 0.9)
    import random as _r
    dd = 1 - math.log2(3) / 2
    gg = math.log2(1.5)

    def drift4(c, a):                       # fourth pass, bound on E phi
        l = 1 - dd * a
        return gg * l ** (c / dd) * l / (c - gg) - (1 - l ** (c / dd + 1)) * dd / (c + dd)

    def drift17(c, beta):                   # item 17, bound on E ln(L'/L)
        return (gg * beta ** (c / dd) - dd * (1 - beta ** (c / dd))) / c

    kk = dd * math.log((dd + gg) / dd)
    rng = _r.Random(11)
    logs = []
    while len(logs) < 1500:                 # pooled over fresh 3000-bit starts
        y = rng.getrandbits(3000) | (1 << 2999) | 1
        lcyc = None
        while len(logs) < 1500 and y.bit_length() > 1000:
            lb = y.bit_length()
            w12 = 0
            if rng.random() < min(1.0, 3 / lb):
                if lcyc is not None:
                    logs.append(math.log(lb / lcyc))
                lcyc = lb
                w12 = rng.getrandbits(int(0.9 * lb))
            y = T(y) + 2 * w12
    sim = sum(logs) / len(logs)
    t12 = (abs(drift4(3, 0.9) + 0.0521) < 2e-4 and abs(drift4(160, 0.01) + 0.000297) < 2e-6
           and abs(kk - 0.27806) < 1e-5
           and abs(kk / math.log(1 / (1 - dd)) - 1.1955) < 1e-4
           and abs(drift17(0.3, 0.1) + 0.59706) < 1e-5
           and drift17(0.13, 0.1) < 0 < drift17(0.11, 0.1)
           and sim < drift4(3, 0.9) and len(logs) == 1500)
    print(f"12. label drift: fourth-pass bound at (3, 0.9) {drift4(3, 0.9):+.4f}, at "
          f"(160, 0.01) {drift4(160, 0.01):+.6f}; item 17 constant {kk:.4f}, Terras "
          f"threshold {kk / math.log(1 / (1 - dd)):.4f}; labelled chain at (3, 0.9) from "
          f"3000-bit starts, {len(logs)} cycles, mean ln(L'/L) {sim:+.4f}: "
          f"{'PASS' if t12 else 'FAIL'}")
    ok &= t12

    # 13. Hypothesis S on structured top halves: a = 0.5, beta = 0.3, L = 1600
    ls, steps13 = 1600, int(0.7 / dd * 1600)
    worst13, ends13 = 0.0, []
    for top in ((1 << ls) - 1, 1 << (ls - 1), int("10" * (ls // 2), 2)):
        v13 = (top >> 801) << 801
        for _ in range(40):
            y = v13 + 2 * rng.getrandbits(800) + rng.getrandbits(1)
            for t in range(1, steps13 + 1):
                y = T(y)
                if t % 16 == 0:
                    worst13 = max(worst13, abs(y.bit_length() - (ls - dd * t)) / ls)
            ends13.append(y.bit_length() / ls)
    t13 = worst13 < 0.2 and abs(sum(ends13) / len(ends13) - 0.3) < 0.03
    print(f"13. Hypothesis S, three structured top halves of 1600 bits, lower half "
          f"random, {steps13} steps, 40 draws each: largest deviation of the length from "
          f"the typical line {worst13:.3f} L; mean end length "
          f"{sum(ends13) / len(ends13):.3f} L (0.3 predicted): {'PASS' if t13 else 'FAIL'}")
    ok &= t13

    print("ALL PASS" if ok else "SOME CHECK FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
