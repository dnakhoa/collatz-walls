"""Section 187: test of the Coin Postulate on the maps where it is not empty.
Postulate: for odd q >= 3, odd d >= 1, an orbit of T(x) = x/2 (x even), (q x + d)/2
(x odd) on the integers that is not eventually periodic has odd steps with
frequency tending to 1/2.
Fixed before running: maps (q,d) below; starts = odd x in [1, 999] prime to d;
T = 20000 steps; an orbit counts as 'escaped' if it exceeds 2^600 within T steps (never seen to
return), as periodic if a value below 2^60 repeats; starts whose orbits merge
(same first value above 2^200) are counted once; frequency measured on steps [2000, 20000), z = (ones - n/2)/(sqrt(n)/2).
Also pooled 3-block counts over escaped orbits (8 cells, expected equal).
Under the postulate plus coin statistics, z is roughly standard normal; a falsifier
is an escaped orbit with |z| large (frequency away from 1/2, e.g. 0.45 gives z = -13).
usage: python3 coin_postulate_test.py [XMAX q,d q,d ...]   (second run, chosen after the first:
multipliers near powers of two and d sharing a factor with q, as the likeliest places for a bias)"""
import math, sys
MAPS = [(5, 1), (7, 1), (9, 1), (11, 1), (5, 3), (7, 5), (13, 1), (3, 1), (3, 5), (3, 7)]
if len(sys.argv) > 1: MAPS = [tuple(map(int, a.split(','))) for a in sys.argv[2:]]
XMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
T = 20000; T0 = 2000; BIG = 1 << 600; KEYBIG = 1 << 200; SMALL = 1 << 60
for q, d in MAPS:
    esc = 0; per = 0; und = 0; dup = 0; zs = []; blocks = [0] * 8; worst = (0, None)
    seen_keys = set()
    for x0 in range(1, XMAX, 2):
        if math.gcd(x0, d) != 1: continue
        x = x0; bits = []; big = False; seen = set(); cyc = False; key = None
        for t in range(T):
            b = x & 1; bits.append(b)
            x = (q * x + d) >> 1 if b else x >> 1
            if x > BIG: big = True
            if key is None and x > KEYBIG: key = x
            if not big and x < SMALL:
                if x in seen: cyc = True; break
                seen.add(x)
        if cyc: per += 1; continue
        if not big: und += 1; continue
        if key in seen_keys: dup += 1; continue      # merged with an earlier start: same orbit
        seen_keys.add(key)
        esc += 1
        seg = bits[T0:]; n = len(seg); h = sum(seg); z = (h - n / 2) / (math.sqrt(n) / 2); zs.append(z)
        if abs(z) > abs(worst[0]): worst = (z, x0)
        for i in range(0, n - 2, 3): blocks[seg[i] * 4 + seg[i + 1] * 2 + seg[i + 2]] += 1
    if not zs: print('q=%d d=%d: escaped 0, periodic %d, undecided %d  (postulate empty here)' % (q, d, per, und)); continue
    m = sum(zs) / len(zs); sd = math.sqrt(sum((z - m) ** 2 for z in zs) / len(zs))
    tot = sum(blocks); e = tot / 8; chi = sum((c - e) ** 2 / e for c in blocks)
    print('q=%d d=%d: distinct escaped %d (merged dupes %d) periodic %d undecided %d | z mean %+.3f sd %.3f max|z| %.2f (start %s) | share |z|>2: %.3f | 3-block chi2(7 df) %.1f' % (
        q, d, esc, dup, per, und, m, sd, abs(worst[0]), worst[1], sum(abs(z) > 2 for z in zs) / len(zs), chi))
