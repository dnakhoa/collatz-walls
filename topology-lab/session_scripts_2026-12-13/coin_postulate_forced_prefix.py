"""Section 188: an adversarial test of the Coin Postulate (Section 187).
A start is built to follow a chosen periodic pattern for its first P steps (the
unique x in [0, 2^P) with that parity prefix; it is 2-adically within 2^-P of a
rational periodic point).  If structure could persist, this is where: the orbit
shadows a cycle of the rational map for P steps.  Measured: frequency of odd steps
on steps [P + 2000, P + 20000), as z = (ones - n/2)/(sqrt(n)/2).
Fixed first: maps (5,1), (7,1), (9,1); P = 300; patterns = all binary words of
length 7 with 3, 4 or 5 ones (density 0.43 to 0.71), 91 words; x must escape
(exceed 2^600 after the prefix) to count.
Replication, fixed after the first run showed means near -0.23 for q = 5, 7:
words of length 9 with 4, 5 or 6 ones (336 words).
usage: python3 coin_postulate_forced_prefix.py [LW ONES]"""
import math, itertools, sys
LW = int(sys.argv[1]) if len(sys.argv) > 1 else 7
ONES = tuple(map(int, sys.argv[2].split(','))) if len(sys.argv) > 2 else (3, 4, 5)
P = 300; T = 20000; T0 = 2000
def start(q, d, word):
    x = 0
    for i in range(P):
        y = x
        for _ in range(i): y = (q * y + d) >> 1 if y & 1 else y >> 1
        if (y & 1) != word[i % len(word)]: x += 1 << i
    return x
pats = [w for w in itertools.product((0, 1), repeat=LW) if sum(w) in ONES]
for q, d in [(5, 1), (7, 1), (9, 1)]:
    zs = []; noesc = 0; bad = 0
    for w in pats:
        x = start(q, d, w); bits = []
        for t in range(P + T):
            b = x & 1; bits.append(b); x = (q * x + d) >> 1 if b else x >> 1
        if any(bits[i] != w[i % LW] for i in range(P)): bad += 1
        if x.bit_length() < 600: noesc += 1; continue
        seg = bits[P + T0:]; n = len(seg); zs.append((sum(seg) - n / 2) / (math.sqrt(n) / 2))
    m = sum(zs) / len(zs); sd = math.sqrt(sum((z - m) ** 2 for z in zs) / len(zs))
    print('q=%d d=%d: patterns %d, prefix wrong %d, not escaped %d | z mean %+.3f sd %.3f max|z| %.2f share |z|>2 %.3f' % (
        q, d, len(pats), bad, noesc, m, sd, max(abs(z) for z in zs), sum(abs(z) > 2 for z in zs) / len(zs)))
