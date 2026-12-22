# Search for primitive rules where det A(M^k alpha) vanishes on one residue class of k but not the other
import random
import search as s
from classify import h3_status
rng = random.Random(7)
found = 0; tested = 0
for trial in range(4000):
    d = rng.choice((3, 4)); l = rng.choice((2, 3, 4))
    sig = [[rng.randrange(d) for _ in range(l)] for _ in range(d)]
    sig[0][0] = 0
    M = [[sig[a].count(b) for b in range(d)] for a in range(d)]
    if not s.primitive(M, d):
        continue
    pi = [rng.randrange(2) for _ in range(d)]
    if len(set(pi)) == 1:
        continue
    tested += 1
    st, zeros = h3_status(sig, pi, 16)
    if st != 'ok':
        continue
    z = set(k for k in zeros if k >= 4)
    if z and len(z) < 13:
        found += 1
        print(sig, pi, sorted(zeros))
    if found >= 5:
        break
print('tested', tested, 'found', found)
