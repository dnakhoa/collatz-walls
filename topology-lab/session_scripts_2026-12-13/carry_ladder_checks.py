"""Checks for the carry-depth ladder (see carry_ladder.py).
1. loss formula: a [+]_d b = a + b - sum over carry chains that travel more than d of 2^(g+d+1), g = generating bit.
2. depth 1: bit length never increases.  3. depth 2: length grows on an odd step iff the top two bits are 11,
   and never on two consecutive odd steps.  4. sweep to N: every orbit bounded?  usage: carry_ladder_checks.py N"""
import sys, random
from carry_ladder import addd, T
def loss(a, b, d):
    tot = 0; c = 0; age = 0; i = 0
    while (a >> i) or (b >> i) or c:
        x, y = (a >> i) & 1, (b >> i) & 1
        if c and age == d + 1: tot += 1 << i          # carry arriving after travelling d+1 places: dropped there
        if x & y: c, age = 1, 1                        # generate (restarts the chain)
        elif c and (x ^ y): age += 1                   # propagate
        else: c, age = 0, 0
        i += 1
    return tot
random.seed(1); bad = 0; cases = 0
for d in range(0, 9):
    for _ in range(40000):
        a = random.getrandbits(random.randint(1, 40)); b = random.getrandbits(random.randint(1, 40)); cases += 1
        if addd(a, b, d) != a + b - loss(a, b, d): bad += 1
print("1. loss formula: %d cases, %d failures" % (cases, bad))
N = int(sys.argv[1])
print("2. depth 1 length increases below %d:" % min(N, 10**6), sum(1 for n in range(1, min(N, 10**6)) if T(n, 1).bit_length() > n.bit_length()))
v = 0; cons = 0
for n in range(3, min(N, 10**6), 2):
    L = n.bit_length(); g = T(n, 2).bit_length() > L
    if g != ((n >> (L - 2)) == 3): v += 1
print("3. depth 2 'grows iff top bits 11' violations:", v)
for d in (2, 3, 4, 5):
    worst = (0, 0); maxlen = 0; oddfrac = (0, 0, 0); cons = 0
    for n in range(1, N, 2) if d else []:
        x = n; steps = 0; odd = 0; L0 = n.bit_length(); mx = 0; lastgrow = False
        while x >= n and steps < 5000 and x:           # run until the orbit drops below its start (or dies)
            if x & 1:
                y = T(x, d); odd += 1; gr = y.bit_length() > x.bit_length()
                if d == 2 and gr and lastgrow: cons += 1
                lastgrow = gr; x = y
            else: x >>= 1
            steps += 1; mx = max(mx, x.bit_length() - L0)
            if steps == 1 and x < n: break
        if steps >= 5000: print("   d=%d n=%d: no drop below start in 5000 steps" % (d, n))
        if mx > worst[0]: worst = (mx, n)
        if steps > maxlen: maxlen = steps; oddfrac = (n, steps, odd)
    print("4. d=%d odd n<%d: max excess bits %d (n=%d); longest time to drop below start %d steps (n=%d, %d odd); consecutive growth at d=2: %d"
          % (d, N, worst[0], worst[1], oddfrac[1], oddfrac[0], oddfrac[2], cons), flush=True)
