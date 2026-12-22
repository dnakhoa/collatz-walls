# Share of odd n <= x whose orbit never drops to <= M (proxy: exceeds 1e40 first),
# for T_q(n) = n/2 (even), (q n + s)/2 (odd), maps 3x+1, 3x-1, 5x+1.
import sys
CAP = 10**40
def run(q, s, x, Ms, steps=20000):
    out = {}
    for M in Ms:
        above = undecided = 0
        for n in range(M + 1, x + 1, 2):
            v = n; k = 0
            while v > M and v < CAP and k < steps:
                v = v // 2 if v % 2 == 0 else (q * v + s) // 2
                k += 1
            if v >= CAP: above += 1
            elif v > M: undecided += 1
        nodd = (x + 1) // 2
        out[M] = (above, undecided, above / nodd, above / nodd * (M + 1))
    return out
x = int(sys.argv[1])
for name, q, s in [("3x+1", 3, 1), ("3x-1", 3, -1), ("5x+1", 5, 1)]:
    r = run(q, s, x, [10, 30, 100, 300, 1000])
    print(name, " ".join(f"M={M}: above={a} undec={u} share={sh:.4f} share*(M+1)={sm:.2f}" for M, (a, u, sh, sm) in r.items()))
