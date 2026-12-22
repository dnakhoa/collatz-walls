import numpy as np, sys
def run(p, J):
    b = np.array([1.0, -1.0]); out = {}
    for i in range(1, J + 1):
        half = 1 << i
        w = (1 - p) * b; w[:-2] += p * b[2:]; w[-2:] += p * b[:2]
        del b
        nb = np.empty(2 * half)
        nb[0::2] = w
        k1 = (half - 2 + 2) // 3
        while 3 * k1 + 2 < half: k1 += 1
        while k1 > 0 and 3 * (k1 - 1) + 2 >= half: k1 -= 1
        # index 3k+2 mod half for k < half: three passes of a stride-3 slice
        pos = 0; start = 2
        while pos < half:
            seg = w[start::3]
            m = min(len(seg), half - pos)
            nb[2 * pos + 1:2 * (pos + m):2] = seg[:m]
            pos += m
            start = (3 * pos + 2) % half
        b = nb; del w
        out[i] = (float(np.abs(b).max()), float(b.max()), float(b.min()))
    return out
for p in map(float, sys.argv[2:]):
    o = run(p, int(sys.argv[1]))
    print(f"p={p}: " + " ".join(f"{j}:{o[j][0]:.4f}" for j in sorted(o) if j % 2 == 0 and j >= 8), flush=True)
