"""Chamberland's smooth extension of the 3x+q map:  f(x) = (x/2) cos^2(pi x/2) + ((3x+q)/2) sin^2(pi x/2).
At an integer n, f'(n) = 1/2 (n even) or 3/2 (n odd), so an integer cycle with a odd and b even members has
multiplier 3^a / 2^b; it is attracting iff 3^a < 2^b.  An attracting cycle of an entire function attracts a
critical point (or an asymptotic value).  This script finds the real critical point c_n nearest each integer
n in [1, N], follows it, and reports its fate: an integer cycle, another cycle, or escape.
usage: smooth_extension_critical.py q N"""
import sys
from mpmath import mp, mpf, cos, sin, pi, findroot, nstr
mp.dps = 60
q, N = int(sys.argv[1]), int(sys.argv[2])
def f(x): return (4 * x + q - (2 * x + q) * cos(pi * x)) / 4
def df(x): return 1 - cos(pi * x) / 2 + (2 * x + q) * pi * sin(pi * x) / 4
fate = {}
for n in range(1, N + 1):
    e = (-2 if n % 2 == 0 else 6) / (pi ** 2 * (2 * n + q))
    try: c = findroot(df, mpf(n) + e)
    except Exception: fate.setdefault("no critical point found", []).append(n); continue
    if abs(c - n) > 0.4: fate.setdefault("no critical point found", []).append(n); continue
    x = f(c); key = None
    for it in range(4000):
        if abs(x) > mpf(10) ** 40: key = "escapes"; break
        x = f(x)
    if key is None:
        orb = [x]
        for _ in range(400): orb.append(f(orb[-1]))
        y = orb[-1]; per = None
        for p in range(1, 200):
            if abs(orb[-1 - p] - y) < mpf(10) ** -25: per = p; break
        if per is None: key = "no cycle found in 4400 steps"
        else:
            m = min(orb[-per:]); r = round(m)
            key = ("integer cycle through %d, period %d" % (r, per)) if abs(m - r) < mpf(10) ** -20 else ("other cycle, least point %s, period %d" % (nstr(m, 8), per))
    fate.setdefault(key, []).append(n)
print("map 3x%+d, critical points near n = 1..%d:" % (q, N))
for k, v in sorted(fate.items(), key=lambda kv: -len(kv[1])):
    print("  %-48s %4d  n = %s%s" % (k, len(v), v[:14], " ..." if len(v) > 14 else ""))
