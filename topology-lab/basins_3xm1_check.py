# 3x-1 map T(n) = n/2 or (3n-1)/2: share of n <= x landing in each cycle (by least element)
import sys
x = int(sys.argv[1]); cnt = {}
for n in range(1, x + 1):
    seen = set(); v = n
    while v not in seen:
        seen.add(v); v = v // 2 if v % 2 == 0 else (3 * v - 1) // 2
    # v is on the cycle; find its least element
    c = v; m = v; w = (v // 2 if v % 2 == 0 else (3 * v - 1) // 2)
    while w != c:
        m = min(m, w); w = w // 2 if w % 2 == 0 else (3 * w - 1) // 2
    cnt[m] = cnt.get(m, 0) + 1
print({k: round(v / x, 4) for k, v in sorted(cnt.items())})
