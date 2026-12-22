#!/usr/bin/env python3
"""
Three-block lemma G_3(B) for the L-circuit bound.

For every odd x_0 < 2^B, with x_i + 1 = m_i 2^{k_i}, m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1}:
  a3(B) >= k_0 + k_1 + k_2,
  u3(B) >= u_0 + (delta - 1)(k_0 + k_1 + k_2) - r_0 - r_1 - 1 + 1e-8 B     (u_0 = log2(x_0 + 1)),
the second being an upper bound for log2(x_3 + 1) whenever x_1, x_2, x_3 > 2^68 (then the
three epsilon terms are below the padding).

Classes, by where the first B letters of the parity word 1^{k_0} 0^{r_0} 1^{k_1} 0^{r_1} 1^{k_2} end:
  generic  k_0+r_0+k_1+r_1+k_2 <  B   ->  k-sum <= B - 3
  E0       k_0 >= B                    x_0 = 2^B - 1
  E1       k_0 < B <= k_0+r_0          one x_0 per k_0
  E2       k_0+r_0 < B <= k_0+r_0+k_1  one x_0 per (k_0, r_0)
  E3       ... < B <= k_0+r_0+k_1+r_1  one x_0 per (k_0, r_0, k_1)
  E4       ... < B <= k_0+..+r_1+k_2   one x_0 per (k_0, r_0, k_1, r_1)
E0, E1, E2 are done here in exact integers; E3 and E4 by g3_exact.c, whose FALLBACK tuples
and winning witnesses are recomputed here in exact integers.

Usage:
  python3 g3_lab.py test                 brute force B = 4..18, C against pure Python B = 19..40
  python3 g3_lab.py value B [nproc]      G_3 at one width (cached in g3_cache.json)
"""
import json
import math
import os
import subprocess
import sys
import time
from typing import Dict, List, Optional, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
C_SRC = os.path.join(HERE, "g3_exact.c")
C_BIN = "/tmp/collatz_g3_exact"
CACHE_PATH = os.path.join(HERE, "g3_cache.json")
DELTA_HI = 1.5849625007211563
DM1 = DELTA_HI - 1.0

_POW3: List[int] = [1]


def pow3(k: int) -> int:
    while len(_POW3) <= k:
        _POW3.append(_POW3[-1] * 3)
    return _POW3[k]


def v2(n: int) -> int:
    assert n > 0
    return (n & -n).bit_length() - 1


def int_log2_hi(m: int) -> float:
    assert m >= 1
    bl = m.bit_length()
    if bl <= 56:
        return math.log2(m) + 1e-11
    shift = bl - 56
    return float(shift) + math.log2(float(m >> shift) + 1.0) + 1e-11


def sim3(x0: int) -> Tuple[int, int, int, int, int, int]:
    """Three blocks from the odd integer x0, straight from the definition."""
    k0 = v2(x0 + 1)
    m0 = (x0 + 1) >> k0
    y0 = m0 * pow3(k0) - 1
    r0 = v2(y0)
    x1 = y0 >> r0
    k1 = v2(x1 + 1)
    y1 = ((x1 + 1) >> k1) * pow3(k1) - 1
    r1 = v2(y1)
    x2 = y1 >> r1
    k2 = v2(x2 + 1)
    return k0, r0, k1, r1, k2, m0


def u3_of(k0: int, r0: int, k1: int, r1: int, k2: int, m0: int, B: int) -> float:
    return float(k0) + int_log2_hi(m0) + DM1 * float(k0 + k1 + k2) - float(r0) - float(r1) - 1.0 + 1e-8 * B


def x0_of_class(B: int, k0: int, r0: Optional[int] = None, k1: Optional[int] = None, r1: Optional[int] = None) -> int:
    """The unique x_0 < 2^B of the class with the given leading run lengths."""
    if k0 >= B:
        return (1 << B) - 1
    w = B - k0
    mod = 1 << w
    j0 = pow(3, -k0, mod)
    x = j0
    if r0 is not None:
        x -= j0 << r0
        if k1 is not None:
            js = pow(3, -(k0 + k1), mod)
            x += js << (r0 + k1)
            if r1 is not None:
                x -= js << (r0 + k1 + r1)
    m0 = x % mod
    return m0 * (1 << k0) - 1


class Best:
    def __init__(self, B: int):
        self.B = B
        self.a = B - 3
        self.a_wit: Tuple = ("generic",)
        self.u = float(B) + DM1 * float(B - 3) - 3.0 + 1e-8 * B
        self.u_wit: Tuple = ("generic",)

    def feed(self, tag: str, params: Tuple, s: Tuple[int, int, int, int, int, int]) -> None:
        k0, r0, k1, r1, k2, m0 = s
        a = k0 + k1 + k2
        if a > self.a:
            self.a, self.a_wit = a, (tag,) + params
        if float(self.B) + DM1 * a - r0 - r1 - 1.0 + 1e-8 * self.B > self.u:
            u = u3_of(k0, r0, k1, r1, k2, m0, self.B)
            if u > self.u:
                self.u, self.u_wit = u, (tag,) + params


def small_classes(B: int, best: Best) -> None:
    """Classes E0, E1, E2 in exact integers, with the class structure asserted."""
    s = sim3((1 << B) - 1)
    assert s[0] == B
    best.feed("E0", (B,), s)
    for k0 in range(1, B):
        w = B - k0
        mod = 1 << w
        j0 = pow(3, -k0, mod)
        x0 = j0 * (1 << k0) - 1
        s = sim3(x0)
        assert s[0] == k0 and s[1] >= w, (B, k0)
        best.feed("E1", (k0,), s)
        sh = j0
        for r0 in range(1, w):
            sh = (sh << 1) % mod
            m0 = (j0 - sh) % mod
            s = sim3(m0 * (1 << k0) - 1)
            assert s[0] == k0 and s[1] == r0 and s[2] >= w - r0, (B, k0, r0)
            best.feed("E2", (k0, r0), s)


def exact_G3_py(B: int) -> Tuple[float, int, Tuple, Tuple]:
    """Pure Python reference over all five exceptional classes (slow: about B^4/24 simulations)."""
    best = Best(B)
    small_classes(B, best)
    for k0 in range(1, B - 2):
        for r0 in range(1, B - 1 - k0):
            for k1 in range(1, B - k0 - r0):
                s = sim3(x0_of_class(B, k0, r0, k1))
                wp = B - k0 - r0 - k1
                assert s[:3] == (k0, r0, k1) and s[3] >= wp, (B, k0, r0, k1, s)
                best.feed("E3", (k0, r0, k1), s)
                for r1 in range(1, wp):
                    s = sim3(x0_of_class(B, k0, r0, k1, r1))
                    assert s[:4] == (k0, r0, k1, r1) and s[4] >= wp - r1, (B, k0, r0, k1, r1, s)
                    best.feed("E4", (k0, r0, k1, r1), s)
    return best.u, best.a, best.u_wit, best.a_wit


def brute_G3(B: int) -> Tuple[float, int]:
    """Every odd x_0 < 2^B from the definition (no class structure used)."""
    ba, bu = 0, -1e300
    for x0 in range(1, 1 << B, 2):
        k0, r0, k1, r1, k2, _ = sim3(x0)
        a = k0 + k1 + k2
        ba = max(ba, a)
        bu = max(bu, math.log2(x0 + 1) + (math.log2(3.0) - 1.0) * a - r0 - r1 - 1.0)
    return bu, ba


def compile_c() -> None:
    res = subprocess.run(["clang", "-O3", "-Wall", "-Wextra", C_SRC, "-o", C_BIN, "-lm"], capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        raise RuntimeError("clang: " + res.stderr)


def load_cache() -> Dict[str, dict]:
    if os.path.exists(CACHE_PATH):
        with open(CACHE_PATH) as f:
            return json.load(f)
    return {}


def exact_G3(B: int, nproc: int = 6, use_cache: bool = True) -> Tuple[float, int, Tuple, Tuple]:
    """G_3(B): small classes here, E3 and E4 from the C program, fallbacks and witnesses rechecked."""
    cache = load_cache() if use_cache else {}
    if str(B) in cache:
        c = cache[str(B)]
        return c["u3"], c["a3"], tuple(c["u_wit"]), tuple(c["a_wit"])
    if not os.path.exists(C_BIN) or os.path.getmtime(C_BIN) < os.path.getmtime(C_SRC):
        compile_c()
    t0 = time.perf_counter()
    best = Best(B)
    small_classes(B, best)
    t_small = time.perf_counter() - t0
    procs = [subprocess.Popen([C_BIN, str(B), str(nproc), str(i)], stdout=subprocess.PIPE, text=True) for i in range(nproc)]
    tuples = 0
    n_fb = 0
    for p in procs:
        out, _ = p.communicate()
        assert p.returncode == 0, "g3_exact failed"
        got_result = False
        for line in out.splitlines():
            f = line.split()
            if not f:
                continue
            if f[0] == "FALLBACK":
                typ, k0, r0, k1, r1 = int(f[2]), int(f[3]), int(f[4]), int(f[5]), int(f[6])
                params = (k0, r0, k1) if typ == 3 else (k0, r0, k1, r1)
                best.feed("E%d_fallback" % typ, params, sim3(x0_of_class(B, *params)))
                n_fb += 1
            elif f[0] == "RESULT":
                got_result = True
                c_a, atype = int(f[2]), int(f[3])
                a_par = tuple(int(v) for v in f[4:8])
                c_u, utype = float(f[8]), int(f[9])
                u_par = tuple(int(v) for v in f[10:14])
                tuples += int(f[14])
                # recheck both witnesses in exact integers
                if atype in (3, 4):
                    params = a_par[:3] if atype == 3 else a_par
                    s = sim3(x0_of_class(B, *params))
                    assert s[:3] == params[:3] and s[3] == a_par[3], ("a witness structure", B, a_par, s)
                    assert s[0] + s[2] + s[4] == c_a, ("a witness value", B, a_par, s, c_a)
                    best.feed("E%d" % atype, params, s)
                if utype in (3, 4):
                    params = u_par[:3] if utype == 3 else u_par
                    s = sim3(x0_of_class(B, *params))
                    assert s[:3] == params[:3] and s[3] == u_par[3], ("u witness structure", B, u_par, s)
                    u_py = u3_of(*s, B)
                    assert abs(u_py - c_u) < 1e-8, ("u witness value", B, u_par, u_py, c_u)
                    best.feed("E%d" % utype, params, s)
                    if c_u > best.u:  # upper envelope of the two roundings
                        best.u, best.u_wit = c_u, ("E%d" % utype,) + params
        assert got_result
    dt = time.perf_counter() - t0
    if use_cache:
        cache = load_cache()
        cache[str(B)] = {"u3": best.u, "a3": best.a, "u_wit": list(best.u_wit), "a_wit": list(best.a_wit),
                         "tuples": tuples, "fallbacks": n_fb, "seconds": round(dt, 1), "seconds_small": round(t_small, 1)}
        with open(CACHE_PATH, "w") as f:
            json.dump(cache, f, indent=1, sort_keys=True)
    return best.u, best.a, best.u_wit, best.a_wit


def run_test() -> None:
    compile_c()
    n = 0
    for B in range(4, 19):
        bu, ba = brute_G3(B)
        u, a, _, _ = exact_G3(B, nproc=2, use_cache=False)
        up, ap, _, _ = exact_G3_py(B)
        assert a == ap and abs(u - up) < 1e-8, ("C vs Python", B, a, ap, u, up)
        assert a >= ba and u >= bu, ("bound below brute force", B, a, ba, u, bu)
        tight = "attained" if a == max(ba, B - 3) else "NOT attained"
        print(f"  B={B:2d}  brute max k-sum={ba:3d}  G3 a3={a:3d} ({tight})  brute max u3={bu:8.4f}  G3 u3={u:8.4f}")
        n += 1 << (B - 1)
    print(f"brute force: {n:,} odd integers, bound valid at every width")
    for B in list(range(19, 41)) + [48, 56]:
        u, a, uw, aw = exact_G3(B, nproc=3, use_cache=False)
        up, ap, _, _ = exact_G3_py(B)
        assert a == ap and abs(u - up) < 1e-8, ("C vs Python", B, a, ap, u, up)
        print(f"  B={B:2d}  a3={a:3d}  u3={u:9.4f}  agrees with pure Python   witness {aw}")
    print("C against pure Python: all widths agree")


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "test":
        run_test()
    elif len(sys.argv) >= 3 and sys.argv[1] == "value":
        Bv = int(sys.argv[2])
        npr = int(sys.argv[3]) if len(sys.argv) > 3 else 6
        t = time.perf_counter()
        print(exact_G3(Bv, npr), "%.1fs" % (time.perf_counter() - t))
    else:
        print(__doc__)
