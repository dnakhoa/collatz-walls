#!/usr/bin/env python3
"""
Stage 244: the m-block lemma G_m(B) at small widths, and the certificate with mixed step lengths.

CORE_AXES: positivity is the size cut x_0 < 2^B on a positive odd integer; all-prime integrality is
  c = 1 in m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1}.  Every record is settled in exact integers by sim_m,
  straight from the definition.
KILL_GATE_1_STAGE: the m-block program must reproduce (a) the definition by brute force over every odd
  x_0 < 2^B, (b) a pure-Python search with the class structure asserted, (c) the stored two-block and
  three-block values at every stored width <= 143.  One mismatch kills the stage.  This is a size
  lemma inside the cycle certificate: it does not separate 3x+1 from 3x-1 or 3x+5 by itself.

Lemma.  For odd x_0 < 2^B and i <= m:
    a_i(B) >= k_0 + ... + k_{i-1},
    u_i(B) >= u_0 + (delta - 1)(k_0 + ... + k_{i-1}) - r_0 - ... - r_{i-2} - 1 + 1e-8 B,
  u_0 = log2(x_0 + 1); u_i bounds log2(x_i + 1) when x_1, ..., x_i > 2^68.
  Classes: a prefix (p_1..p_j) of run lengths of the parity word, sum < B, j <= 2m - 2, fixes one
  x_0 < 2^B; all other x_0 have k-sum <= B - i and u <= B + (delta - 1)(B - i) - i.

Law read off the certificate (16 runs on file, exact on each): with verified range 2^71,
    L_max = 90 + sum over steps (m_s - 1)       (88 + ... at 2^68),
  as long as the width after an m-block step is the width the chain continues from.

Usage:
  python3 stage244_block_lemma_lab.py verify             the kill-gate suite
  python3 stage244_block_lemma_lab.py value B m [nproc]  G_m(B), stored in gm_cache.json
  python3 stage244_block_lemma_lab.py prove G3 G2 [bits] certificate; a start or chain width with a stored
                                                         m-block value uses it in place of the three-block step
  python3 stage244_block_lemma_lab.py g2chain B STEPS    warm the two-block chain from B (g2_cache.json)
  python3 stage244_block_lemma_lab.py table              the stored m-block values
"""
import atexit
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from typing import Dict, List, Optional, Tuple

import g3_lab
from g3_lab import DELTA_HI, DM1, int_log2_hi, pow3, v2

HERE = os.path.dirname(os.path.abspath(__file__))
C_SRC = os.path.join(HERE, "gm_exact.c")
C_BIN = "/tmp/collatz_gm_exact"
GM_CACHE = os.path.join(HERE, "gm_cache.json")
G2_CACHE = os.path.join(HERE, "g2_cache.json")

CHECKS = 0
ERRORS = 0


def check(cond: bool, what: str) -> None:
    global CHECKS, ERRORS
    CHECKS += 1
    if not cond:
        ERRORS += 1
        print("  FAIL:", what, flush=True)


def compile_c() -> None:
    if os.path.exists(C_BIN) and os.path.getmtime(C_BIN) >= os.path.getmtime(C_SRC):
        return
    res = subprocess.run(["clang", "-O3", "-Wall", "-Wextra", "-o", C_BIN, C_SRC, "-lm"], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr


# ---------------------------------------------------------------- exact integers

def sim_m(x0: int, m: int) -> Tuple[List[int], List[int], int]:
    """m blocks from the odd integer x0, straight from the definition: (k_0..k_{m-1}, r_0..r_{m-2}, m_0)."""
    ks, rs = [], []
    x = x0
    m0 = 0
    for i in range(m):
        k = v2(x + 1)
        mi = (x + 1) >> k
        if i == 0:
            m0 = mi
        ks.append(k)
        if i == m - 1:
            break
        y = mi * pow3(k) - 1
        r = v2(y)
        rs.append(r)
        x = y >> r
    return ks, rs, m0


def u_of(ks: List[int], rs: List[int], m0: int, i: int, B: int) -> float:
    return float(ks[0]) + int_log2_hi(m0) + DM1 * float(sum(ks[:i])) - float(sum(rs[:i - 1])) - 1.0 + 1e-8 * B


def x0_of_prefix(B: int, pre: Tuple[int, ...]) -> int:
    """The x_0 < 2^B whose parity word starts with the runs `pre` and whose next run reaches letter B."""
    if not pre:
        return (1 << B) - 1
    k0 = pre[0]
    mod = 1 << (B - k0)
    K, T = k0, 0
    acc = pow(3, -K, mod)
    for j in range(1, len(pre)):
        T += pre[j]
        if j & 1:
            acc -= pow(3, -K, mod) << T
        else:
            K += pre[j]
            acc += pow(3, -K, mod) << T
    return (acc % mod) * (1 << k0) - 1


class BestM:
    def __init__(self, B: int, m: int):
        self.B, self.m = B, m
        self.a = [0] + [B - i for i in range(1, m + 1)]
        self.a_wit: List[Tuple] = [("generic",)] * (m + 1)
        self.u = [0.0, 0.0] + [float(B) + DM1 * float(B - i) - float(i) + 1e-8 * B for i in range(2, m + 1)]
        self.u_wit: List[Tuple] = [("generic",)] * (m + 1)

    def feed(self, pre: Tuple[int, ...], s: Tuple[List[int], List[int], int]) -> None:
        ks, rs, m0 = s
        for i in range(1, self.m + 1):
            a = sum(ks[:i])
            if a > self.a[i]:
                self.a[i], self.a_wit[i] = a, pre
            if i >= 2:
                u = u_of(ks, rs, m0, i, self.B)
                if u > self.u[i]:
                    self.u[i], self.u_wit[i] = u, pre


def ref_Gm(B: int, m: int) -> Tuple[BestM, int]:
    """Pure Python over every exceptional class, with the class structure asserted."""
    best = BestM(B, m)
    sims = 0
    stack: List[Tuple[int, ...]] = [()]
    while stack:
        pre = stack.pop()
        s = sum(pre)
        x0 = x0_of_prefix(B, pre)
        assert 0 < x0 < (1 << B) and x0 & 1
        full = sim_m(x0, m + 1)
        runs = [v for pair in zip(full[0], full[1]) for v in pair]
        assert tuple(runs[:len(pre)]) == pre and runs[len(pre)] >= B - s, ("class structure", B, pre, runs)
        best.feed(pre, sim_m(x0, m))
        sims += 1
        if len(pre) < 2 * m - 2:
            for p in range(1, B - s):
                stack.append(pre + (p,))
    return best, sims


def brute_Gm(B: int, m: int) -> Tuple[List[int], List[float]]:
    """Every odd x_0 < 2^B from the definition (no class structure, no padding)."""
    ba = [0] * (m + 1)
    bu = [-1e300] * (m + 1)
    l3 = math.log2(3.0) - 1.0
    for x0 in range(1, 1 << B, 2):
        ks, rs, _ = sim_m(x0, m)
        u0 = math.log2(x0 + 1)
        for i in range(1, m + 1):
            a = sum(ks[:i])
            ba[i] = max(ba[i], a)
            bu[i] = max(bu[i], u0 + l3 * a - sum(rs[:i - 1]) - 1.0)
    return ba, bu


# ---------------------------------------------------------------- the C search, checked in exact integers

def c_Gm(B: int, m: int, nproc: int = 6) -> Tuple[BestM, Dict[str, float]]:
    compile_c()
    t0 = time.perf_counter()
    files = [tempfile.TemporaryFile(mode="w+") for _ in range(nproc)]
    procs = [subprocess.Popen([C_BIN, str(B), str(m), str(nproc), str(i)], stdout=files[i], text=True) for i in range(nproc)]
    best = BestM(B, m)
    sims = fallbacks = 0
    for p, f in zip(procs, files):
        assert p.wait() == 0, "C program failed"
        f.seek(0)
        out = f.read().splitlines()
        f.close()
        assert out and out[-1].startswith("RESULT"), "no RESULT line"
        for line in out:
            w = line.split()
            if w[0] == "RESULT":
                sims += int(w[4])
            elif w[0] == "FALLBACK":
                pre = tuple(int(v) for v in w[2:2 + int(w[1])])
                best.feed(pre, sim_m(x0_of_prefix(B, pre), m))
                fallbacks += 1
            elif w[0] in ("A", "U"):
                i, j = int(w[1]), int(w[3])
                if j < 0:
                    continue  # the generic bound, already in BestM
                pre = tuple(int(v) for v in w[4:4 + j])
                ks, rs, m0 = sim_m(x0_of_prefix(B, pre), m)
                if w[0] == "A":
                    assert sum(ks[:i]) == int(w[2]), ("a witness", B, m, line)
                else:
                    u_py = u_of(ks, rs, m0, i, B)
                    assert abs(u_py - float(w[2])) < 1e-8, ("u witness", B, m, line, u_py)
                    if float(w[2]) > best.u[i]:  # upper envelope of the two roundings
                        best.u[i], best.u_wit[i] = float(w[2]), pre
                best.feed(pre, (ks, rs, m0))
    return best, {"sims": sims, "fallbacks": fallbacks, "seconds": round(time.perf_counter() - t0, 1)}


def load_gm() -> Dict[str, dict]:
    if os.path.exists(GM_CACHE):
        with open(GM_CACHE) as fh:
            return json.load(fh)
    return {}


def store_gm(B: int, m: int, best: BestM, stats: Dict[str, float]) -> None:
    cache = load_gm()
    cache[str(B)] = {"m": m, "a": best.a[1:], "u": best.u[2:], "a_wit": [list(w) for w in best.a_wit[1:]],
                     "u_wit": [list(w) for w in best.u_wit[2:]], **stats}
    tmp = GM_CACHE + ".tmp"
    with open(tmp, "w") as fh:
        json.dump({k: cache[k] for k in sorted(cache, key=int)}, fh, indent=1)
    os.replace(tmp, GM_CACHE)


def n_classes(B: int, m: int) -> int:
    return sum(math.comb(B - 1, j) for j in range(2 * m - 1))


# ---------------------------------------------------------------- kill-gate suite

def same(b1: BestM, b2: BestM, tol: float = 1e-9) -> bool:
    return b1.a == b2.a and all(abs(x - y) < tol for x, y in zip(b1.u, b2.u))


def verify() -> None:
    import beast_a_2adic_cert as base
    # V1: the definition, every odd x_0 < 2^B
    for B in range(6, 16):
        for m in (2, 3, 4, 5, 6):
            ba, bu = brute_Gm(B, m)
            best, st = c_Gm(B, m, 2)
            ok = st["sims"] == n_classes(B, m)
            for i in range(1, m + 1):
                ok = ok and best.a[i] >= ba[i] and (best.a[i] == ba[i] or best.a_wit[i] == ("generic",))
                if i >= 2:
                    ok = ok and best.u[i] >= bu[i] - 1e-9
                    if best.u_wit[i] != ("generic",):
                        ok = ok and best.u[i] <= bu[i] + 1e-8 * B + 1e-9
            check(ok, "brute force B=%d m=%d" % (B, m))
    print("V1 definition: B = 6..15, m = 2..6 agree with every odd x_0 < 2^B", flush=True)
    # V2: pure Python search with the class structure asserted
    for B, m in ((16, 2), (16, 3), (16, 4), (16, 5), (16, 6), (20, 4), (20, 5), (24, 3), (24, 4), (26, 4), (22, 6), (30, 3), (40, 3), (70, 2)):
        ref, n = ref_Gm(B, m)
        best, st = c_Gm(B, m, 3)
        check(n == n_classes(B, m) == st["sims"], "class count B=%d m=%d" % (B, m))
        check(same(ref, best), "Python search B=%d m=%d: %s %s vs %s %s" % (B, m, ref.a, ref.u, best.a, best.u))
        print("V2 B=%2d m=%d: %8d classes, a=%s u_m=%.6f" % (B, m, n, best.a[1:], best.u[m]), flush=True)
    # V3: the stored three-block and two-block values
    g3 = g3_lab.load_cache()
    widths = sorted(int(b) for b in g3 if int(b) <= 143)
    for B in widths:
        best, st = c_Gm(B, 3, 6)
        u2, a2, _ = base.exact_G2_certified(B)
        check(best.a[3] == g3[str(B)]["a3"] and abs(best.u[3] - g3[str(B)]["u3"]) < 1e-9, "three-block value B=%d" % B)
        check(best.a[2] == a2 and abs(best.u[2] - u2) < 1e-9, "two-block value B=%d: (%d, %.9f) vs (%d, %.9f)" % (B, best.a[2], best.u[2], a2, u2))
        check(st["sims"] == n_classes(B, 3), "class count B=%d" % B)
    print("V3 stored values: %d widths %d..%d, a_2, u_2, a_3, u_3 all reproduced" % (len(widths), widths[0], widths[-1]), flush=True)
    # V4: every stored m-block value again, and its lower levels against the stored ones
    for Bs, e in sorted(load_gm().items(), key=lambda kv: int(kv[0])):
        B, m = int(Bs), e["m"]
        for i, w in enumerate(e["a_wit"], start=1):
            if w != ["generic"]:
                ks, _, _ = sim_m(x0_of_prefix(B, tuple(w)), m)
                check(sum(ks[:i]) == e["a"][i - 1], "stored a_%d(%d) witness" % (i, B))
        for i, w in enumerate(e["u_wit"], start=2):
            if w != ["generic"]:
                ks, rs, m0 = sim_m(x0_of_prefix(B, tuple(w)), m)
                check(abs(u_of(ks, rs, m0, i, B) - e["u"][i - 2]) < 1e-8, "stored u_%d(%d) witness" % (i, B))
        check(e["sims"] == n_classes(B, m), "stored class count B=%d" % B)
        check(all(x <= y for x, y in zip(e["a"], e["a"][1:])), "a_i(%d) not increasing in i" % B)
        if Bs in g3:
            check(e["a"][2] == g3[Bs]["a3"] and abs(e["u"][1] - g3[Bs]["u3"]) < 1e-9, "stored level 3 at B=%d" % B)
        u2, a2, _ = base.exact_G2_certified(B)
        check(e["a"][1] == a2 and abs(e["u"][0] - u2) < 1e-9, "stored level 2 at B=%d" % B)
    print("V4 stored m-block values: witnesses, counts and levels 2, 3 checked for %d widths" % len(load_gm()), flush=True)


# ---------------------------------------------------------------- certificate with mixed step lengths

HOPS: Dict[Tuple[int, int], int] = {}
USED_GM: Dict[int, int] = {}
_ARC: Dict[Tuple[int, int, int, int], List[float]] = {}


def next_width(need: int, g3: Dict[str, dict], gm: Dict[str, dict]) -> int:
    """Smallest stored width >= need.  A bound proved for u_0 <= W covers every arc with u_0 <= need."""
    if str(need) in g3 or str(need) in gm:
        return need
    bigger = [int(b) for b in list(g3) + list(gm) if int(b) > need]
    if not bigger:
        raise RuntimeError("no stored width >= %d" % need)
    w = min(bigger)
    HOPS[(need, w)] = HOPS.get((need, w), 0) + 1
    return w


def build_arc_table_m(B0: int, max_d: int, g3n: int, g2n: int) -> List[float]:
    """S[d] >= k_0 + ... + k_{d-1} for every arc starting at u_0 <= B0; g3n lemma steps (m-block where stored,
    else three-block), then g2n two-block steps, then the one-block bound."""
    import beast_a_2adic_cert as base
    key = (B0, max_d, g3n, g2n)
    if key in _ARC:
        return _ARC[key]
    g3, gm = g3_lab.load_cache(), load_gm()
    S = [0.0] * (max_d + 1)
    u_cur, a_acc, j = float(B0), 0.0, 0
    B_cur = B0
    for _ in range(g3n):
        if j >= max_d:
            break
        B_cur = next_width(B_cur, g3, gm)
        if str(B_cur) in gm:
            e = gm[str(B_cur)]
            a_list, u_next, m = e["a"], e["u"][-1], e["m"]
            USED_GM[B_cur] = m
        else:
            _, a2, _ = base.exact_G2_certified(B_cur)
            a_list, u_next, m = [B_cur, a2, g3[str(B_cur)]["a3"]], g3[str(B_cur)]["u3"], 3
        if j + m > max_d:
            break
        S[j + 1] = a_acc + u_cur
        for i in range(2, m + 1):
            S[j + i] = a_acc + float(a_list[i - 1])
        a_acc += float(a_list[m - 1])
        u_cur = u_next
        B_cur = int(math.ceil(u_cur))
        j += m
    for _ in range(g2n):
        if j + 2 > max_d:
            break
        u2, a2, _ = base.exact_G2_certified(B_cur)
        S[j + 1] = a_acc + u_cur
        a_acc += float(a2)
        S[j + 2] = a_acc
        u_cur = u2
        B_cur = int(math.ceil(u2))
        j += 2
    while j < max_d:
        a_acc += u_cur
        j += 1
        S[j] = a_acc
        u_cur = DELTA_HI * u_cur - 1.0 + 1e-12
    _ARC[key] = S
    return S


def load_g2() -> None:
    """Two-block values (g2_exact.c results, each already checked in exact integers) kept on disk."""
    import beast_a_2adic_cert as base
    if os.path.exists(G2_CACHE):
        with open(G2_CACHE) as fh:
            for b, v in json.load(fh).items():
                base.G2_CACHE.setdefault(int(b), (v[0], v[1], tuple(v[2])))


def save_g2() -> None:
    import beast_a_2adic_cert as base
    load_g2()  # another run may have added widths meanwhile
    tmp = G2_CACHE + ".tmp%d" % os.getpid()
    with open(tmp, "w") as fh:
        json.dump({str(b): [v[0], v[1], list(v[2])] for b, v in sorted(base.G2_CACHE.items())}, fh)
    os.replace(tmp, G2_CACHE)


def g2_chain(B0: int, steps: int) -> None:
    """Warm the two-block chain B -> ceil(u_2(B)) from B0."""
    import beast_a_2adic_cert as base
    load_g2()
    base.compile_g2_binary()
    B = B0
    for _ in range(steps):
        t = time.perf_counter()
        u2, a2, _ = base.exact_G2_certified(B)
        save_g2()
        print("  G_2(%d): a2=%d u2=%.6f  %.1fs" % (B, a2, u2, time.perf_counter() - t), flush=True)
        B = int(math.ceil(u2))


def prove(g3n: int, g2n: int, bits: int) -> None:
    """beast_a_g3_cert.run with the arc table above and the two-block values kept on disk."""
    import beast_a_2adic_cert as base
    import beast_a_g3_cert as cert
    load_g2()
    atexit.register(save_g2)
    base.compile_g2_binary()
    cert.build_arc_table3 = build_arc_table_m
    cert.MODEL = False
    L = cert.run(bits, g3n, g2n)
    save_g2()
    print("X_0 = 2^%d, %d lemma steps + %d two-block steps: no L-circuit for L <= %d" % (bits, g3n, g2n, L))
    print("m-block steps used (width: m):", dict(sorted(USED_GM.items())))
    print("width hops (needed -> stored: times):", {"%d->%d" % k: v for k, v in sorted(HOPS.items())})
    print("largest two-block width:", max(base.G2_CACHE) if base.G2_CACHE else None)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    t_all = time.perf_counter()
    if mode == "verify":
        verify()
    elif mode == "value":
        Bv, mv = int(sys.argv[2]), int(sys.argv[3])
        npr = int(sys.argv[4]) if len(sys.argv) > 4 else 6
        best, st = c_Gm(Bv, mv, npr)
        check(st["sims"] == n_classes(Bv, mv), "class count")
        if ERRORS == 0:
            store_gm(Bv, mv, best, st)
        print("G_%d(%d): a = %s  u = %s  %s" % (mv, Bv, best.a[1:], ["%.6f" % u for u in best.u[2:]], st))
    elif mode == "prove":
        prove(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 71)
    elif mode == "g2chain":
        g2_chain(int(sys.argv[2]), int(sys.argv[3]))
    elif mode == "table":
        for Bs, e in sorted(load_gm().items(), key=lambda kv: int(kv[0])):
            print("B=%s m=%d a=%s u=%s classes=%d %.0fs" % (Bs, e["m"], e["a"], ["%.4f" % u for u in e["u"]], e["sims"], e["seconds"]))
    else:
        print(__doc__)
        sys.exit(2)
    print("checks = %d   total_errors = %d   (%.1fs)" % (CHECKS, ERRORS, time.perf_counter() - t_all))
    sys.exit(1 if ERRORS else 0)
