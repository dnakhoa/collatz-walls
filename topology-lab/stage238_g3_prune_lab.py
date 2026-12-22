#!/usr/bin/env python3
"""
Stage 238: the three-block lemma G_3(B) in O(B^3) (window-matching pruning), and the G_3 ladder.

CORE_AXES: positivity is the size cut x_0 < 2^B on a positive odd integer: the pruning lemma says an
  integer that small can carry a long five-run parity word only if a window of 3^{-s} repeats.
  All-prime integrality is c = 1 in m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1}; every value is settled in exact
  integers by g3_lab.sim3, straight from the definition.
KILL_GATE_1_STAGE: the pruned program must (a) reproduce every stored exhaustive G_3 value, (b) list
  every tuple the lemma says it lists (recall against the exhaustive loop and against exact integers),
  (c) give the same G_3 for every window width W.  One mismatch kills the stage.

Pruning lemma (proved in STAGE238_G3_WINDOW_PRUNING.md, tested here in exact integers):
  E4 tuple (k_0, r_0, k_1, r_1), R = r_0 + r_1, k_2 = (B - k_0 - r_0 - k_1 - r_1) + e.
  (i)  e <= R - 3  =>  k-sum <= B - 3 and u <= generic u: the tuple cannot change G_3(B).
  (ii) e >= W      =>  win_s(p) = win_{k0}(w) - win_{k0}(w - r_0) + win_s(q) + kappa  (mod 2^W),
       kappa in {-2,-1,0,1}, win_j(t) = bits [t, t+W) of 3^{-j}, w = B - k_0, s = k_0 + k_1,
       q = B - s - r_0, p = q - r_1.
  So tuples with R <= W + 1 are enumerated (O(B^2 W^2)), and the others matter only when a hash
  lookup hits (O(B^3) lookups); every hit is settled in exact integers.

Usage:
  python3 stage238_g3_prune_lab.py verify              the kill-gate suite (about a minute)
  python3 stage238_g3_prune_lab.py value B [nproc] [W] G_3(B), stored in g3_cache.json
  python3 stage238_g3_prune_lab.py ladder STEPS B0...  close the ladder B -> ceil(u3(B)) from the starts
  python3 stage238_g3_prune_lab.py audit [BMAX]        recompute every stored width <= BMAX and compare
  python3 stage238_g3_prune_lab.py unpruned B...       rerun the exhaustive O(B^4) g3_exact.c on pruned widths
  python3 stage238_g3_prune_lab.py sample P I,J,.. B.. unpruned loop on shards k_0 % P in {I, J, ..} only, against the
                                                       candidates and the stored value (for widths too large for `unpruned`)
"""
import json
import os
import subprocess
import sys
import time
from typing import Dict, List, Set, Tuple

import g3_lab
from g3_lab import DM1, Best, sim3, u3_of

HERE = os.path.dirname(os.path.abspath(__file__))
C_SRC = os.path.join(HERE, "g3_prune.c")
C_BIN = "/tmp/collatz_g3_prune"
CACHE_PATH = g3_lab.CACHE_PATH
ERRORS = 0
CHECKS = 0


def check(cond: bool, what: str) -> None:
    global ERRORS, CHECKS
    CHECKS += 1
    if not cond:
        ERRORS += 1
        print("  FAIL:", what, flush=True)


def compile_c() -> None:
    if os.path.exists(C_BIN) and os.path.getmtime(C_BIN) >= os.path.getmtime(C_SRC):
        return
    res = subprocess.run(["clang", "-O3", "-Wall", "-Wextra", C_SRC, "-o", C_BIN, "-lm"], capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        raise RuntimeError("clang: " + res.stderr)


class Classes:
    """Class representatives from one table J_s = 3^{-s} mod 2^(B+64) (no modular power per tuple)."""

    def __init__(self, B: int):
        self.B = B
        mod = 1 << (B + 64)
        inv3 = pow(3, -1, mod)
        self.J = [1]
        for _ in range(B):
            self.J.append(self.J[-1] * inv3 % mod)

    def x0(self, k0: int, r0: int, k1: int, r1: int = 0) -> int:
        w = self.B - k0
        j0, js = self.J[k0], self.J[k0 + k1]
        x = j0 - (j0 << r0) + (js << (r0 + k1))
        if r1:
            x -= js << (r0 + k1 + r1)
        return (x & ((1 << w) - 1)) * (1 << k0) - 1


def run_c(B: int, nproc: int, W: int, dump: bool = False, exhaustive: bool = False) -> List[str]:
    """Run the shards side by side.  Each writes to its own file: with pipes read one after another,
    a shard that prints many lines blocks on a full pipe until its turn (the shards then run in series)."""
    import tempfile
    if exhaustive:
        cmd, args = g3_lab.C_BIN, []
    else:
        cmd, args = C_BIN, [str(W)] + (["dump"] if dump else [])
    files = [tempfile.TemporaryFile(mode="w+") for _ in range(nproc)]
    procs = [subprocess.Popen([cmd, str(B), str(nproc), str(i)] + args, stdout=files[i], text=True) for i in range(nproc)]
    lines: List[str] = []
    for p, f in zip(procs, files):
        assert p.wait() == 0, "C program failed"
        f.seek(0)
        out = f.read()
        f.close()
        assert "RESULT" in out
        lines += out.splitlines()
    return lines


def pruned_G3(B: int, nproc: int = 6, W: int = 32, exhaustive: bool = False) -> Tuple[float, int, Tuple, Tuple, Dict[str, float]]:
    """G_3(B).  Same assembly as g3_lab.exact_G3; CAND lines are settled like FALLBACK lines.
    exhaustive=True runs the unmodified O(B^4) program g3_exact.c through the same assembly."""
    compile_c()
    t0 = time.perf_counter()
    best = Best(B)
    g3_lab.small_classes(B, best)
    t_small = time.perf_counter() - t0
    cls = Classes(B)
    stats = {"tuples": 0, "fallbacks": 0, "cands": 0, "lookups": 0}
    for line in run_c(B, nproc, W, exhaustive=exhaustive):
        f = line.split()
        if not f:
            continue
        if f[0] in ("FALLBACK", "CAND"):
            typ, k0, r0, k1, r1 = (int(v) for v in f[2:7])
            params = (k0, r0, k1) if typ == 3 else (k0, r0, k1, r1)
            s = sim3(cls.x0(*params))
            assert s[:len(params)] == params, ("class structure", B, f, s)
            best.feed("E%d_%s" % (typ, "fallback" if f[0] == "FALLBACK" else "match"), params, s)
            stats["fallbacks" if f[0] == "FALLBACK" else "cands"] += 1
        elif f[0] == "PASSB":
            stats["lookups"] += int(f[2])
        elif f[0] == "RESULT":
            c_a, atype = int(f[2]), int(f[3])
            a_par = tuple(int(v) for v in f[4:8])
            c_u, utype = float(f[8]), int(f[9])
            u_par = tuple(int(v) for v in f[10:14])
            stats["tuples"] += int(f[14])
            if atype in (3, 4):
                params = a_par[:3] if atype == 3 else a_par
                s = sim3(g3_lab.x0_of_class(B, *params))
                assert s[:3] == params[:3] and s[3] == a_par[3], ("a witness structure", B, a_par, s)
                assert s[0] + s[2] + s[4] == c_a, ("a witness value", B, a_par, s, c_a)
                best.feed("E%d" % atype, params, s)
            if utype in (3, 4):
                params = u_par[:3] if utype == 3 else u_par
                s = sim3(g3_lab.x0_of_class(B, *params))
                assert s[:3] == params[:3] and s[3] == u_par[3], ("u witness structure", B, u_par, s)
                u_py = u3_of(*s, B)
                assert abs(u_py - c_u) < 1e-8, ("u witness value", B, u_par, u_py, c_u)
                best.feed("E%d" % utype, params, s)
                if c_u > best.u:  # upper envelope of the two roundings, as in g3_lab
                    best.u, best.u_wit = c_u, ("E%d" % utype,) + params
    stats["seconds"] = round(time.perf_counter() - t0, 1)
    stats["seconds_small"] = round(t_small, 1)
    return best.u, best.a, best.u_wit, best.a_wit, stats


def store(B: int, res: Tuple, W: int) -> None:
    u, a, uw, aw, st = res
    cache = g3_lab.load_cache()
    cache[str(B)] = {"u3": u, "a3": a, "u_wit": list(uw), "a_wit": list(aw), "tuples": st["tuples"],
                     "fallbacks": st["fallbacks"], "seconds": st["seconds"], "seconds_small": st["seconds_small"],
                     "method": "g3_prune W=%d" % W, "cands": st["cands"], "lookups": st["lookups"]}
    save_cache(cache)


def save_cache(cache: Dict[str, dict]) -> None:
    """Atomic replace, so a certifier reading g3_cache.json never sees half a file."""
    tmp = CACHE_PATH + ".tmp"
    with open(tmp, "w") as f:
        json.dump(cache, f, indent=1, sort_keys=True)
    os.replace(tmp, CACHE_PATH)


# ---------------------------------------------------------------- the kill-gate suite

def v1_lemma_exact() -> None:
    """The lemma, both parts, on every E4 tuple, in exact integers from the definition."""
    n = hits = 0
    for B in (12, 17, 23, 30, 38, 44):
        mod = 1 << (B + 64)
        J = [pow(3, -s, mod) for s in range(B + 1)]
        gen_u = float(B) + DM1 * float(B - 3) - 3.0 + 1e-8 * B
        for k0 in range(1, B - 2):
            for r0 in range(1, B - 1 - k0):
                for k1 in range(1, B - k0 - r0):
                    for r1 in range(1, B - k0 - r0 - k1):
                        s5 = sim3(g3_lab.x0_of_class(B, k0, r0, k1, r1))
                        ok = s5[:4] == (k0, r0, k1, r1)
                        e = s5[4] - (B - k0 - r0 - k1 - r1)
                        R = r0 + r1
                        ksum = k0 + k1 + s5[4]
                        ok = ok and e >= 0 and ksum == B - R + e
                        if e <= R - 3:  # part (i)
                            ok = ok and ksum <= B - 3 and u3_of(*s5, B) <= gen_u + 1e-10
                        s, w = k0 + k1, B - k0
                        q = B - s - r0
                        p = q - r1
                        for W in (3, 5, 8, 13):  # part (ii)
                            msk = (1 << W) - 1
                            d = ((J[s] >> p) - (J[k0] >> w) + (J[k0] >> (w - r0)) - (J[s] >> q)) & msk
                            match = d in (0, 1, msk, msk - 1)  # kappa = 0, 1, -1, -2
                            if e >= W:
                                hits += 1
                                ok = ok and match
                        n += 1
                        if not ok:
                            check(False, "lemma at B=%d %s" % (B, (k0, r0, k1, r1)))
    check(n > 200000 and hits > 20000, "lemma sample sizes")
    print("V1 lemma in exact integers: %d E4 tuples, %d (tuple, W) pairs with e >= W all matched" % (n, hits), flush=True)


def tuple_set(lines: List[str], tag: str) -> Set[Tuple[int, ...]]:
    return {tuple(int(v) for v in ln.split()[3:7]) for ln in lines if ln.startswith(tag + " ")}


def v2_recall() -> None:
    """Pass B must list every R >= W+2 tuple with e >= W: against the exhaustive C loop and exact integers."""
    for B, W in ((40, 3), (60, 4), (90, 6), (140, 8), (200, 10), (260, 12), (300, 16), (300, 24), (330, 32)):
        lines = run_c(B, 4, W, dump=True)
        true, cand = tuple_set(lines, "TRUE"), tuple_set(lines, "CAND")
        check(len(true) > 0 and true <= cand, "recall B=%d W=%d: %d of %d missing" % (B, W, len(true - cand), len(true)))
        note = ""
        if B <= 60:  # the same set once more, from exact integers
            exact = set()
            for k0 in range(1, B - 2):
                for r0 in range(1, B - 1 - k0):
                    for k1 in range(1, B - k0 - r0):
                        for r1 in range(max(1, W + 2 - r0), B - k0 - r0 - k1):
                            if sim3(g3_lab.x0_of_class(B, k0, r0, k1, r1))[4] - (B - k0 - r0 - k1 - r1) >= W:
                                exact.add((k0, r0, k1, r1))
            check(exact <= cand and exact <= true, "exact recall B=%d W=%d" % (B, W))
            note = "  exact-integer list %d" % len(exact)
        print("V2 recall B=%3d W=%2d: exhaustive list %7d, all inside the %8d candidates%s" % (B, W, len(true), len(cand), note), flush=True)


def v3_values(bmax: int, wlist: Tuple[int, ...], label: str) -> None:
    """Stored exhaustive values (g3_exact.c, O(B^4)) against the pruned program.
    A window width W is used while B^4 / 2^W stays small (the candidate list has about that size)."""
    cache = g3_lab.load_cache()
    widths = sorted(int(b) for b in cache if int(b) <= bmax and "method" not in cache[b])
    t0 = time.perf_counter()
    for B in widths:
        for W in wlist:
            if W < 32 and B ** 4 > 600000 * 2 ** W:
                continue
            u, a, _, _, _ = pruned_G3(B, 6, W)
            check(a == cache[str(B)]["a3"] and abs(u - cache[str(B)]["u3"]) < 1e-9,
                  "value B=%d W=%d: pruned (%d, %.9f) stored (%d, %.9f)" % (B, W, a, u, cache[str(B)]["a3"], cache[str(B)]["u3"]))
    print("%s: %d stored exhaustive widths <= %d, window widths %s, %.0fs" % (label, len(widths), bmax, wlist, time.perf_counter() - t0), flush=True)


def v4_definition() -> None:
    """Pure Python over all classes from the definition (g3_lab.exact_G3_py) against the pruned program."""
    for B in list(range(8, 37)) + [41, 47]:
        up, ap, _, _ = g3_lab.exact_G3_py(B)
        for W in (3, 4, 7):
            if B - 2 - W - 2 < 1:
                continue
            u, a, _, _, _ = pruned_G3(B, 2, W)
            check(a == ap and abs(u - up) < 1e-9, "definition B=%d W=%d" % (B, W))
    print("V4 pure Python from the definition, B = 8..36, 41, 47, W in (3, 4, 7): agree", flush=True)


def v5_class_table() -> None:
    """The J-table representatives equal g3_lab.x0_of_class."""
    n = 0
    for B in (33, 64, 97, 200):
        cls = Classes(B)
        for k0 in range(1, B - 3, 3):
            for r0 in range(1, B - 2 - k0, 5):
                for k1 in range(1, B - 1 - k0 - r0, 7):
                    check(cls.x0(k0, r0, k1) == g3_lab.x0_of_class(B, k0, r0, k1), "E3 representative")
                    for r1 in range(1, B - k0 - r0 - k1, 4):
                        check(cls.x0(k0, r0, k1, r1) == g3_lab.x0_of_class(B, k0, r0, k1, r1), "E4 representative")
                        n += 1
    print("V5 class representatives: %d tuples agree with g3_lab.x0_of_class" % n, flush=True)


def verify() -> None:
    compile_c()
    v1_lemma_exact()
    v2_recall()
    v4_definition()
    v5_class_table()
    v3_values(250, (8, 11, 14, 17, 20, 24, 28), "V3a stored values, short windows")
    v3_values(900, (32,), "V3b stored values, W = 32")


def ladder(steps: int, starts: List[int], nproc: int = 6) -> None:
    """Close the ladder B -> ceil(u3(B)) for `steps` three-block steps from each start."""
    import math
    for B0 in starts:
        B, chain = B0, []
        for _ in range(steps):
            cache = g3_lab.load_cache()
            if str(B) not in cache:
                res = pruned_G3(B, nproc, 32)
                store(B, res, 32)
                print("  computed G_3(%d): a3=%d u3=%.9f  %s  %s" % (B, res[1], res[0], res[3], res[4]), flush=True)
                cache = g3_lab.load_cache()
            chain.append(B)
            B = int(math.ceil(cache[str(B)]["u3"]))
        print("ladder %d: %s -> %d" % (B0, " -> ".join(str(b) for b in chain), B), flush=True)


def sample(B: int, P: int, idxs: List[int]) -> None:
    """Sampled check at a width too large for the full exhaustive run.

    The unpruned E4 loop is run on the shards k_0 % P in idxs only.  Every tuple it reports as
    mattering (R >= W+2, e >= W) must be among the candidates of the full pruned run, and the
    exhaustive best of each shard must not exceed the stored G_3(B)."""
    compile_c()
    t0 = time.perf_counter()
    c0 = g3_lab.load_cache()[str(B)]
    cand = tuple_set(run_c(B, 6, 32), "CAND")
    import tempfile
    files = [tempfile.TemporaryFile(mode="w+") for _ in idxs]
    procs = [subprocess.Popen([C_BIN, str(B), str(P), str(i), "32", "dump"], stdout=f, text=True) for i, f in zip(idxs, files)]
    lines: List[str] = []
    for p, f in zip(procs, files):
        assert p.wait() == 0, "C program failed"
        f.seek(0)
        lines += f.read().splitlines()
        f.close()
    true = tuple_set(lines, "TRUE")
    check(true <= cand, "sampled recall B=%d: %d of %d missing" % (B, len(true - cand), len(true)))
    cls, tuples, results = Classes(B), 0, 0
    for line in lines:
        f = line.split()
        if f and f[0] == "RESULT":
            results += 1
            tuples += int(f[14])
            check(int(f[2]) <= c0["a3"] and float(f[8]) <= c0["u3"] + 1e-9, "shard best exceeds stored G_3(%d): %s" % (B, line))
        elif f and f[0] == "FALLBACK":
            typ, k0, r0, k1, r1 = (int(v) for v in f[2:7])
            s = sim3(cls.x0(*((k0, r0, k1) if typ == 3 else (k0, r0, k1, r1))))
            check(s[0] + s[2] + s[4] <= c0["a3"] and u3_of(*s, B) <= c0["u3"] + 1e-9, "fallback exceeds stored G_3(%d): %s" % (B, line))
    check(results == len(idxs), "one RESULT line per sampled shard")
    dt = round(time.perf_counter() - t0, 1)
    if ERRORS == 0:
        cache = g3_lab.load_cache()
        cache[str(B)]["sampled_recall"] = {"shards": "%s of %d" % (",".join(str(i) for i in idxs), P), "tuples": tuples, "mattering": len(true), "seconds": dt}
        save_cache(cache)
    print("  sample G_3(%d): shards %s of %d, %d tuples unpruned, %d mattering tuples all among %d candidates, shard bests <= stored  %.1fs"
          % (B, idxs, P, tuples, len(true), len(cand), dt), flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    t_all = time.perf_counter()
    if mode == "verify":
        verify()
    elif mode == "audit":
        v3_values(int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9, (32,), "audit of stored exhaustive values")
    elif mode == "value":
        Bv = int(sys.argv[2])
        npr = int(sys.argv[3]) if len(sys.argv) > 3 else 6
        Wv = int(sys.argv[4]) if len(sys.argv) > 4 else 32
        compile_c()
        r = pruned_G3(Bv, npr, Wv)
        cache0 = g3_lab.load_cache()
        if str(Bv) in cache0:
            c0 = cache0[str(Bv)]
            check(r[1] == c0["a3"] and abs(r[0] - c0["u3"]) < 1e-9, "value B=%d differs from the stored one" % Bv)
        else:
            store(Bv, r, Wv)
        print(r)
    elif mode == "ladder":
        compile_c()
        ladder(int(sys.argv[2]), [int(v) for v in sys.argv[3:]])
    elif mode == "unpruned":
        # the exhaustive O(B^4) program g3_exact.c on widths stored by the pruned one
        g3_lab.compile_c()
        for Bv in (int(v) for v in sys.argv[2:]):
            t = time.perf_counter()
            u, a, _, _, _ = pruned_G3(Bv, 6, exhaustive=True)
            cache0 = g3_lab.load_cache()
            c0 = cache0[str(Bv)]
            same = a == c0["a3"] and abs(u - c0["u3"]) < 1e-9
            check(same, "unpruned B=%d: exhaustive (%d, %.9f) stored (%d, %.9f)" % (Bv, a, u, c0["a3"], c0["u3"]))
            dt = round(time.perf_counter() - t, 1)
            if same and "method" in c0:
                c0["unpruned_agree"], c0["unpruned_seconds"] = True, dt
                save_cache(cache0)
            print("  unpruned G_3(%d): a3=%d u3=%.9f  %s  %.1fs" % (Bv, a, u, "agrees" if same else "DIFFERS", dt), flush=True)
    elif mode == "sample":
        # sample P i1,i2,... B...   unpruned shards k_0 % P in {i1, i2, ...} against the pruned run
        Pv = int(sys.argv[2])
        idv = [int(v) for v in sys.argv[3].split(",")]
        for Bv in (int(v) for v in sys.argv[4:]):
            sample(Bv, Pv, idv)
    else:
        print(__doc__)
        sys.exit(2)
    print("checks = %d   total_errors = %d   (%.1fs)" % (CHECKS, ERRORS, time.perf_counter() - t_all))
    sys.exit(1 if ERRORS else 0)
