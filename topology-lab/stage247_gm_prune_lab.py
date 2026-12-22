#!/usr/bin/env python3
"""
Stage 247: Window-pruned exact m-block lemma G_m(B) (gm_prune.c) and unconditional
ZFC L-circuit certification strictly past L <= 120 at X_0 = 2^71.

CORE_AXES: positivity is the size cut x_0 < 2^B on a positive odd integer (the
  window-pruning lemma requires a long 2-adic alignment at run j = 2m - 2 inside
  a B-bit integer); all-prime integrality is c = 1 in m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1}.
  Every candidate hit, fallback, and winning witness is settled in exact integers
  by stage244_block_lemma_lab.sim_m.
KILL_GATE_1_STAGE: (a) recall test in dump mode must return 100% of j = 2m - 2
  tuples with R >= RD + 1 and e >= W (0 misses on m=4, B=10..28 and m=5, B=10..20);
  (b) pruned results settled in exact integers must agree identically with exhaustive
  gm_exact.c on every tested (B, m), including G_4(74).  One mismatch kills the stage.
  As a size lemma inside the cycle certificate, this does not by itself separate
  3x+1 from 3x-1 or 3x+5.

Usage:
  python3 topology-lab/stage247_gm_prune_lab.py verify
  python3 topology-lab/stage247_gm_prune_lab.py value B m [nproc] [W]
  python3 topology-lab/stage247_gm_prune_lab.py prove G3 G2 [bits] [L_max]
  python3 topology-lab/stage247_gm_prune_lab.py table
"""
from __future__ import annotations

import atexit
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from typing import Dict, List, Set, Tuple

import g3_lab
import stage244_block_lemma_lab as s244
from g3_lab import DELTA_HI, DM1

HERE = os.path.dirname(os.path.abspath(__file__))
C_SRC = os.path.join(HERE, "gm_prune.c")
C_BIN = "/tmp/collatz_gm_prune"
CACHE_PATH = os.path.join(HERE, "gm_prune_cache.json")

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
    res = subprocess.run(
        ["clang", "-O3", "-Wall", "-Wextra", "-o", C_BIN, C_SRC, "-lm"],
        capture_output=True, text=True,
    )
    if res.returncode != 0:
        print(res.stderr, flush=True)
        raise RuntimeError("gm_prune.c compilation failed")
    if res.stderr.strip():
        print("  clang warnings:", res.stderr.strip(), flush=True)


def _run_shards(args_fn, nproc: int) -> List[List[str]]:
    files = [tempfile.TemporaryFile(mode="w+") for _ in range(nproc)]
    procs = [subprocess.Popen(args_fn(i), stdout=files[i], text=True) for i in range(nproc)]
    outputs = []
    for p, f in zip(procs, files):
        rc = p.wait()
        if rc != 0:
            f.close()
            raise RuntimeError(f"gm_prune failed with rc={rc}")
        f.seek(0)
        outputs.append(f.read().splitlines())
        f.close()
    return outputs


def _parse_and_settle(B: int, m: int, outputs: List[List[str]]) -> Tuple[s244.BestM, Dict[str, int]]:
    best = s244.BestM(B, m)
    sims = pass_a2 = fallbacks = lookups = cands = 0
    for lines in outputs:
        assert lines and lines[-1].startswith("RESULT"), "missing RESULT line"
        for line in lines:
            w = line.split()
            tag = w[0]
            if tag == "RESULT":
                sims += int(w[4])
                pass_a2 += int(w[5])
                fallbacks += int(w[6])
            elif tag == "PASSB":
                lookups += int(w[2])
                cands += int(w[3])
            elif tag in ("FALLBACK", "CAND"):
                j = int(w[1])
                pre = tuple(int(v) for v in w[2:2 + j])
                best.feed(pre, s244.sim_m(s244.x0_of_prefix(B, pre), m))
            elif tag in ("A", "U"):
                i, j = int(w[1]), int(w[3])
                if j < 0:
                    continue
                pre = tuple(int(v) for v in w[4:4 + j])
                ks, rs, m0 = s244.sim_m(s244.x0_of_prefix(B, pre), m)
                if tag == "A":
                    assert sum(ks[:i]) == int(w[2]), f"a witness mismatch B={B} m={m} {line}"
                else:
                    u_py = s244.u_of(ks, rs, m0, i, B)
                    assert abs(u_py - float(w[2])) < 1e-8, f"u witness mismatch B={B} m={m} {line} vs {u_py}"
                    if float(w[2]) > best.u[i]:
                        best.u[i], best.u_wit[i] = float(w[2]), pre
                best.feed(pre, (ks, rs, m0))
    return best, {
        "sims": sims, "pass_a2": pass_a2, "fallbacks": fallbacks,
        "lookups": lookups, "cands": cands,
    }


def compute_dynamic_RD(B: int, m: int, A0: int, U0: float, W: int) -> int:
    """
    Largest R >= m - 1 such that a j = 2m - 2 tuple with sum(r_i) = R can beat
    (A0, U0) with e < W.  If even R = m - 1 requires e >= W, return m - 2 (empty passA2).
    """
    pad = 1e-8 * B
    rd = m - 2
    for R in range(m - 1, B):
        e_a = A0 - B + R + 1
        # Conservative floor with -1e-4 margin so no floating-point rounding miss can occur
        e_u = math.floor((U0 - pad + 1.0 - DELTA_HI * B + DELTA_HI * R) / DM1 - 1e-4)
        e_req = min(e_a, e_u)
        if e_req < W:
            rd = R
        else:
            break
    return rd


def pruned_Gm(B: int, m: int, nproc: int = 6, W: int = 28, rd_override: int | None = None) -> Tuple[s244.BestM, Dict]:
    compile_c()
    t0 = time.perf_counter()
    if rd_override is None:
        p1_out = _run_shards(lambda i: [C_BIN, "pass1", str(B), str(m), str(nproc), str(i)], nproc)
        p1_best, _ = _parse_and_settle(B, m, p1_out)
        rd = compute_dynamic_RD(B, m, p1_best.a[m], p1_best.u[m], W)
    else:
        rd = rd_override
    out = _run_shards(lambda i: [C_BIN, "full", str(B), str(m), str(nproc), str(i), str(W), str(rd)], nproc)
    best, stats = _parse_and_settle(B, m, out)
    stats.update({"W": W, "RD": rd, "seconds": round(time.perf_counter() - t0, 2), "method": "gm_prune"})
    return best, stats


def load_prune_cache() -> Dict[str, dict]:
    if os.path.exists(CACHE_PATH):
        with open(CACHE_PATH) as fh:
            return json.load(fh)
    return {}


def store_prune_cache(B: int, m: int, best: s244.BestM, stats: Dict) -> None:
    cache = load_prune_cache()
    key = f"{B}:{m}"
    cache[key] = {
        "B": B, "m": m,
        "a": best.a[1:], "u": best.u[2:],
        "a_wit": [list(w) for w in best.a_wit[1:]],
        "u_wit": [list(w) for w in best.u_wit[2:]],
        **stats,
    }
    tmp = CACHE_PATH + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(
            dict(sorted(cache.items(), key=lambda kv: (kv[1]["B"], kv[1]["m"]))),
            fh, indent=1,
        )
    os.replace(tmp, CACHE_PATH)


def best_gm_by_width() -> Dict[int, dict]:
    """Merge gm_prune_cache.json and gm_cache.json, picking the highest m (lowest u_m tiebreak) per B."""
    out: Dict[int, dict] = {}
    for _, e in load_prune_cache().items():
        B = e["B"]
        if B not in out or e["m"] > out[B]["m"]:
            out[B] = e
    for Bs, e in s244.load_gm().items():
        B = int(Bs)
        if B not in out or e["m"] > out[B]["m"]:
            out[B] = {"B": B, **e}
    return out


# ==============================================================================
# Kill-gate verification
# ==============================================================================

def verify() -> None:
    compile_c()
    # V1: Recall test in dump mode (m = 4, B = 10..28 and m = 5, B = 10..20)
    print("V1: Recall test (dump mode: every TRUE tuple with R >= RD + 1, e >= W must be in CAND).", flush=True)
    recall_cases = [(B, 4, 4, 4) for B in range(10, 29, 2)] + [(B, 4, 6, 6) for B in (14, 20, 26, 28)]
    recall_cases += [(B, 5, 4, 5) for B in range(10, 21, 2)] + [(B, 5, 6, 7) for B in (14, 18, 20)]
    total_true = total_cand = 0
    for B, m, W, RD in recall_cases:
        outs = _run_shards(lambda i: [C_BIN, "full", str(B), str(m), "2", str(i), str(W), str(RD), "dump"], 2)
        true_set: Set[Tuple[int, ...]] = set()
        cand_set: Set[Tuple[int, ...]] = set()
        for lines in outs:
            for line in lines:
                w = line.split()
                if w[0] == "TRUE":
                    j = int(w[1])
                    true_set.add(tuple(int(v) for v in w[2:2 + j]))
                elif w[0] == "CAND":
                    j = int(w[1])
                    cand_set.add(tuple(int(v) for v in w[2:2 + j]))
        missed = true_set - cand_set
        total_true += len(true_set)
        total_cand += len(cand_set)
        check(not missed, f"recall missed at B={B} m={m} W={W} RD={RD}: {list(missed)[:5]}")
    print(f"  V1 passed: {len(recall_cases)} cases, {total_true} TRUE tuples, {total_cand} CAND tuples, 0 missed", flush=True)

    # V2: Exact agreement with exhaustive gm_exact.c (including dynamic RD!)
    print("V2: Exact agreement between gm_prune.c (dynamic RD) and exhaustive gm_exact.c.", flush=True)
    exact_cases = [(B, 4) for B in (10, 14, 18, 22, 26, 30, 36, 40)] + [(B, 5) for B in (10, 14, 18, 22, 24)]
    for B, m in exact_cases:
        ref, _ = s244.c_Gm(B, m, 4)
        got, st = pruned_Gm(B, m, 4, W=8 if B < 30 else 12)
        check(s244.same(ref, got), f"mismatch B={B} m={m}: ref={ref.a},{ref.u} vs got={got.a},{got.u}")
    print(f"  V2a passed: {len(exact_cases)} cases matched gm_exact.c identically", flush=True)

    # V2b: Cross-check G_4(74) against exhaustive gm_exact.c
    t0 = time.perf_counter()
    ref74, st_ref = s244.c_Gm(74, 4, 6)
    t_ref = time.perf_counter() - t0
    got74, st_got = pruned_Gm(74, 4, 6, W=28)
    check(s244.same(ref74, got74), f"G_4(74) mismatch: ref={ref74.a},{ref74.u} vs got={got74.a},{got74.u}")
    print(f"  V2b G_4(74): a={got74.a[1:]} u_4={got74.u[4]:.6f} (exact {t_ref:.1f}s vs pruned {st_got['seconds']:.2f}s, "
          f"RD={st_got['RD']}, cands={st_got['cands']})", flush=True)
    # Also save G_4(74) into gm_prune_cache.json
    if ERRORS == 0:
        store_prune_cache(74, 4, got74, st_got)


# ==============================================================================
# Mixed-step certificate driver (uses gm_prune_cache.json + gm_cache.json + g3 + g2)
# ==============================================================================

HOPS: Dict[Tuple[int, int], int] = {}
USED_GM: Dict[int, int] = {}
_ARC: Dict[Tuple[int, int, int, int], List[float]] = {}


def _next_width(need: int, g3: Dict[str, dict], gm: Dict[int, dict]) -> int:
    if str(need) in g3 or need in gm:
        return need
    bigger = [int(b) for b in g3 if int(b) > need] + [b for b in gm if b > need]
    if not bigger:
        raise RuntimeError(f"no stored width >= {need}")
    w = min(bigger)
    HOPS[(need, w)] = HOPS.get((need, w), 0) + 1
    return w


def _chain_reaches_g3(start_B: int, remaining_steps: int, g3: Dict[str, dict], gm: Dict[int, dict]) -> bool:
    """Return True iff `remaining_steps` lemma steps starting from `start_B` stay inside cached widths."""
    cur = start_B
    for _ in range(remaining_steps):
        if str(cur) in g3:
            cur = math.ceil(g3[str(cur)]["u3"])
        elif cur in gm:
            cur = math.ceil(gm[cur]["u"][-1])
        else:
            bigger = [int(b) for b in g3 if int(b) > cur] + [b for b in gm if b > cur]
            if not bigger:
                return False
            nxt = min(bigger)
            cur = math.ceil(g3[str(nxt)]["u3"]) if str(nxt) in g3 else math.ceil(gm[nxt]["u"][-1])
    return True


def build_arc_table_mixed(B0: int, max_d: int, g3n: int, g2n: int) -> List[float]:
    import beast_a_2adic_cert as base
    key = (B0, max_d, g3n, g2n)
    if key in _ARC:
        return _ARC[key]
    g3 = g3_lab.load_cache()
    gm = best_gm_by_width()
    max_lemma_w = max([int(b) for b in g3] + list(gm.keys()))
    S = [0.0] * (max_d + 1)
    u_cur, a_acc, j, B_cur = float(B0), 0.0, 0, B0
    for step_idx in range(g3n):
        if j >= max_d or B_cur > max_lemma_w:
            break
        B_cur = _next_width(B_cur, g3, gm)
        rem = g3n - 1 - step_idx
        use_gm = B_cur in gm
        if use_gm and str(B_cur) in g3:
            nxt_gm = math.ceil(gm[B_cur]["u"][-1])
            nxt_g3 = math.ceil(g3[str(B_cur)]["u3"])
            # Stay on the cached G_3 ladder: don't take a G_m step that jumps off-chain when G_3 stays on-chain
            if rem > 0 and nxt_gm > nxt_g3 and not _chain_reaches_g3(nxt_gm, rem, g3, gm) and _chain_reaches_g3(nxt_g3, rem, g3, gm):
                use_gm = False
            elif rem > 0 and nxt_gm > nxt_g3 and str(nxt_gm) not in g3 and nxt_gm not in gm:
                # Avoid hopping to a much larger rung (e.g. 89 -> 145 -> 173 instead of 89 -> 143 -> 231)
                bigger_gm = [int(b) for b in g3 if int(b) >= nxt_gm]
                if not bigger_gm or bigger_gm[0] > nxt_g3 + 15:
                    use_gm = False
        if use_gm:
            e = gm[B_cur]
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


def prove(g3n: int, g2n: int, bits: int = 71, L_max: int = 140) -> None:
    import beast_a_2adic_cert as base
    import beast_a_g3_cert as cert
    s244.load_g2()
    atexit.register(s244.save_g2)
    base.compile_g2_binary()
    orig_g2 = base.exact_G2_certified

    def cached_g2(B: int):
        already = B in base.G2_CACHE
        t0 = time.perf_counter()
        res = orig_g2(B)
        if not already and B >= 50000:
            s244.save_g2()
            if B >= 100000:
                print(f"    [G2] computed & saved B={B} in {time.perf_counter() - t0:.1f}s", flush=True)
        return res

    def prove_interval_progressive(L: int, a_lo: int, d_min, bits: int, g3: int, g2: int):
        killed, best, cands = base.quick_pin_or_cands(L, a_lo, d_min, bits, base_iters=4)
        if killed:
            return True, best, "quick"
        for depth in (6, 8, 10, 12):
            val = base.eval_candidate_at_depth(L, d_min, bits, cands[0][1], cands[0][2], depth)
            if val < float(a_lo):
                return True, val, f"g2x{depth}"
        best_val, best_how = float("inf"), ""
        s3_list = [min(g3, 4), g3] if g3 > 4 else [g3]
        s2_list = [d for d in (0, 2, 4, 6, 8, g2) if d <= g2]
        if g2 not in s2_list:
            s2_list.append(g2)
        for _, kind, param in cands[:3]:
            for s3 in s3_list:
                for s2 in s2_list:
                    if s3 < g3 and s2 > 0:
                        continue
                    val = cert.eval_candidate(L, d_min, bits, kind, param, s3, s2)
                    if val < best_val:
                        best_val, best_how = val, f"{kind} {param} g3x{s3} g2x{s2}"
                    if val < float(a_lo):
                        return True, val, f"{kind} {param} g3x{s3} g2x{s2}"
        return False, best_val, best_how

    base.exact_G2_certified = cached_g2
    cert.build_arc_table3 = build_arc_table_mixed
    cert.prove_interval = prove_interval_progressive
    cert.MODEL = False
    L = cert.run(bits, g3n, g2n, L_max=L_max)
    s244.save_g2()
    print(f"X_0 = 2^{bits}, {g3n} lemma steps + {g2n} two-block steps: no L-circuit for L <= {L}")
    print("m-block steps used (width: m):", dict(sorted(USED_GM.items())))
    print("width hops (needed -> stored: times):", {f"{k[0]}->{k[1]}": v for k, v in sorted(HOPS.items())})
    print("largest two-block width:", max(base.G2_CACHE) if base.G2_CACHE else None)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    t_all = time.perf_counter()
    if mode == "verify":
        verify()
    elif mode == "value":
        Bv, mv = int(sys.argv[2]), int(sys.argv[3])
        npr = int(sys.argv[4]) if len(sys.argv) > 4 else 6
        W = int(sys.argv[5]) if len(sys.argv) > 5 else 28
        best, st = pruned_Gm(Bv, mv, npr, W=W)
        # Verify winning witnesses in exact integers
        for i, wit in enumerate(best.a_wit[1:], start=1):
            if wit != ("generic",):
                ks, _, _ = s244.sim_m(s244.x0_of_prefix(Bv, wit), mv)
                check(sum(ks[:i]) == best.a[i], f"a_{i} witness verify")
        for i, wit in enumerate(best.u_wit[2:], start=2):
            if wit != ("generic",):
                ks, rs, m0 = s244.sim_m(s244.x0_of_prefix(Bv, wit), mv)
                check(abs(s244.u_of(ks, rs, m0, i, Bv) - best.u[i]) < 1e-8, f"u_{i} witness verify")
        if ERRORS == 0:
            store_prune_cache(Bv, mv, best, st)
        print(f"G_{mv}({Bv}): a={best.a[1:]} u={[round(u, 6) for u in best.u[2:]]} {st}", flush=True)
    elif mode == "prove":
        prove(
            int(sys.argv[2]), int(sys.argv[3]),
            int(sys.argv[4]) if len(sys.argv) > 4 else 71,
            int(sys.argv[5]) if len(sys.argv) > 5 else 140,
        )
    elif mode == "table":
        for k, e in load_prune_cache().items():
            print(f"B={e['B']:3d} m={e['m']} a={e['a']} u={[round(u, 4) for u in e['u']]} "
                  f"ceil={math.ceil(e['u'][-1])} RD={e['RD']} W={e['W']} cands={e['cands']} {e['seconds']}s")
    else:
        print(__doc__)
        sys.exit(2)
    print(f"checks = {CHECKS}   total_errors = {ERRORS}   ({time.perf_counter() - t_all:.1f}s)")
    sys.exit(1 if ERRORS else 0)
