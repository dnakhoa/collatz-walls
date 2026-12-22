#!/usr/bin/env python3
"""
L-circuit bound with a three-block ladder.

Same proof as beast_a_2adic_cert.py (experiment 3) with one change: the arc table
S[d] >= k_0 + ... + k_{d-1} is built from `g3` three-block steps (g3_lab.exact_G3),
then `g2` two-block steps (exact_G2_certified), then the classical bound.

Usage:
  python3 beast_a_g3_cert.py plan  G3 G2 [bits]    NOT A PROOF: uses a model for uncomputed G_3
                                                   values, to find which widths a proof would need
  python3 beast_a_g3_cert.py prove G3 G2 [bits]    rigorous: every G_3 value must be in g3_cache.json
                                                   (compute with: python3 g3_lab.py value B)
"""
import math
import sys
from decimal import Decimal
from typing import Dict, List, Optional, Set, Tuple

import beast_a_2adic_cert as base
import g3_lab

DELTA_HI = base.DELTA_HI
ARC3_CACHE: Dict[Tuple, List[float]] = {}
NEEDED_G3: Set[int] = set()
NEEDED_G2: Set[int] = set()
MODEL = False
MODEL_USED = False
FIRST_MISSING: Set[int] = set()  # uncomputed widths whose whole ladder below them is exact


def g3_value(B: int) -> Tuple[float, int]:
    """(u3, a3) at width B: exact from the cache, or (plan mode only) a pessimistic model."""
    global MODEL_USED
    NEEDED_G3.add(B)
    cache = g3_lab.load_cache()
    if str(B) in cache:
        return cache[str(B)]["u3"], cache[str(B)]["a3"]
    if not MODEL:
        raise RuntimeError(f"G_3({B}) is not in the cache; run: python3 g3_lab.py value {B}")
    MODEL_USED = True
    e = 4.0 * math.log2(B) - 10.0
    return DELTA_HI * B + (DELTA_HI - 1.0) * e, int(math.ceil(B + e))


_G3_MEMO: Dict[int, Tuple[float, int]] = {}


def g3_memo(B: int) -> Tuple[float, int]:
    if B not in _G3_MEMO:
        _G3_MEMO[B] = g3_value(B)
    return _G3_MEMO[B]


def build_arc_table3(B0: int, max_d: int, g3: int, g2: int) -> List[float]:
    """S[0..max_d] with S[d] >= k_0 + ... + k_{d-1} for every arc starting at u_0 <= B0."""
    key = (B0, max_d, g3, g2)
    if key in ARC3_CACHE:
        return ARC3_CACHE[key]
    S = [0.0] * (max_d + 1)
    B_cur = B0
    u_cur = float(B0)
    a_acc = 0.0
    j = 0
    exact_chain = True
    for _ in range(g3):
        if j + 3 > max_d:
            break
        if exact_chain and str(B_cur) not in g3_lab.load_cache():
            FIRST_MISSING.add(B_cur)
            exact_chain = False
        u3, a3 = g3_memo(B_cur)
        NEEDED_G2.add(B_cur)
        _, a2, _ = base.exact_G2_certified(B_cur)
        S[j + 1] = a_acc + u_cur
        S[j + 2] = a_acc + float(a2)
        a_acc += float(a3)
        S[j + 3] = a_acc
        u_cur = u3
        B_cur = int(math.ceil(u3))
        j += 3
    for _ in range(g2):
        if j + 2 > max_d:
            break
        NEEDED_G2.add(B_cur)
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
    ARC3_CACHE[key] = S
    return S


def pin_value(L: int, p: int, rem_lam: Decimal, g3: int, g2: int) -> float:
    u_pin = math.log2(1.0 + float(Decimal(L - p) / rem_lam))
    b_pin = int(math.ceil(u_pin))
    if b_pin <= 115:
        S = build_arc_table3(b_pin, L, g3, g2)
        return base.max_sum_parts_dp(S, L, p + 1, (b_pin, L, "g3", g3, g2))
    return (float(p) + (DELTA_HI ** (L - p) - 1.0) / (DELTA_HI - 1.0)) * u_pin


def eval_candidate(L: int, d_min: Decimal, bits: int, kind: str, param: int, g3: int, g2: int) -> float:
    """Upper bound for a over all L-circuits compatible with the candidate split (pin p, or cut at u_cut)."""
    if kind == "pin":
        rem_lam = d_min - Decimal(param) / Decimal(1 << bits)
        return pin_value(L, param, rem_lam, g3, g2)
    u_cut = param
    val_a = build_arc_table3(u_cut, L, g3, g2)[L]
    inv_cut = Decimal(1) / Decimal((1 << u_cut) - 1)
    if d_min >= Decimal(L) * inv_cut:
        return val_a
    val_b = float("inf")
    for p in range(L):
        rem_lam = d_min - Decimal(p) * inv_cut
        if rem_lam <= 0:
            break
        val_b = min(val_b, pin_value(L, p, rem_lam, g3, g2))
    return max(val_a, val_b)


def prove_interval(L: int, a_lo: int, d_min: Decimal, bits: int, g3: int, g2: int) -> Tuple[bool, float, str]:
    """Kill the interval with the old two-block ladder if possible, else with the three-block one."""
    killed, best, cands = base.quick_pin_or_cands(L, a_lo, d_min, bits, base_iters=4)
    if killed:
        return True, best, "quick"
    for depth in (6, 8, 10, 12):
        val = base.eval_candidate_at_depth(L, d_min, bits, cands[0][1], cands[0][2], depth)
        if val < float(a_lo):
            return True, val, f"g2x{depth}"
    best_val, best_how = float("inf"), ""
    for _, kind, param in cands[:3]:
        steps = [(min(g3, 4), 0), (g3, 0), (g3, g2)] if g3 > 4 else [(g3, 0), (g3, g2)]
        for s3, s2 in steps:
            val = eval_candidate(L, d_min, bits, kind, param, s3, s2)
            if val < best_val:
                best_val, best_how = val, f"{kind} {param} g3x{s3} g2x{s2}"
            if val < float(a_lo):
                return True, val, f"{kind} {param} g3x{s3} g2x{s2}"
    return False, best_val, best_how


def run(bits: int, g3: int, g2: int, L_max: int = 130) -> int:
    a_top = base.a_lmn_audited(L_max)
    convs = base.cf_convergents_full(a_top)
    assert convs[-1][1] > a_top, "continued-fraction table too short"
    inv_X0 = Decimal(1) / Decimal(1 << bits)
    last_killed = 0
    for L in range(1, L_max + 1):
        a_lmn_L = base.a_lmn_audited(L)
        surv = None
        n_int = 0
        hows: Dict[str, int] = {}
        for idx in range(1, len(convs) - 2, 2):
            m, q_m, _, _, d_m = convs[idx]
            if q_m > a_lmn_L:
                break
            _, q_next, _, _, d_next = convs[idx + 1]
            _, _, _, cf_m2, _ = convs[idx + 2]
            for t in range(cf_m2):
                a_lo = q_m + t * q_next
                if a_lo > a_lmn_L:
                    break
                d_min = d_m + t * d_next
                if d_min <= 0:
                    continue
                if d_min < Decimal(L) * inv_X0:
                    n_int += 1
                    killed, a_max, how = prove_interval(L, a_lo, d_min, bits, g3, g2)
                    tag = how.split()[0] if how.startswith(("quick", "g2x")) else " ".join(how.split()[2:])
                    hows[tag] = hows.get(tag, 0) + 1
                    if not killed:
                        surv = (m, t, a_lo, a_max, a_max / float(a_lo), how)
                        break
            if surv:
                break
        if surv:
            print(f"  [2^{bits}] first survivor L={L}: convergent {surv[0]} t={surv[1]} a_lo={surv[2]:,} "
                  f"a_max={surv[3]:.3e} ratio={surv[4]:.4f} best={surv[5]}", flush=True)
            break
        last_killed = L
        if L >= 100:
            print(f"  [2^{bits}] L={L} killed ({n_int} intervals; {hows})", flush=True)
    return last_killed


def main() -> None:
    global MODEL
    if len(sys.argv) < 4 or sys.argv[1] not in ("plan", "prove"):
        print(__doc__)
        return
    MODEL = sys.argv[1] == "plan"
    g3, g2 = int(sys.argv[2]), int(sys.argv[3])
    bits_list = [int(sys.argv[4])] if len(sys.argv) > 4 else [68, 71]
    base.compile_g2_binary()
    for bits in bits_list:
        Lk = run(bits, g3, g2)
        status = "MODEL RUN, NOT A PROOF" if MODEL_USED else "every G_3 and G_2 value exact"
        print(f"X_0 = 2^{bits}, {g3} three-block steps + {g2} two-block steps: no L-circuit for L <= {Lk}   [{status}]")
    cache = g3_lab.load_cache()
    missing = sorted(b for b in NEEDED_G3 if str(b) not in cache)
    print("G_3 widths used:", sorted(NEEDED_G3))
    print("G_3 widths not yet computed:", missing)
    print("FIRST_MISSING", " ".join(str(b) for b in sorted(FIRST_MISSING)))
    print("largest G_2 width used:", max(NEEDED_G2) if NEEDED_G2 else None, " count:", len(NEEDED_G2))


if __name__ == "__main__":
    main()
