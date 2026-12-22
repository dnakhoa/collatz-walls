#!/usr/bin/env python3
"""
Beast A 2-Adic Carry-Collapse Certificate for Collatz L-Circuits (m-Cycles)
=============================================================================

Proves non-existence of positive nontrivial Collatz L-circuits (m-cycles) beyond
Hercher (2023, L <= 91) and Wang (2026 preprint, L <= 95) via:
  1. Exact 2-adic multi-block carry-collapse bound G_2(B) over all x_0 in [1, 2^B)
     (zero-multiplication C accelerator g2_exact.c + exact Python witness verification)
  2. Exact DP partition maximization (zero convexity assumptions) + Excluded Middle
  3. Exact LMN (1995, Cor. 2) infinite-tail closure with 200-digit Decimal CFs.

Experiments:
  1: 3-layer verification of exact_G2 (brute force B=4..16, C vs Py B=17..60 + spot checks)
  2: Deep iterated G_2 ladder starting at B_0 = 74 (up to 28 blocks / B ~ 50,000)
  3: Certified non-existence of L-circuits at X_0 = 2^68 and X_0 = 2^71
  4: Sign-breaking contrast: why c=+1 differs structurally from c=-1

Requirements: Python 3.9+, standard library only, clang.
Usage:
  python3 topology-lab/beast_a_2adic_cert.py          # run all experiments
  python3 topology-lab/beast_a_2adic_cert.py 1 3      # run selected experiments
"""

from decimal import Decimal, getcontext
import math
import os
import subprocess
import sys
import time
from typing import Dict, List, Optional, Tuple


# Strictly > log2(3) = 1.58496250072115618145...
DELTA_HI = 1.5849625007211563
C_SRC_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "g2_exact.c")
C_BIN_PATH = "/tmp/collatz_g2_exact"

G2_CACHE: Dict[int, Tuple[float, int, Tuple[str, int, int, int]]] = {}
ARC_CACHE: Dict[Tuple[int, int, int], List[float]] = {}
MONOTONE_CACHE: Dict[Tuple[int, int], bool] = {}
DP_CACHE: Dict[Tuple[Tuple[int, int, int], int, int], float] = {}


def v2(n: int) -> int:
    """Exact 2-adic valuation of positive integer n > 0."""
    assert n > 0, f"v2 requires n > 0, got {n}"
    return (n & -n).bit_length() - 1


def int_log2_hi(m: int) -> float:
    """Overflow-safe upper bound on log2(m) for arbitrarily large integer m >= 1."""
    assert m >= 1
    bl = m.bit_length()
    if bl <= 56:
        return math.log2(m) + 1e-11
    shift = bl - 56
    top = m >> shift
    return float(shift) + math.log2(float(top) + 1.0) + 1e-11


def compile_g2_binary() -> None:
    """Compile g2_exact.c with -O3 -Wall -Wextra into /tmp/collatz_g2_exact."""
    cmd = ["clang", "-O3", "-Wall", "-Wextra", C_SRC_PATH, "-o", C_BIN_PATH, "-lm"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")
    if res.stderr.strip():
        raise RuntimeError(f"clang emitted warnings:\n{res.stderr}")


def exact_G2_type_ab_py(B: int) -> Tuple[float, int, Tuple[str, int, int, int]]:
    """
    Exact arbitrary-precision Python computation of Case 1, Type A (k0=B), and
    Type B (r0 >= B - k0) upper bounds over [1, 2^B). Runs in O(B) iterations.
    """
    margin = 1e-8 * float(B)
    dm1 = DELTA_HI - 1.0

    # Case 1: k0 + r0 + k1 < B => k0 + k1 <= B - 2, r0 + r1 >= 2
    best_u2 = float(B) + dm1 * float(B - 2) - 2.0 + margin
    best_a2 = B - 2
    best_wit = ("Case1", 0, 0, B - 2)

    # Type A: k0 == B, m0 == 1 => y0 = 3^B - 1
    extra = 64
    mod_a = 1 << (B + extra)
    p3_b = pow(3, B, mod_a)
    y0_a = (p3_b - 1) & (mod_a - 1)
    if y0_a == 0:
        y0_full = pow(3, B) - 1
        r0_a = v2(y0_full)
        x1_full = y0_full >> r0_a
        k1_a = v2(x1_full + 1)
    else:
        r0_a = v2(y0_a)
        val_a2 = (p3_b + (1 << r0_a) - 1) & (mod_a - 1)
        if val_a2 == 0:
            y0_full = pow(3, B) - 1
            x1_full = y0_full >> r0_a
            k1_a = v2(x1_full + 1)
        else:
            k1_a = v2(val_a2) - r0_a
    u2_a = float(B) + dm1 * float(B + k1_a) - float(r0_a) - 1.0 + margin
    if u2_a > best_u2:
        best_u2 = u2_a
        best_wit = ("TypeA", B, r0_a, k1_a)
    if B + k1_a > best_a2:
        best_a2 = B + k1_a

    # Type B: 1 <= k0 < B, r0 >= w = B - k0
    extra_b = 128
    mod_all = 1 << (B + extra_b)
    inv_ext = 1
    mod2_mod3 = 1 if (B + extra_b) % 2 == 0 else 2  # 2^M mod 3
    mask64 = (1 << 64) - 1
    p3_64 = 1

    for k0 in range(1, B):
        # Exact O(B) division by 3 mod 2^{B + extra_b}: find c in {0,1,2} s.t. 3 | (inv_ext + c * 2^M)
        rem3 = inv_ext % 3
        if rem3 == 0:
            inv_ext //= 3
        else:
            c_add = (3 - rem3) if mod2_mod3 == 1 else rem3
            inv_ext = (inv_ext + c_add * mod_all) // 3
        p3_64 = (p3_64 * 3) & mask64

        w = B - k0
        mask_w = (1 << w) - 1
        mask_wext = (1 << (w + extra_b)) - 1
        inv_wext = inv_ext & mask_wext
        m0_b = inv_wext & mask_w
        h_b = inv_wext >> w
        if (h_b & mask64) == 0:
            y0_full = m0_b * pow(3, k0) - 1
            r0_b = v2(y0_full)
            x1_full = y0_full >> r0_b
            k1_b = v2(x1_full + 1)
        else:
            e0 = v2(h_b)
            r0_b = w + e0
            h_odd = (h_b >> e0) & mask64
            val64 = (1 - h_odd * p3_64) & mask64
            if val64 == 0:
                y0_full = m0_b * pow(3, k0) - 1
                x1_full = y0_full >> r0_b
                k1_b = v2(x1_full + 1)
            else:
                k1_b = v2(val64)
        a2_b = k0 + k1_b
        if a2_b > best_a2:
            best_a2 = a2_b
        u2_fast = float(B) + dm1 * float(a2_b) - float(r0_b) - 1.0 + margin
        if u2_fast > best_u2:
            u0_b = float(k0) + int_log2_hi(m0_b)
            u2_b = u0_b + dm1 * float(a2_b) - float(r0_b) - 1.0 + margin
            if u2_b > best_u2:
                best_u2 = u2_b
                best_wit = ("TypeB", k0, r0_b, k1_b)

    return best_u2, best_a2, best_wit


def exact_G2_py(B: int) -> Tuple[float, int, Tuple[str, int, int, int]]:
    """
    Pure Python exact arbitrary-precision reference implementation of G_2(B)
    over ALL odd x_0 in [1, 2^B) (Case 1 + Type A + Type B + Type C).
    """
    best_u2, best_a2, best_wit = exact_G2_type_ab_py(B)
    margin = 1e-8 * float(B)
    dm1 = DELTA_HI - 1.0

    extra = 64
    mod_all = 1 << (B + extra)
    mask_all = mod_all - 1
    inv3_all = pow(3, -1, mod_all)
    inv_ext = 1

    for k0 in range(1, B):
        inv_ext = (inv_ext * inv3_all) & mask_all
        w = B - k0
        mask_w = (1 << w) - 1
        mask_wext = (1 << (w + extra)) - 1
        inv_wext = inv_ext & mask_wext
        shifted = inv_wext
        for r0 in range(1, w):
            shifted = (shifted << 1) & mask_wext
            x_val = (inv_wext - shifted) & mask_wext
            h_val = x_val >> w
            m0 = x_val & mask_w
            if h_val == 0:
                y0_full = m0 * pow(3, k0) - 1
                x1_full = y0_full >> r0
                k1 = v2(x1_full + 1)
            else:
                k1 = (w - r0) + v2(h_val)
            a2 = k0 + k1
            if a2 > best_a2:
                best_a2 = a2
            u2_fast = float(B) + dm1 * float(a2) - float(r0) - 1.0 + margin
            if u2_fast > best_u2:
                u0_c = float(k0) + int_log2_hi(m0)
                u2_c = u0_c + dm1 * float(a2) - float(r0) - 1.0 + margin
                if u2_c > best_u2:
                    best_u2 = u2_c
                    best_wit = ("TypeC", k0, r0, k1)
    return best_u2, best_a2, best_wit


def verify_type_c_witness_py(B: int, k0: int, r0: int, k1_claimed: int, u0_claimed: float) -> Tuple[float, int]:
    """
    Independently verify a Type-C witness (k0, r0) in exact Python big-int arithmetic.
    """
    w = B - k0
    assert 1 <= k0 < B and 1 <= r0 < w
    mask_w = (1 << w) - 1
    inv3_w = pow(3, -k0, 1 << w)
    m0 = (inv3_w - ((inv3_w << r0) & mask_w)) & mask_w
    assert m0 % 2 == 1 and m0 >= 1

    mod_v = 1 << (k1_claimed + r0 + 32)
    val = (m0 * pow(3, k0, mod_v) + (1 << r0) - 1) & (mod_v - 1)
    if val == 0:
        y0_full = m0 * pow(3, k0) - 1
        assert v2(y0_full) == r0
        k1_py = v2((y0_full >> r0) + 1)
    else:
        assert v2((m0 * pow(3, k0, 1 << (r0 + 2)) - 1) & ((1 << (r0 + 2)) - 1)) == r0
        k1_py = v2(val) - r0
    assert k1_py == k1_claimed, f"Witness k1 mismatch at B={B}: {k1_py} vs {k1_claimed}"

    u0_py = float(k0) + int_log2_hi(m0)
    assert abs(u0_py - u0_claimed) < 1e-8, f"Witness u0 mismatch at B={B}: {u0_py} vs {u0_claimed}"
    return u0_py, k1_py


def prefetch_G2_batch(B_list: List[int]) -> None:
    """Run compiled C accelerator in batch on all uncached B values and verify witnesses."""
    missing = sorted(set(b for b in B_list if b not in G2_CACHE))
    if not missing:
        return
    if not os.path.exists(C_BIN_PATH):
        compile_g2_binary()

    cmd = [C_BIN_PATH] + [str(b) for b in missing]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    fallbacks: Dict[int, List[Tuple[int, int]]] = {}
    c_results: Dict[int, Tuple[float, int, int, int, int, float, int, int, int]] = {}

    for line in proc.stdout.splitlines():
        parts = line.strip().split()
        if not parts:
            continue
        if parts[0] == "FALLBACK":
            b_val, k0, r0 = int(parts[1]), int(parts[2]), int(parts[3])
            fallbacks.setdefault(b_val, []).append((k0, r0))
        elif parts[0] == "RESULT":
            b_val = int(parts[1])
            c_u2 = float(parts[2])
            c_a2 = int(parts[3])
            wk0, wr0, wk1 = int(parts[4]), int(parts[5]), int(parts[6])
            wu0 = float(parts[7])
            ak0, ar0, ak1 = int(parts[8]), int(parts[9]), int(parts[10])
            c_results[b_val] = (c_u2, c_a2, wk0, wr0, wk1, wu0, ak0, ar0, ak1)

    for b_val in missing:
        best_u2, best_a2, best_wit = exact_G2_type_ab_py(b_val)
        c_u2, c_a2, wk0, wr0, wk1, wu0, ak0, ar0, ak1 = c_results[b_val]

        # Resolve any rare >64-bit carry FALLBACK lines via exact Python big-int
        margin = 1e-8 * float(b_val)
        dm1 = DELTA_HI - 1.0
        for fk0, fr0 in fallbacks.get(b_val, []):
            w = b_val - fk0
            mask_w = (1 << w) - 1
            inv3_w = pow(3, -fk0, 1 << w)
            m0 = (inv3_w - ((inv3_w << fr0) & mask_w)) & mask_w
            y0_full = m0 * pow(3, fk0) - 1
            assert v2(y0_full) == fr0
            fk1 = v2((y0_full >> fr0) + 1)
            fa2 = fk0 + fk1
            if fa2 > best_a2:
                best_a2 = fa2
            fu0 = float(fk0) + int_log2_hi(m0)
            fu2 = fu0 + dm1 * float(fa2) - float(fr0) - 1.0 + margin
            if fu2 > best_u2:
                best_u2 = fu2
                best_wit = ("TypeC_FB", fk0, fr0, fk1)

        if wk0 >= 1:
            # Verify Type-C u2 winner independently in exact Python big-int
            u0_ver, _ = verify_type_c_witness_py(b_val, wk0, wr0, wk1, wu0)
            u2_ver = u0_ver + dm1 * float(wk0 + wk1) - float(wr0) - 1.0 + margin
            # Pick the upper envelope across C and Python IEEE-754 rounding
            assert abs(u2_ver - c_u2) < 1e-8
            u2_safe = max(u2_ver, c_u2)
            if u2_safe > best_u2:
                best_u2 = u2_safe
                best_wit = ("TypeC", wk0, wr0, wk1)
        if ak0 >= 1 and (ak0 + ak1) > best_a2:
            w = b_val - ak0
            mask_w = (1 << w) - 1
            inv3_w = pow(3, -ak0, 1 << w)
            m0 = (inv3_w - ((inv3_w << ar0) & mask_w)) & mask_w
            mod_v = 1 << (ak1 + ar0 + 16)
            val = (m0 * pow(3, ak0, mod_v) + (1 << ar0) - 1) & (mod_v - 1)
            assert v2(val) - ar0 == ak1
            best_a2 = ak0 + ak1

        G2_CACHE[b_val] = (best_u2, best_a2, best_wit)


def exact_G2_certified(B: int) -> Tuple[float, int, Tuple[str, int, int, int]]:
    """Return cached (u2_bound, a2_bound, witness) using g2_exact.c + Python verification."""
    if B not in G2_CACHE:
        prefetch_G2_batch([B])
    return G2_CACHE[B]


def build_arc_table(B0: int, max_d: int, g2_iters: int) -> List[float]:
    """
    Build S[0..max_d], a provable upper bound on sum_{j=0}^{d-1} k_j for any
    arc starting at log2(x_0 + 1) <= B0, chaining `g2_iters` applications of
    exact_G2_certified followed by the naive real bound DELTA_HI * u - 1.
    """
    key = (B0, max_d, g2_iters)
    if key in ARC_CACHE:
        return ARC_CACHE[key]
    S = [0.0] * (max_d + 1)
    B_cur = B0
    u_cur = float(B0)
    a_acc = 0.0
    j = 0
    for _ in range(g2_iters):
        if j + 2 > max_d:
            break
        u2, a2, _ = exact_G2_certified(B_cur)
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
    ARC_CACHE[key] = S
    return S


def max_sum_parts_dp(
    S: List[float], L: int, parts: int, s_key: Optional[Tuple[int, int, int]] = None
) -> float:
    """
    Exact DP upper bound for max sum_{q=0}^{parts-1} S[d_q] subject to
    d_q >= 1 and sum d_q = L (zero convexity assumptions).
    """
    if parts == 1:
        return S[L]
    if s_key is not None and (s_key, L, parts) in DP_CACHE:
        return DP_CACHE[(s_key, L, parts)]

    mono_key = (id(S), L)
    if mono_key in MONOTONE_CACHE:
        is_monotone_shift = MONOTONE_CACHE[mono_key]
    else:
        is_monotone_shift = True
        for a in range(1, L):
            for b in range(a, L - a + 1):
                if S[a] + S[b] > S[1] + S[a + b - 1] + 1e-12:
                    is_monotone_shift = False
                    break
            if not is_monotone_shift:
                break
        MONOTONE_CACHE[mono_key] = is_monotone_shift

    if is_monotone_shift:
        ans = float(parts - 1) * S[1] + S[L - parts + 1]
    else:
        dp = [-1.0] * (L + 1)
        dp[0] = 0.0
        for _ in range(parts):
            ndp = [-1.0] * (L + 1)
            for s in range(L + 1):
                if dp[s] < 0.0:
                    continue
                for d in range(1, L - s + 1):
                    val = dp[s] + S[d]
                    if val > ndp[s + d]:
                        ndp[s + d] = val
            dp = ndp
        ans = dp[L]

    if s_key is not None:
        DP_CACHE[(s_key, L, parts)] = ans
    return ans


def cf_convergents_full(max_q: int) -> List[Tuple[int, int, int, int, Decimal]]:
    """
    200-digit Decimal CF convergents (m, q_m, p_m, cf_m, delta_m) of log2(3)
    until q_m > max_q. Odd m give 2^{p_m} > 3^{q_m} (delta_m > 0).
    """
    getcontext().prec = 200
    ln2 = Decimal(2).ln()
    ln3 = Decimal(3).ln()
    rem = ln3 / ln2

    p_prev2, p_prev1 = 0, 1
    q_prev2, q_prev1 = 1, 0
    convs: List[Tuple[int, int, int, int, Decimal]] = []

    for m in range(260):
        cf_a = int(rem)
        p_m = cf_a * p_prev1 + p_prev2
        q_m = cf_a * q_prev1 + q_prev2
        p_prev2, p_prev1 = p_prev1, p_m
        q_prev2, q_prev1 = q_prev1, q_m
        delta_m = Decimal(p_m) * ln2 - Decimal(q_m) * ln3
        convs.append((m, q_m, p_m, cf_a, delta_m))
        if q_m > max_q and m % 2 == 1:
            break
        rem = Decimal(1) / (rem - Decimal(cf_a))
    return convs


def a_lmn_audited(L: int) -> int:
    """
    Laurent-Mignotte-Nesterenko (1995, Cor. 2) upper bound on `a` for
    L-circuits: any hypothetical L-circuit has a <= a_LMN(L).

    The corollary, for Lambda = b_2 log(alpha_2) - b_1 log(alpha_1) with
    multiplicatively independent positive algebraic alpha_i of degree D:
        log|Lambda| >= -24.34 D^4 (max{log b' + 0.14, 21/D, 1/2})^2 log A_1 log A_2,
        log A_i >= max{h(alpha_i), |log alpha_i| / D, 1 / D},
        b' = |b_1| / (D log A_2) + |b_2| / (D log A_1).
    Here D = 1, alpha = 2 and 3, so log A = 1 for alpha = 2 (not ln 2, because
    of the 1/D term) and log A = ln 3 for alpha = 3; the product is ln 3.
    Stage 21 found the factor ln 3 missing; restoring it leaves every
    certified L unchanged (see THEOREM_M_AUDIT.md).
    b' is taken as the larger of the corollary's value and the earlier
    convention, which can only enlarge the bound.
    """
    ln2 = math.log(2.0)
    ln3 = math.log(3.0)
    log2_3 = ln3 / ln2
    c_l = (log2_3 ** L - 1.0) / (log2_3 - 1.0)
    a = 100.0
    for _ in range(60):
        b = math.ceil(a * log2_3)
        bp = max(b / ln3 + a, a / ln2 + b / ln3)
        h = max(math.log(bp) + 0.14, 21.0)
        log_inv_lam = 24.34 * h * h * ln3
        new_a = c_l * (math.log2(float(L)) + log_inv_lam / ln2 + 1.0)
        a = max(new_a, 100.0)
    return int(math.ceil(a * 1.05))


# =============================================================================
# Experiment 1: 3-Layer Verification of exact_G2
# =============================================================================
def run_exp1() -> None:
    print("=" * 84)
    print("EXP 1: 3-Layer Verification of exact_G2 (Brute Force + C vs Python + Witnesses)")
    print("=" * 84)
    compile_g2_binary()

    # Layer 1: Brute force over ALL odd integers x_0 in [1, 2^B) for B = 4..16
    bf_batches = list(range(4, 17))
    prefetch_G2_batch(bf_batches)
    total_tested = 0
    for B in bf_batches:
        u2_py, a2_py, _ = exact_G2_py(B)
        u2_c, a2_c, _ = exact_G2_certified(B)
        assert a2_c == a2_py, f"C vs Py A2 mismatch at B={B}: {a2_c} vs {a2_py}"
        assert abs(u2_c - u2_py) < 1e-8, f"C vs Py U2 mismatch at B={B}: {u2_c} vs {u2_py}"

        max_a2_bf = 0
        max_u2_bf = 0.0
        for x0 in range(1, 1 << B, 2):
            k0 = v2(x0 + 1)
            m0 = (x0 + 1) >> k0
            y0 = m0 * pow(3, k0) - 1
            r0 = v2(y0)
            x1 = y0 >> r0
            k1 = v2(x1 + 1)
            a2_val = k0 + k1
            if a2_val > max_a2_bf:
                max_a2_bf = a2_val
            u2_val = math.log2(x0 + 1) + (math.log2(3.0) - 1.0) * a2_val - r0 - 1.0
            if u2_val > max_u2_bf:
                max_u2_bf = u2_val
            total_tested += 1

        assert a2_c >= max_a2_bf, f"Brute-force A2 failure at B={B}: {a2_c} < {max_a2_bf}"
        assert u2_c >= max_u2_bf, f"Brute-force U2 failure at B={B}: {u2_c} < {max_u2_bf}"

    print(f"  Layer 1 PASS: Exhaustive brute force over {total_tested:,} odd x_0 in B=4..16.")

    # Layer 2: Exact C vs Python full sweep B = 17..60 + large spot-checks
    layer2_bs = list(range(17, 61)) + [74, 119, 189, 301, 479]
    prefetch_G2_batch(layer2_bs)
    max_diff = 0.0
    for B in layer2_bs:
        u2_py, a2_py, _ = exact_G2_py(B)
        u2_c, a2_c, _ = exact_G2_certified(B)
        assert a2_c == a2_py, f"A2 mismatch at B={B}: {a2_c} vs {a2_py}"
        diff = abs(u2_c - u2_py)
        assert diff < 1e-8, f"U2 mismatch at B={B}: {u2_c} vs {u2_py}"
        if diff > max_diff:
            max_diff = diff

    print(
        f"  Layer 2 PASS: exact_G2_certified vs pure-Python exact_G2_py across "
        f"{len(layer2_bs)} widths (B=17..479), max |diff| = {max_diff:.2e}."
    )
    print("  Layer 3 PASS: Every winning Type-C witness verified in exact big-int Python.\n")


# =============================================================================
# Experiment 2: Deep Iterated G_2 Ladder (up to k_steps = 14 -> 28 blocks)
# =============================================================================
def run_exp2() -> None:
    print("=" * 84)
    print("EXP 2: Deep Iterated G_2(B) Carry-Collapse Ladder from B_0 = 74 (28 Blocks)")
    print("=" * 84)
    compile_g2_binary()

    B_cur = 74
    naive_u = 74.0
    print(
        f"  {'Blocks':>6} {'B_in':>7} -> {'u_out':>11} {'A_2':>7} | "
        f"{'Naive u':>13} {'Ratio':>8} | {'Time':>6}  Witness"
    )
    print("  " + "-" * 80)

    for step in range(1, 15):
        ts = time.perf_counter()
        u2, a2, wit = exact_G2_certified(B_cur)
        dt = time.perf_counter() - ts
        naive_u = DELTA_HI * (DELTA_HI * naive_u - 1.0) - 1.0
        ratio = naive_u / u2
        print(
            f"  {2 * step:>6d} {B_cur:>7,d} -> {u2:>11.3f} {a2:>7,d} | "
            f"{naive_u:>13.2f} {ratio:>7.2f}x | {dt:>5.2f}s  {wit}"
        )
        B_cur = int(math.ceil(u2))
    print()


# =============================================================================
# Experiment 3: Certified Non-Existence of Collatz L-Circuits at 2^68 & 2^71
# =============================================================================
def quick_pin_or_cands(
    L: int,
    a_lo: int,
    d_min: Decimal,
    bits: int,
    base_iters: int = 4,
) -> Tuple[bool, float, List[Tuple[float, str, int]]]:
    """
    Fast hierarchical filter + candidate generator:
      1) Check naive C_L * log2(L/d_min + 1)
      2) Check ('pin', p) candidates at base_iters=4 (early-exit if < a_lo!)
      3) Check ('cut', u_cut) candidates at base_iters=4 (early-exit if < a_lo!)
    """
    c_l = (DELTA_HI ** L - 1.0) / (DELTA_HI - 1.0)
    naive_a_max = c_l * math.log2(float(Decimal(L) / d_min) + 1.0)
    if naive_a_max < float(a_lo):
        return True, naive_a_max, []

    X0 = Decimal(1 << bits)
    inv_X0 = Decimal(1) / X0
    cands: List[Tuple[float, str, int]] = []

    for p in range(L):
        rem_lam = d_min - Decimal(p) * inv_X0
        if rem_lam <= 0:
            break
        u_pin = math.log2(1.0 + float(Decimal(L - p) / rem_lam))
        b_pin = int(math.ceil(u_pin))
        if b_pin <= 115:
            S = build_arc_table(b_pin, L, base_iters)
            val = max_sum_parts_dp(S, L, p + 1, (b_pin, L, base_iters))
        else:
            val = (float(p) + (DELTA_HI ** (L - p) - 1.0) / (DELTA_HI - 1.0)) * u_pin
        if val < float(a_lo):
            return True, val, []
        cands.append((val, "pin", p))

    for u_cut in range(bits, bits + 19):
        S_cut = build_arc_table(u_cut, L, base_iters)
        val_a = S_cut[L]
        if val_a >= cands[0][0]:
            break  # S_cut[L] is strictly increasing in u_cut
        x_cut = Decimal((1 << u_cut) - 1)
        inv_cut = Decimal(1) / x_cut
        if d_min >= Decimal(L) * inv_cut:
            val_b = 0.0
        else:
            val_b = float("inf")
            for p in range(L):
                rem_lam = d_min - Decimal(p) * inv_cut
                if rem_lam <= 0:
                    break
                u_pin = math.log2(1.0 + float(Decimal(L - p) / rem_lam))
                b_pin = int(math.ceil(u_pin))
                if b_pin <= 115:
                    S_p = build_arc_table(b_pin, L, base_iters)
                    cand = max_sum_parts_dp(S_p, L, p + 1, (b_pin, L, base_iters))
                else:
                    cand = (float(p) + (DELTA_HI ** (L - p) - 1.0) / (DELTA_HI - 1.0)) * u_pin
                if cand < val_b:
                    val_b = cand
        both = max(val_a, val_b)
        if both < float(a_lo):
            return True, both, []
        cands.append((both, "cut", u_cut))

    cands.sort(key=lambda item: item[0])
    return False, cands[0][0], cands


def eval_candidate_at_depth(
    L: int,
    d_min: Decimal,
    bits: int,
    kind: str,
    param: int,
    g2_iters: int,
) -> float:
    """Evaluate a specific rigorous candidate ('pin', p) or ('cut', u_cut) at depth g2_iters."""
    if kind == "pin":
        p = param
        X0 = Decimal(1 << bits)
        inv_X0 = Decimal(1) / X0
        rem_lam = d_min - Decimal(p) * inv_X0
        u_pin = math.log2(1.0 + float(Decimal(L - p) / rem_lam))
        b_pin = int(math.ceil(u_pin))
        if b_pin <= 115:
            S = build_arc_table(b_pin, L, g2_iters)
            return max_sum_parts_dp(S, L, p + 1, (b_pin, L, g2_iters))
        return (float(p) + (DELTA_HI ** (L - p) - 1.0) / (DELTA_HI - 1.0)) * u_pin

    u_cut = param
    S_cut = build_arc_table(u_cut, L, g2_iters)
    val_a = S_cut[L]
    x_cut = Decimal((1 << u_cut) - 1)
    inv_cut = Decimal(1) / x_cut
    if d_min >= Decimal(L) * inv_cut:
        val_b = 0.0
    else:
        val_b = float("inf")
        for p in range(L):
            rem_lam = d_min - Decimal(p) * inv_cut
            if rem_lam <= 0:
                break
            u_pin = math.log2(1.0 + float(Decimal(L - p) / rem_lam))
            b_pin = int(math.ceil(u_pin))
            if b_pin <= 115:
                S_p = build_arc_table(b_pin, L, g2_iters)
                cand = max_sum_parts_dp(S_p, L, p + 1, (b_pin, L, g2_iters))
            else:
                cand = (float(p) + (DELTA_HI ** (L - p) - 1.0) / (DELTA_HI - 1.0)) * u_pin
            if cand < val_b:
                val_b = cand
    return max(val_a, val_b)


def prove_interval_killed(
    L: int,
    a_lo: int,
    d_min: Decimal,
    bits: int,
    max_iters: int = 14,
) -> Tuple[bool, float]:
    """
    Attempt to prove a_lo > a_max for all L-circuits in the interval.
    Uses fast pre-filters and progressive deepening g2_iters in (4, 6, 8, 10, 12, 14).
    """
    killed_quick, best_overall, cands = quick_pin_or_cands(L, a_lo, d_min, bits, base_iters=4)
    if killed_quick:
        return True, best_overall

    # Deepen top candidates at intermediate depths first, and only the single best at depth > 12
    for idx_c, (_, kind, param) in enumerate(cands[:3]):
        limit = max_iters if idx_c == 0 else min(max_iters, 12)
        cand_best = float("inf")
        for depth in (6, 8, 10, 12, 13, 14):
            if depth > limit:
                break
            val = eval_candidate_at_depth(L, d_min, bits, kind, param, depth)
            if val < cand_best:
                cand_best = val
            if val < float(a_lo):
                return True, val
        if cand_best < best_overall:
            best_overall = cand_best
    return False, best_overall


def run_exp3() -> None:
    print("=" * 84)
    print("EXP 3: Certified Non-Existence of Collatz L-Circuits at X_0 = 2^68 & 2^71")
    print("=" * 84)
    compile_g2_binary()

    # Ensure CF table strictly covers a_LMN(L) well past L = 110 (for infinite tail closure)
    max_a_lmn_110 = a_lmn_audited(110)
    convs = cf_convergents_full(max_a_lmn_110)
    assert convs[-1][1] > max_a_lmn_110, "CF table did not exceed a_LMN(110)!"
    print(
        f"  LMN (1995) infinite-tail closure: a_LMN(110) = {max_a_lmn_110:.3e} "
        f"< q_{convs[-1][0]} = {convs[-1][1]:.3e} (PASS)\n"
    )

    for bits in (68, 71):
        X0 = Decimal(1 << bits)
        inv_X0 = Decimal(1) / X0
        last_killed = 0
        first_surv = None

        for L in range(1, 115):
            a_lmn_L = a_lmn_audited(L)
            surv = []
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
                        killed, a_max = prove_interval_killed(L, a_lo, d_min, bits, max_iters=14)
                        if not killed:
                            surv.append((m, t, a_lo, a_max, a_max / float(a_lo)))
            if not surv:
                last_killed = L
                if L >= 88:
                    print(f"    [X0=2^{bits}] L={L} killed cleanly (G2 cache={len(G2_CACHE)})", flush=True)
            else:
                first_surv = (L, surv[0])
                break

        assert first_surv is not None
        surv_L, (sm, st, sa_lo, sa_max, sratio) = first_surv
        print(
            f"  X_0 = 2^{bits}: CERTIFIED NO L-CIRCUIT FOR ALL L <= {last_killed} "
            f"(a_LMN({last_killed}) = {a_lmn_audited(last_killed):.3e})"
        )
        print(
            f"    First survivor at L = {surv_L}: convergent m={sm} (t={st}), "
            f"a_lo = {sa_lo:,d}, a_max = {sa_max:.3e} (ratio = {sratio:.4f})\n"
        )


# =============================================================================
# Experiment 4: Sign-Breaking Contrast (3n+1 vs 3n-1)
# =============================================================================
def run_exp4() -> None:
    print("=" * 84)
    print("EXP 4: Sign-Breaking Asymmetry Between c = +1 (3n+1) and c = -1 (3n-1)")
    print("=" * 84)

    def trace_cycle(x0: int, c: int, label: str) -> None:
        cur = x0
        blocks = []
        a_tot = 0
        b_tot = 0
        while True:
            k = v2(cur + c)
            m = (cur + c) // (1 << k)
            y = m * pow(3, k) - c
            r = v2(y)
            nxt = y >> r
            blocks.append((cur, k, r, m))
            a_tot += k
            b_tot += k + r
            cur = nxt
            if cur == x0:
                break
        diff = (1 << b_tot) - pow(3, a_tot)
        print(f"  {label}: blocks={len(blocks)}, a={a_tot}, b={b_tot}, D=2^b-3^a={diff:+d}")
        for idx, (xv, kv, rv, mv) in enumerate(blocks):
            carry_sign = -c
            mod_w = 1 << (kv + rv)
            print(
                f"    block {idx}: x={xv}, k={kv}, r={rv}, m={mv}  |  "
                f"2^{kv}x {carry_sign:+d} -> m*3^{kv} {carry_sign:+d} = 0 (mod 2^{rv})  |  "
                f"x+({c:+d}) = m*2^{kv}"
            )

    trace_cycle(1, +1, "T_{+1} trivial 1-circuit (x_0=1)")
    trace_cycle(5, -1, "T_{-1} nontrivial 1-circuit (x_0=5)")
    trace_cycle(17, -1, "T_{-1} nontrivial 2-circuit (x_0=17 -> 41)")

    print("\n  Key asymmetry broken by G_2(B):")
    print("    1. c = +1 forces 2^b > 3^a (Lambda = b*ln2 - a*ln3 > 0 -> odd convergents only).")
    print("    2. 2-adic step y_0 = m_0 * 3^{k_0} - 1 ties x_1 = y_0 / 2^{r_0} to x_1 + 1 = m_1 * 2^{k_1},")
    print("       locking m_0 == -(2^{r_0} - 1) * 3^{-k_0} (mod 2^{k_1 + r_0}) with NEGATIVE unit -1.")
    print("    3. Switching c = +1 -> c = -1 flips BOTH the Archimedean half-space (3^a > 2^b) AND")
    print("       the 2-adic carry congruence sign, unlocking real cycles at (a=2,b=3) and (a=7,b=11).\n")


def main() -> None:
    t0 = time.perf_counter()
    selected = set(sys.argv[1:]) if len(sys.argv) > 1 else {"1", "2", "3", "4"}
    if "1" in selected:
        run_exp1()
    if "2" in selected:
        run_exp2()
    if "3" in selected:
        run_exp3()
    if "4" in selected:
        run_exp4()
    dt = time.perf_counter() - t0
    print(f"Elapsed: {dt:.3f}s")


if __name__ == "__main__":
    main()
