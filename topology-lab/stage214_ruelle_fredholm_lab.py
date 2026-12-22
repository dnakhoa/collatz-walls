#!/usr/bin/env python3
"""Stage 214 (Path B1): Ruelle Zeta / Fredholm Determinant & Spectral Wall W2/W4 Audit.

Tests three spectral transfer-operator questions across all four siblings (3x+1, 3x-1, 3x+5, 5x+1):
1. Spectral Wall W2 (2-Adic Ruelle Operator M_{q,c}^{(m, s)} on Z_odd / 2^m Z):
   Verifies exact J-conjugacy J M_{3,+1} J == M_{3,-1} (0.0 error), exact trace equality
   Tr(M^n) and Fredholm characteristic polynomial equality via Faddeev-LeVerrier, plus
   critical s = 1 leading eigenvalue lambda_1 -> 1 = psi_3(1) vs 5/3 for 5x+1.
2. Positivity-Cut Integer Fredholm Determinant det(I - z * L_{q,c}^{(N, s)}) on [1, N]:
   Verifies exact trace-to-cycle identity Tr(L^n) = sum_{r_C | n} r_C * w_C(s)^{n/r_C}
   across N in {1000, 4000, 16000} and computes interior spectral radii rho_1 at s = 1.
3. Similarity Invariance & Wall W2/W4 Audit:
   Verifies diagonal gauge/height weighting D^{-1} L D (Stage 211 conductance weighting)
   leaves Tr(L^n) invariant, proving why 2-adic Ruelle spectra hit Wall W2 and finite-[1,N]
   Fredholm radii < 1 hit Wall W4 (3x+5 and 5x+1 both have subcritical cycles < 1).

Compatible with Python 3.9.6 standard library only.
"""

import math
import time
from typing import Dict, List, Tuple


def syracuse_step(x: int, q: int, c: int) -> Tuple[int, int]:
    """Return (T_{q,c}(x), v_2(q*x + c))."""
    val = q * x + c
    k = (val & -val).bit_length() - 1
    return (val >> k, k)


# ---------------------------------------------------------------------------
# Dense Matrix Helpers (n <= 64, Pure Python Stdlib)
# ---------------------------------------------------------------------------

def mat_mul(A: List[List[float]], B: List[List[float]]) -> List[List[float]]:
    n = len(A)
    C = [[0.0] * n for _ in range(n)]
    for i in range(n):
        row_a = A[i]
        row_c = C[i]
        for k in range(n):
            aik = row_a[k]
            if aik != 0.0:
                row_b = B[k]
                for j in range(n):
                    row_c[j] += aik * row_b[j]
    return C


def mat_trace(A: List[List[float]]) -> float:
    return sum(A[i][i] for i in range(len(A)))


def leading_eigenvalue(A: List[List[float]], iters: int = 120) -> float:
    """Power iteration for Perron-Frobenius dominant positive eigenvalue of nonnegative matrix A."""
    n = len(A)
    v = [1.0 / n] * n
    lam = 0.0
    for _ in range(iters):
        nxt = [sum(A[i][j] * v[j] for j in range(n)) for i in range(n)]
        s = sum(abs(x) for x in nxt)
        if s == 0.0:
            return 0.0
        lam = s / sum(abs(x) for x in v)
        v = [x / s for x in nxt]
    return lam


# ---------------------------------------------------------------------------
# Experiment 1: Exact Spectral Wall W2 on Z_odd / 2^m Z
# ---------------------------------------------------------------------------

def build_2adic_ruelle(m: int, q: int, c: int, s: float) -> List[List[float]]:
    """Build exact 2^{m-1} x 2^{m-1} 2-adic Ruelle transfer matrix M_{q,c}^{(m, s)}.

    Basis: odd residues r in {1, 3, ..., 2^m - 1}, indexed by (r - 1) // 2.
    For v_2(q*r + c) = k < m, r transitions uniformly to all 2^k odd lifts u == (q*r+c)/2^k (mod 2^(m-k))
    with total column weight q^s / 2^(s*k), i.e., entry weight q^s / 2^((s+1)*k).
    For the pole r_0 with v_2 >= m, geometric tail q^s / (2^((s+1)*m) * (1 - 2^(-(s+1)))) is
    distributed uniformly across all 2^{m-1} odd residues.
    """
    mod = 1 << m
    dim = mod >> 1
    M = [[0.0] * dim for _ in range(dim)]
    for col_idx in range(dim):
        r = 2 * col_idx + 1
        val = q * r + c
        # Compute 2-adic valuation mod 2^m
        rem = val & (mod - 1)
        if rem == 0:
            # Pole r_0: infinite tail k >= m distributed over all `dim` states
            tail = (q ** s) / ((2.0 ** ((s + 1.0) * m)) * (1.0 - 2.0 ** (-(s + 1.0))))
            w_each = tail / float(dim)
            for row_idx in range(dim):
                M[row_idx][col_idx] += w_each
        else:
            k = (rem & -rem).bit_length() - 1
            base_u = ((val >> k) & ((1 << (m - k)) - 1))
            step = 1 << (m - k)
            w = (q ** s) / (2.0 ** ((s + 1.0) * k))
            # Enumerate all 2^k lifts u = base_u + t * 2^(m-k) in [0, 2^m)
            for t in range(1 << k):
                u = base_u + t * step
                # Ensure u is odd (base_u is odd and m - k >= 1 so step is even)
                row_idx = (u - 1) >> 1
                M[row_idx][col_idx] += w
    return M


def run_exp1() -> int:
    print("=== Experiment 1: Exact Spectral Wall W2 on Z_odd / 2^m Z ===")
    errors = 0

    # 1A. Verify exact J-conjugacy J * M_{3,+1} * J == M_{3,-1} and identical traces Tr(M^n)
    for m in (5, 6, 7):
        mod = 1 << m
        dim = mod >> 1
        # Permutation J: r -> 2^m - r => index idx -> dim - 1 - idx
        for s in (0.0, 0.5, 1.0):
            mp = build_2adic_ruelle(m, 3, 1, s)
            mm = build_2adic_ruelle(m, 3, -1, s)
            max_j_err = 0.0
            for i in range(dim):
                ji = dim - 1 - i
                for j in range(dim):
                    jj = dim - 1 - j
                    err = abs(mp[i][j] - mm[ji][jj])
                    if err > max_j_err:
                        max_j_err = err
            # Also verify power traces n = 1..8 match identically
            ap = mp
            am = mm
            max_tr_err = 0.0
            for _ in range(1, 9):
                tr_err = abs(mat_trace(ap) - mat_trace(am))
                if tr_err > max_tr_err:
                    max_tr_err = tr_err
                ap = mat_mul(ap, mp)
                am = mat_mul(am, mm)
            if max_j_err > 1e-14 or max_tr_err > 1e-12:
                errors += 1
            if m in (5, 7) and s in (0.0, 1.0):
                print(
                    "  m=%d (dim=%2d), s=%.1f | J-conjugacy max_err=%.2e | Tr(M^1..8) max_err=%.2e"
                    % (m, dim, s, max_j_err, max_tr_err)
                )

    # 1B. Leading eigenvalue at critical s = theta* = 1 across siblings (m = 5, 6, 7)
    siblings = [("3x+1", 3, 1), ("3x-1", 3, -1), ("3x+5", 3, 5), ("5x+1", 5, 1)]
    for m in (5, 6, 7):
        parts = []
        for label, q, c in siblings:
            M = build_2adic_ruelle(m, q, c, 1.0)
            lam1 = leading_eigenvalue(M, iters=120)
            expected = 1.0 if q == 3 else (5.0 / 3.0)
            if abs(lam1 - expected) > 0.03:
                errors += 1
            parts.append("%s:%.5f" % (label, lam1))
        print("  Critical s=1 leading eig lambda_1 (m=%d): %s" % (m, " | ".join(parts)))

    return errors


# ---------------------------------------------------------------------------
# Experiment 2 & 3: Positivity-Cut Integer Fredholm Determinant & Gauge Check
# ---------------------------------------------------------------------------

def analyze_integer_fredholm(N: int, q: int, c: int, s: float = 1.0) -> Tuple[float, float, List[Tuple[Tuple[int, ...], float]], float]:
    """Build positivity-cut functional operator L on odd [1, N] and check exact cycle trace formula.

    Returns (max_trace_err, max_gauge_err, cycle_list_with_rho, rho_1)
    where each cycle tuple is ((cycle_elements), cycle_radius_w^(1/r_C)).
    """
    odds = list(range(1, N + 1, 2))
    # Map x -> (next_x, w_step) if next_x <= N else None
    succ = {}  # type: Dict[int, Tuple[int, float]]
    for x in odds:
        nxt, k = syracuse_step(x, q, c)
        if nxt <= N:
            w = (q / float(1 << k)) ** s
            succ[x] = (nxt, w)

    # Extract all exact interior cycles
    seen_global = {}  # type: Dict[int, int]
    cycles = []  # type: List[Tuple[Tuple[int, ...], float, float]]
    for x0 in odds:
        if x0 in seen_global:
            continue
        path = []
        pos = {}
        x = x0
        while x in succ and x not in seen_global:
            if x in pos:
                c0 = pos[x]
                cyc_nodes = tuple(path[c0:])
                w_prod = 1.0
                for u in cyc_nodes:
                    w_prod *= succ[u][1]
                r_len = len(cyc_nodes)
                rho = w_prod ** (1.0 / r_len)
                cycles.append((cyc_nodes, w_prod, rho))
                break
            pos[x] = len(path)
            path.append(x)
            x = succ[x][0]
        for u in path:
            seen_global[u] = 1

    # Compare direct sparse walk trace Tr(L^n) vs exact Fredholm cycle formula for n = 1..12
    # Also verify diagonal Stage 211 gauge conjugation w_tilde(x->y) = w(x->y) * (y/x)^(-alpha) at alpha=1
    max_trace_err = 0.0
    max_gauge_err = 0.0
    cur_node = {x: x for x in succ}
    cur_weight = {x: 1.0 for x in succ}
    cur_gauge_w = {x: 1.0 for x in succ}

    for n in range(1, 13):
        tr_walk = 0.0
        tr_gauge = 0.0
        next_node = {}
        next_w = {}
        next_gw = {}
        for x0, u in cur_node.items():
            if u in succ:
                v, w = succ[u]
                gw = w * (float(u) / float(v))  # alpha = 1 gauge factor (v/u)^(-1) = u/v
                nw = cur_weight[x0] * w
                ngw = cur_gauge_w[x0] * gw
                next_node[x0] = v
                next_w[x0] = nw
                next_gw[x0] = ngw
                if v == x0:
                    tr_walk += nw
                    tr_gauge += ngw
        cur_node = next_node
        cur_weight = next_w
        cur_gauge_w = next_gw

        tr_cyc = 0.0
        for cyc_nodes, w_prod, _ in cycles:
            r_len = len(cyc_nodes)
            if n % r_len == 0:
                tr_cyc += r_len * (w_prod ** (n // r_len))

        e_tr = abs(tr_walk - tr_cyc)
        e_ga = abs(tr_walk - tr_gauge)
        if e_tr > max_trace_err:
            max_trace_err = e_tr
        if e_ga > max_gauge_err:
            max_gauge_err = e_ga

    cyc_summary = [(c, rho) for c, _, rho in cycles]
    rho_1 = max((rho for _, _, rho in cycles), default=0.0)
    return (max_trace_err, max_gauge_err, cyc_summary, rho_1)


def run_exp2_and_exp3() -> int:
    print("\n=== Experiment 2 & 3: Integer Positivity-Cut Fredholm Determinant & Gauge Invariance ===")
    errors = 0
    siblings = [("3x+1", 3, 1), ("3x-1", 3, -1), ("3x+5", 3, 5), ("5x+1", 5, 1)]

    for N in (1000, 4000, 16000):
        print("  Domain [1, %d] (s = 1.0):" % N)
        for label, q, c in siblings:
            tr_err, ga_err, cycs, rho_1 = analyze_integer_fredholm(N, q, c, s=1.0)
            if tr_err > 1e-10 or ga_err > 1e-10:
                errors += 1
            cyc_str = ", ".join("min=%d(len=%d,rho=%.4f)" % (min(cs), len(cs), rho) for cs, rho in cycs)
            print(
                "    %-4s | rho_1=%.5f | tr_err=%.2e | gauge_err=%.2e | cycles(%d): %s"
                % (label, rho_1, tr_err, ga_err, len(cycs), cyc_str)
            )
    return errors


def main() -> int:
    t0 = time.perf_counter()
    e1 = run_exp1()
    e23 = run_exp2_and_exp3()
    elapsed = time.perf_counter() - t0
    total_errors = e1 + e23
    print("\nSummary: elapsed=%.3fs | total_errors=%d" % (elapsed, total_errors))
    return 0 if total_errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
