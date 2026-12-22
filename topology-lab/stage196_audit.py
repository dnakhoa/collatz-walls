#!/usr/bin/env python3
"""
Stage 197: Independent Self-Audit of Stage 196 Claims & Hardened Route-4 Filter.

Checks three specific failure modes against wall_breaker_lab.py:
  1. Exp 1 finite-sample chi^2 / df test on m in {3, 4, 8, 9, 16, 27}
  2. Exp 2 cyclic-shift invariance & Poisson emptiness P(N0 = 0) = exp(-#necklaces/p)
  3. Exp 4 all-rotation (non-lex-min) Pos(+1) vs Pos(-1) & non-dropping filter
"""

from itertools import combinations
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wall_breaker_lab as wb


def reduce_full(v_seq: tuple, c: int) -> dict:
    """Build and Gauss-Lagrange reduce Lambda_c^odd(v), returning oriented u1."""
    T = len(v_seq)
    S_prefix = [0]
    for vj in v_seq:
        S_prefix.append(S_prefix[-1] + vj)
    S_T = S_prefix[-1]

    b1 = [pow(3, j) << (S_T - S_prefix[j]) for j in range(T + 1)]
    b1.append(0)
    g1 = [2 * val for val in b1]

    W_T = 0
    for j in range(1, T + 1):
        W_T += pow(3, T - j) << S_prefix[j - 1]
    mod_2S = 1 << S_T
    inv_3T = pow(pow(3, T, mod_2S), -1, mod_2S)
    x0 = ((-c * W_T) * inv_3T) % mod_2S
    if x0 == 0:
        x0 = mod_2S

    g2 = [x0]
    cur = x0
    for vj in v_seq:
        cur = (3 * cur + c) >> vj
        g2.append(cur)
    if (g2[T] & 1) == 0:
        g2 = [g2[i] + b1[i] for i in range(T + 1)]
    g2.append(1)

    u, _, nu, nw, dot = wb.gauss_lagrange_reduce(g1, g2)
    assert nu <= nw and 2 * abs(dot) <= nu

    if u[T + 1] == 0:
        return {"orth": "homog", "z": 0, "u": u}
    u_or = [-val for val in u] if u[T + 1] < 0 else u
    if all(val > 0 for val in u_or):
        orth = "pos"
    elif all(val < 0 for val in u_or[:-1]):
        orth = "neg"
    else:
        orth = "mixed"
    return {"orth": orth, "z": u_or[T + 1], "u": u_or}


def audit_1() -> None:
    print("=" * 78)
    print("AUDIT 1: Exp 1 Chi-Square / df Noise Check on N = 100,001 Odd Ints")
    print("=" * 78)
    odd_vals = list(range(1, 200002, 2))
    n_tot = len(odd_vals)

    for c, target in ((-1, 17), (5, 19)):
        basin, _, unclass = wb.classify_basins(200001, c)
        assert unclass == 0
        p_glob = sum(1 for x in odd_vals if basin[x] == target) / float(n_tot)
        print(f"  c={c:>2}, target=B({target}) (glob={p_glob:.4f}):")
        for m in (3, 4, 8, 9, 16, 27):
            tot = [0] * m
            hit = [0] * m
            for x in odd_vals:
                r = x % m
                tot[r] += 1
                if basin[x] == target:
                    hit[r] += 1
            active = [r for r in range(m) if tot[r] > 0]
            rates = [hit[r] / float(tot[r]) for r in active]
            chi2 = sum(
                (hit[r] - tot[r] * p_glob) ** 2 / (tot[r] * p_glob * (1.0 - p_glob))
                for r in active
            )
            df = len(active) - 1
            ratio = chi2 / float(df)
            assert ratio < 1.25, f"unexpectedly non-noise chi2/df={ratio}"
            print(
                f"    m={m:>2} (df={df:>2}): spread={max(rates) - min(rates):.4f}, "
                f"chi2={chi2:6.2f}, chi2/df={ratio:.2f}"
            )


def audit_2() -> None:
    print("\n" + "=" * 78)
    print("AUDIT 2: Exp 2 Necklace-Period Cyclic Invariance & Poisson Emptiness")
    print("=" * 78)
    for T, S, p in ((5, 8, 13), (8, 13, 233), (7, 11, 139)):
        necklaces = wb.canonical_necklaces(T, S)
        # Check how many distinct necklaces hit C(v) == 0 (mod p)
        pow3 = [pow(3, T - 1 - j, p) for j in range(T)]
        neck_hits = 0
        comp_hits = 0
        for v_seq in necklaces:
            # Verify cyclic shifts share 0 mod p property when p | (2^S - 3^T)
            shift_zeros = 0
            orbit_len = len(set(v_seq[k:] + v_seq[:k] for k in range(T)))
            for k in range(T):
                rot = v_seq[k:] + v_seq[:k]
                s_cur = 0
                c_mod = 0
                for j in range(T):
                    c_mod = (c_mod + pow3[j] * pow(2, s_cur, p)) % p
                    s_cur += rot[j]
                if c_mod == 0:
                    shift_zeros += 1
            assert shift_zeros in (0, T), f"shift broke zero invariance: {shift_zeros}"
            if shift_zeros == T:
                neck_hits += 1
                comp_hits += orbit_len
        n_neck = len(necklaces)
        lam = n_neck / float(p)
        p_empty = math.exp(-lam)
        print(
            f"  ({T},{S}) mod {p:>3}: necklaces={n_neck:>2}, neck_hits={neck_hits}, "
            f"comp_hits={comp_hits:>3}, lambda=N_neck/p={lam:.4f}, exp(-lambda)={p_empty:.4f}"
        )


def audit_3() -> None:
    print("\n" + "=" * 78)
    print("AUDIT 3: Exp 4 All-Rotation Comparison & Non-Dropping x_j >= x_0 Filter")
    print("=" * 78)
    print(
        f"  {'(T,S)':<7} {'Comps':>6} {'Pos(+1)':>8} {'min|z|(+1)':>11} {'z=1(+1)':>8} "
        f"{'NonDrop(+1)':>12} | {'Pos(-1)':>8} {'min|z|(-1)':>11} {'z=1(-1)':>8} {'NonDrop(-1)':>12}"
    )
    for T, S in ((5, 8), (6, 10), (7, 11), (8, 13)):
        comps = 0
        pos_p1 = pos_m1 = 0
        z1_p1 = z1_m1 = 0
        nd_p1 = nd_m1 = 0
        minz_p1 = minz_m1 = None

        for comb in combinations(range(1, S), T - 1):
            S_seq = (0,) + comb
            v_seq = tuple(
                (S_seq[j + 1] - S_seq[j]) if j + 1 < T else (S - S_seq[j])
                for j in range(T)
            )
            comps += 1
            rp = reduce_full(v_seq, 1)
            if rp["orth"] == "pos":
                pos_p1 += 1
                if minz_p1 is None or rp["z"] < minz_p1:
                    minz_p1 = rp["z"]
                if rp["z"] == 1:
                    z1_p1 += 1
                    xs = rp["u"][:-1]
                    if all(xs[j] >= xs[0] for j in range(1, T + 1)):
                        nd_p1 += 1
            elif rp["orth"] == "neg":
                pos_m1 += 1
                if minz_m1 is None or rp["z"] < minz_m1:
                    minz_m1 = rp["z"]
                if rp["z"] == 1:
                    z1_m1 += 1
                    xs = [-val for val in rp["u"][:-1]]
                    if all(xs[j] >= xs[0] for j in range(1, T + 1)):
                        nd_m1 += 1

        # Also verify negative-direction parity check on (8, 13): min_z(+1) must be 1
        if (T, S) == (8, 13):
            assert minz_p1 == 1 and z1_p1 > 0
        print(
            f"  ({T},{S})  {comps:>6} {pos_p1:>8} {str(minz_p1):>11} {z1_p1:>8} {nd_p1:>12} | "
            f"{pos_m1:>8} {str(minz_m1):>11} {z1_m1:>8} {nd_m1:>12}"
        )


def main() -> None:
    t0 = time.time()
    audit_1()
    audit_2()
    audit_3()
    print(f"\nSELF-AUDIT COMPLETED IN {time.time() - t0:.3f}s")


if __name__ == "__main__":
    main()
