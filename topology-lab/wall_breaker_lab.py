#!/usr/bin/env python3
"""
Stage 196: Pushing Past Walls W2, W4, and W5 (Outside Parity-Word Loops)

Tests four sign-sensitive, global algebraic/topological structures across
T_c(x) = (3x + c) / 2^{v_2(3x + c)} for c in {+1, -1, +5}:
  1. Inverse-semigroup basin anisotropy & isoperimetric cuts (c = -1, +5)
  2. Exact multiplicative Cayley-graph zero-sum spectrum C(v) mod p for p | (2^S - 3^T)
  3. Ray-collapsed quotient metric (4y + c fiber collapse) & 3-adic branch balance
  4. Exhaustive all-necklace (T+2)-D orbit-lattice Lambda_c^odd(v) orthant spectrum
"""

from collections import Counter
from itertools import combinations
import math
import time


# ---------------------------------------------------------------------------
# Shared Exact Arithmetic Helpers
# ---------------------------------------------------------------------------

def v2(n: int) -> int:
    """Return 2-adic valuation of nonzero integer n."""
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1


def Tc(x: int, c: int) -> int:
    """Accelerated odd-to-odd Syracuse-type map T_c(x) = (3x + c) / 2^{v2(3x+c)}."""
    y = 3 * x + c
    return y >> v2(y)


def trial_factor_primes(n: int) -> list:
    """Return sorted distinct prime factors of positive integer n."""
    primes = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            primes.append(d)
            while n % d == 0:
                n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        primes.append(n)
    return primes


# ---------------------------------------------------------------------------
# Experiment 1: Inverse-Semigroup Basin Anisotropy & Isoperimetric Cut
# ---------------------------------------------------------------------------

def classify_basins(max_odd: int, c: int, max_steps: int = 2000) -> tuple:
    """
    Classify every odd integer x in [1, max_odd] into its attractor cycle min.
    Returns (basin_dict, cycle_nodes_set, unclassified_count).
    """
    basin = {}
    cycle_nodes = set()
    unclassified = 0

    for x0 in range(1, max_odd + 1, 2):
        if x0 in basin:
            continue
        path = []
        idx_map = {}
        cur = x0
        found_id = None
        for _ in range(max_steps):
            if cur in basin:
                found_id = basin[cur]
                break
            if cur in idx_map:
                cyc = path[idx_map[cur]:]
                found_id = min(cyc)
                cycle_nodes.update(cyc)
                break
            idx_map[cur] = len(path)
            path.append(cur)
            cur = Tc(cur, c)
        if found_id is None:
            unclassified += 1
        else:
            for node in path:
                if node <= max_odd and (node & 1) == 1 and node > 0:
                    basin[node] = found_id
    return basin, cycle_nodes, unclassified


def run_experiment_1() -> None:
    print("=" * 80)
    print("EXPERIMENT 1: Inverse-Semigroup Basin Anisotropy & Isoperimetric Boundary")
    print("=" * 80)
    max_odd = 200001
    odd_vals = list(range(1, max_odd + 1, 2))
    n_tot = len(odd_vals)

    for c in (-1, 5):
        basin, _, unclass = classify_basins(max_odd, c)
        assert unclass == 0, f"unclassified nodes for c={c}: {unclass}"
        assert len(basin) == n_tot

        # Verify exact ray invariance: basin(4x + c) == basin(x)
        ray_checks = 0
        ray_errs = 0
        for x in odd_vals:
            y = 4 * x + c
            if y <= max_odd:
                ray_checks += 1
                if basin[y] != basin[x]:
                    ray_errs += 1
        assert ray_errs == 0

        counts = Counter(basin.values())
        shares = {k: v / float(n_tot) for k, v in counts.items()}
        rand_cut = 1.0 - sum(p * p for p in shares.values())
        top_basins = sorted(counts.items(), key=lambda kv: -kv[1])[:3]
        top_str = ", ".join(f"min={k}:{v}({v/n_tot:.4f})" for k, v in top_basins)
        print(f"\n  c={c:>2} (N={n_tot}, RayChecks={ray_checks}, RayErr={ray_errs}, Top: {top_str})")

        # 1A. Residue anisotropy across moduli m
        # Pick dominant nontrivial basin (largest share with min > 1, or largest overall)
        nontriv = [k for k, _ in top_basins if k > 1]
        target = nontriv[0] if nontriv else top_basins[0][0]
        print(f"    [1A] Multi-modulus spread (max-min share) for nontrivial basin B({target}):")
        spread_parts = []
        for m in (3, 4, 8, 9, 16, 27, 5, 7):
            tot_m = [0] * m
            hit_m = [0] * m
            for x in odd_vals:
                r = x % m
                tot_m[r] += 1
                if basin[x] == target:
                    hit_m[r] += 1
            rates = [hit_m[r] / float(tot_m[r]) for r in range(m) if tot_m[r] > 0]
            spread = max(rates) - min(rates)
            spread_parts.append(f"m={m}:{spread:.4f}")
        print("      " + "  ".join(spread_parts))

        # 1B. Isoperimetric boundary & bit-flip cuts
        adj_diff = 0
        for x in range(1, max_odd - 1, 2):
            if basin[x] != basin[x + 2]:
                adj_diff += 1
        adj_rate = adj_diff / float((max_odd - 1) // 2)

        flip_parts = []
        for b in (1, 2, 4, 8, 12, 16):
            bit = 1 << b
            tot_b = 0
            diff_b = 0
            for x in odd_vals:
                xp = x ^ bit
                if 1 <= xp <= max_odd:
                    tot_b += 1
                    if basin[xp] != basin[x]:
                        diff_b += 1
            flip_parts.append(f"b={b}:{diff_b/tot_b:.4f}")
        print(
            f"    [1B] Cuts vs IID baseline ({rand_cut:.4f}): "
            f"x->x+2={adj_rate:.4f} | " + " ".join(flip_parts)
        )


# ---------------------------------------------------------------------------
# Experiment 2: Exact Cayley-Graph Zero-Sum Spectrum C(v) mod p
# ---------------------------------------------------------------------------

def exact_zero_sum_dp(T: int, S: int, p: int) -> tuple:
    """
    Count exact compositions v_0 + ... + v_{T-1} = S (v_j >= 1), i.e.,
    0 = S_0 < S_1 < ... < S_{T-1} < S, such that
      sum_{j=0}^{T-1} 3^{T-1-j} * 2^{S_j} == 0 (mod p).
    Returns (zero_count, total_compositions).
    """
    init_res = pow(3, T - 1, p)
    dp_prev = {0: [0] * p}
    dp_prev[0][init_res] = 1

    for j in range(1, T):
        coeff = pow(3, T - 1 - j, p)
        s_min_prev = j - 1
        s_max_prev = S - (T - j) - 1
        s_min_cur = j
        s_max_cur = S - (T - j)

        cum = [0] * p
        dp_cur = {}
        # Accumulate previous entries strictly < s_min_cur first
        for u in range(s_min_prev, min(s_min_cur, s_max_prev + 1)):
            arr = dp_prev.get(u)
            if arr is not None:
                for r in range(p):
                    cum[r] += arr[r]

        for s in range(s_min_cur, s_max_cur + 1):
            w = (coeff * pow(2, s, p)) % p
            if w == 0:
                dp_cur[s] = list(cum)
            else:
                dp_cur[s] = cum[-w:] + cum[:-w]
            if s <= s_max_prev and s in dp_prev:
                arr = dp_prev[s]
                for r in range(p):
                    cum[r] += arr[r]
        dp_prev = dp_cur

    total_cnt = 0
    zero_cnt = 0
    for arr in dp_prev.values():
        zero_cnt += arr[0]
        total_cnt += sum(arr)

    expected_total = math.comb(S - 1, T - 1)
    assert total_cnt == expected_total, f"DP total mismatch {total_cnt} != {expected_total}"
    return zero_cnt, total_cnt


def run_experiment_2() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 2: Exact Cayley-Graph Zero-Sum Spectrum C(v) mod p")
    print("=" * 80)
    pairs_2a = [
        (5, 8), (6, 10), (7, 11), (8, 13), (9, 14), (10, 16),
        (11, 17), (12, 19), (12, 20), (13, 21), (14, 22), (14, 23),
    ]
    print("  [2A] Zero-hit counts N0(T,S;p) and algebraic bias ratio p * N0 / C(S-1,T-1):")
    print(f"    {'(T,S)':<8} {'signed M=2^S-3^T':>16} {'p':>5} {'N0':>11} {'TotalComp':>11} {'p*N0/Tot':>10}")
    for T, S in pairs_2a:
        M_signed = (1 << S) - pow(3, T)
        M_abs = abs(M_signed)
        primes = [p for p in trial_factor_primes(M_abs) if p <= 1000]
        for p in primes:
            n0, tot = exact_zero_sum_dp(T, S, p)
            bias = (p * n0) / float(tot)
            tag = " [EXACT ZERO]" if n0 == 0 else ""
            print(f"    ({T:>2},{S:>2})  {M_signed:>16} {p:>5} {n0:>11} {tot:>11} {bias:>10.5f}{tag}")

    print("\n  [2B] Exact All-Composition Minimum Cycle Divisor z_min*(T,S) = |M|/gcd(|M|, C(v)):")
    print(f"    {'(T,S)':<8} {'M=2^S-3^T':>14} {'Comps':>8} {'min_z':>10} {'z=1 hits':>9} {'Sample (z=1 or min_z) C(v)':>28}")
    for T, S in ((5, 8), (6, 10), (7, 11), (8, 13), (9, 14), (9, 15)):
        M_signed = (1 << S) - pow(3, T)
        M_abs = abs(M_signed)
        pow3 = [pow(3, T - 1 - j) for j in range(T)]
        pow2 = [1 << s for s in range(S)]
        min_z = M_abs
        z1_hits = 0
        sample_vec = None
        tot_comps = 0
        for comb in combinations(range(1, S), T - 1):
            S_seq = (0,) + comb
            v_seq = tuple(
                (S_seq[j + 1] - S_seq[j]) if j + 1 < T else (S - S_seq[j])
                for j in range(T)
            )
            if len(set(v_seq)) == 1:
                continue
            tot_comps += 1
            c_val = 0
            for j in range(T):
                c_val += pow3[j] * pow2[S_seq[j]]
            z_val = M_abs // math.gcd(M_abs, c_val)
            if z_val == 1:
                z1_hits += 1
                if sample_vec is None:
                    sample_vec = (c_val, v_seq)
            if z_val < min_z or sample_vec is None:
                min_z = z_val
                sample_vec = (c_val, v_seq)
        print(
            f"    ({T:>2},{S:>2})  {M_signed:>14} {tot_comps:>8} {min_z:>10} "
            f"{z1_hits:>9}   C={sample_vec[0]} v={sample_vec[1]}"
        )


# ---------------------------------------------------------------------------
# Experiment 3: Ray-Collapsed Quotient Metric & 3-Adic Branch Balance
# ---------------------------------------------------------------------------

def pi_c(x: int, c: int) -> int:
    """Canonical Ray-Core projection collapsing inverse-branch steps 4y + c -> y."""
    abs_c = abs(c)
    while x > abs_c and ((x - c) & 3) == 0:
        y = (x - c) >> 2
        if y >= 1 and (y & 1) == 1:
            x = y
        else:
            break
    return x


def run_experiment_3() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 3: Ray-Collapsed Quotient Metric (4y+c Collapse) & 3-Adic Balance")
    print("=" * 80)

    # Verify T_c(pi_c(x)) == T_c(x) identically across odd x in [1, 20001]
    for c in (1, -1, 5):
        errs = 0
        for x in range(1, 20002, 2):
            if Tc(pi_c(x, c), c) != Tc(x, c):
                errs += 1
        assert errs == 0, f"Ray collapse failed for c={c}"
    print("  [3A] Verified T_c(pi_c(x)) == T_c(x) for all odd x in [1, 20001], c in {+1,-1,+5}: 0 errors")

    max_odd = 50001
    print(
        f"\n  [3B] Standard Syracuse vs Ray-Collapsed Orbit Cost (odd x in [1, {max_odd}]):"
    )
    print(
        f"    {'c':>3} {'Cycles':>7} {'CoreFrac':>9} {'Mean_Dsyr':>10} {'Mean_Dray':>10} "
        f"{'Max_Dsyr':>9} {'Max_Dray':>9} {'Ratio(Ray/Syr)':>15} {'CoreMod3(0,1,2)':>24}"
    )

    for c in (1, -1, 5):
        basin, cycle_nodes, unclass = classify_basins(max_odd, c)
        assert unclass == 0
        n_cycles = len(set(basin.values()))

        # Memoized Syracuse stopping time to cycle_nodes
        memo_syr = {z: 0 for z in cycle_nodes}
        for x0 in range(1, max_odd + 1, 2):
            if x0 in memo_syr:
                continue
            path = []
            cur = x0
            while cur not in memo_syr:
                path.append(cur)
                cur = Tc(cur, c)
            d = memo_syr[cur]
            for node in reversed(path):
                d += 1
                memo_syr[node] = d

        # Memoized Ray-Collapsed stopping time to cycle_nodes
        memo_ray = {z: 0 for z in cycle_nodes}
        for x0 in range(1, max_odd + 1, 2):
            core0 = pi_c(x0, c)
            if core0 in memo_ray:
                memo_ray[x0] = memo_ray[core0]
                continue
            path = []
            path_set = set()
            cur = core0
            d = 0
            while cur not in memo_ray:
                if cur in path_set:
                    raise RuntimeError(f"Unclassified ray cycle at c={c}, cur={cur}")
                path.append(cur)
                path_set.add(cur)
                nxt_raw = Tc(cur, c)
                if nxt_raw in cycle_nodes:
                    cur = nxt_raw
                    break
                nxt_c = pi_c(nxt_raw, c)
                if nxt_c == cur:
                    cur = nxt_raw
                else:
                    cur = nxt_c
            d = memo_ray[cur]
            for node in reversed(path):
                d += 1
                memo_ray[node] = d
            memo_ray[x0] = memo_ray[core0]

        sum_syr = 0
        sum_ray = 0
        max_syr = 0
        max_ray = 0
        core_cnt = 0
        mod3_core = [0, 0, 0]
        tot_n = 0

        for x in range(1, max_odd + 1, 2):
            tot_n += 1
            ds = memo_syr[x]
            dr = memo_ray[x]
            sum_syr += ds
            sum_ray += dr
            if ds > max_syr:
                max_syr = ds
            if dr > max_ray:
                max_ray = dr
            if pi_c(x, c) == x:
                core_cnt += 1
                mod3_core[x % 3] += 1

        m_syr = sum_syr / float(tot_n)
        m_ray = sum_ray / float(tot_n)
        mod3_str = "/".join(f"{mod3_core[r]/core_cnt:.3f}" for r in range(3))
        print(
            f"    {c:>3} {n_cycles:>7} {core_cnt/tot_n:>9.4f} {m_syr:>10.3f} "
            f"{m_ray:>10.3f} {max_syr:>9} {max_ray:>9} {m_ray/m_syr:>15.4f}   {mod3_str}"
        )


# ---------------------------------------------------------------------------
# Experiment 4: Exhaustive All-Necklace (T+2)-D Orbit-Lattice Orthant Spectrum
# ---------------------------------------------------------------------------

def dot_int(u: list, w: list) -> int:
    s = 0
    for a, b in zip(u, w):
        s += a * b
    return s


def round_div_signed(num: int, den: int) -> int:
    if num >= 0:
        return (2 * num + den) // (2 * den)
    return -((2 * (-num) + den) // (2 * den))


def gauss_lagrange_reduce(g1: list, g2: list) -> tuple:
    u = list(g1)
    w = list(g2)
    nu = dot_int(u, u)
    nw = dot_int(w, w)
    if nw < nu:
        u, w = w, u
        nu, nw = nw, nu
    while True:
        dot = dot_int(u, w)
        q = round_div_signed(dot, nu)
        if q == 0:
            break
        w = [w[i] - q * u[i] for i in range(len(u))]
        nw = dot_int(w, w)
        if nw < nu:
            u, w = w, u
            nu, nw = nw, nu
    dot = dot_int(u, w)
    return u, w, nu, nw, dot


def reduce_necklace_lattice(v_seq: tuple, c: int) -> dict:
    """
    Build & Gauss-Lagrange reduce Lambda_c^odd(v) in Z^{T+2}.
    Returns reduced norms, Minkowski anomaly mu, |z(u1)|, and orthant tag.
    """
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

    for j, vj in enumerate(v_seq):
        assert (g2[j] & 1) == 1
        assert 3 * g1[j] - (g1[j + 1] << vj) + c * g1[T + 1] == 0
        assert 3 * g2[j] - (g2[j + 1] << vj) + c * g2[T + 1] == 0
    assert (g2[T] & 1) == 1

    u, w, nu, nw, dot = gauss_lagrange_reduce(g1, g2)
    assert nu <= nw and 2 * abs(dot) <= nu

    gram_det = nu * nw - dot * dot
    assert gram_det > 0
    mu = math.exp(0.5 * math.log(nu) - 0.25 * math.log(gram_det))

    z_u1 = abs(u[T + 1])
    if u[T + 1] == 0:
        orth = "homog"
    else:
        u_or = [-val for val in u] if u[T + 1] < 0 else u
        if all(val > 0 for val in u_or):
            orth = "pos"
        elif all(val < 0 for val in u_or[:-1]):
            orth = "neg"
        else:
            orth = "mixed"
    return {"nu": nu, "nw": nw, "mu": mu, "z_u1": z_u1, "orth": orth}


def canonical_necklaces(T: int, S: int) -> list:
    """Return sorted list of unique non-constant cyclic necklaces of (T, S)."""
    seen = set()
    for comb in combinations(range(1, S), T - 1):
        S_seq = (0,) + comb
        v_seq = tuple(
            (S_seq[j + 1] - S_seq[j]) if j + 1 < T else (S - S_seq[j])
            for j in range(T)
        )
        if len(set(v_seq)) == 1:
            continue
        canon = min(v_seq[k:] + v_seq[:k] for k in range(T))
        seen.add(canon)
    return sorted(seen)


def run_experiment_4() -> None:
    print("\n" + "=" * 80)
    print("EXPERIMENT 4: Exhaustive All-Necklace (T+2)-D Lattice Orthant Spectrum")
    print("=" * 80)
    print(
        f"  {'(T,S)':<7} {'2^S-3^T':>10} {'Neckl':>6} {'IsoErr':>6} "
        f"{'Pos(+1)':>8} {'Pos(-1)':>8} {'Mixed':>6} {'Homog':>6} "
        f"{'min|z|(+1)':>10} {'min|z|(-1)':>10} {'min_mu':>8}"
    )
    for T, S in ((5, 8), (6, 10), (7, 11), (8, 13), (9, 14), (10, 16)):
        necklaces = canonical_necklaces(T, S)
        iso_err = 0
        pos_p1 = 0
        pos_m1 = 0
        mixed = 0
        homog = 0
        min_z_p1 = None
        min_z_m1 = None
        min_mu = 1e9

        for v_seq in necklaces:
            rp = reduce_necklace_lattice(v_seq, 1)
            rm = reduce_necklace_lattice(v_seq, -1)
            if rp["nu"] != rm["nu"] or rp["nw"] != rm["nw"] or rp["z_u1"] != rm["z_u1"]:
                iso_err += 1
            if rp["mu"] < min_mu:
                min_mu = rp["mu"]
            if rp["orth"] == "homog":
                homog += 1
            elif rp["orth"] == "pos":
                pos_p1 += 1
                if min_z_p1 is None or rp["z_u1"] < min_z_p1:
                    min_z_p1 = rp["z_u1"]
                assert rm["orth"] == "neg"
            elif rp["orth"] == "neg":
                pos_m1 += 1
                if min_z_m1 is None or rm["z_u1"] < min_z_m1:
                    min_z_m1 = rm["z_u1"]
                assert rm["orth"] == "pos"
            else:
                mixed += 1
                assert rm["orth"] == "mixed"

        assert iso_err == 0
        M_signed = (1 << S) - pow(3, T)
        s_p1 = str(min_z_p1) if min_z_p1 is not None else "-"
        s_m1 = str(min_z_m1) if min_z_m1 is not None else "-"
        print(
            f"  ({T:>2},{S:>2})  {M_signed:>10} {len(necklaces):>6} {iso_err:>6} "
            f"{pos_p1:>8} {pos_m1:>8} {mixed:>6} {homog:>6} "
            f"{s_p1:>10} {s_m1:>10} {min_mu:>8.5f}"
        )


def main() -> None:
    t0 = time.time()
    run_experiment_1()
    run_experiment_2()
    run_experiment_3()
    run_experiment_4()
    dt = time.time() - t0
    print("\n" + "=" * 80)
    print(f"ALL 4 EXPERIMENTS COMPLETED IN {dt:.3f}s WITH ZERO INVARIANT ERRORS")
    print("=" * 80)


if __name__ == "__main__":
    main()
