#!/usr/bin/env python3
"""
beast_b_frontier_lab.py — Deep Probe of Beast B (Divergent Orbits)
====================================================================

Attacks Beast B (proving no positive integer diverges to infinity) across four
distinct mathematical fronts:

  Exp 1 : High-k Self-Certified Krasikov-Lagarias Hierarchy (k = 2..7,
          up to 1,458 states), Aitken Scaling, & 5-mod-9 Dead-End Flow
  Exp 2 : Exact Carry-Cascade Survival on S_B cap [0, 2^B) & Empirical
          Maximal Glide Ratio vs. Critical Constant gamma_crit = 19.9825
  Exp 3 : Negative-Cycle Universal Obstruction Against All Finite-Modulus
          Lyapunov Proofs (Lifting + Exact Karp Max-Plus Cycle Mean on G_{2^H})
  Exp 4 : Exact Cramer-Legendre Martingale Duality min phi(theta*) ==
          2^{-(1 - H_2(log_3 2))} & Empirical Doob Excursion Tails

Usage:
  python3 topology-lab/beast_b_frontier_lab.py          # run all experiments
  python3 topology-lab/beast_b_frontier_lab.py 1 3      # run specific experiments

Python 3.9.6+ compatible, standard library only.
"""

from __future__ import annotations

import math
import sys
import time
from typing import Dict, List, Optional, Set, Tuple


# ---------------------------------------------------------------------------
# Shared Helpers
# ---------------------------------------------------------------------------

def h2(x: float) -> float:
    """Binary entropy H_2(x) in bits."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)


def build_supercritical_r2_set(B: int) -> Set[int]:
    """
    Build the exact set of 2-adic representatives r_2(p) mod 2^B in [0, 2^B)
    for all surviving super-critical cylinders p in S_B (3^{a_t} > 2^t for 1 <= t <= B).
    """
    states: List[Tuple[int, int]] = [(1, 1)]  # (a_1, N_1)
    for t in range(2, B + 1):
        pow2_t = 1 << t
        nxt: List[Tuple[int, int]] = []
        for a, N in states:
            if pow(3, a) > pow2_t:
                nxt.append((a, N))
            nxt.append((a + 1, 3 * N + (1 << (t - 1))))
        states = nxt

    mod2 = 1 << B
    r2_set: Set[int] = set()
    # Precompute 3^{-a} mod 2^B for appearing a in [1..B]
    inv3_map: Dict[int, int] = {}
    for a, N in states:
        inv3 = inv3_map.get(a)
        if inv3 is None:
            inv3 = pow(pow(3, a, mod2), -1, mod2)
            inv3_map[a] = inv3
        r2_set.add((-N * inv3) % mod2)
    return r2_set


def trace_accel_orbit(y0: int, steps: int) -> Tuple[List[int], List[int]]:
    """Trace `steps` accelerated Collatz steps from arbitrary integer y0."""
    ys = [y0]
    ps: List[int] = []
    cur = y0
    for _ in range(steps):
        bit = cur & 1
        ps.append(bit)
        cur = (3 * cur + 1) >> 1 if bit else (cur >> 1)
        ys.append(cur)
    return ys, ps


# ---------------------------------------------------------------------------
# Experiment 1: High-k Krasikov-Lagarias Scaling (k = 2..7)
# ---------------------------------------------------------------------------

class FastKLAutomaton:
    """Warm-started Howard policy iteration on S_k = (Z/3^k Z)*."""

    def __init__(self, k: int) -> None:
        self.k = k
        self.mod3 = pow(3, k)
        self.mod3_prev = pow(3, k - 1)
        self.states = [s for s in range(1, self.mod3) if s % 3 != 0]
        self.n = len(self.states)
        self.idx = {s: i for i, s in enumerate(self.states)}

        self.b0_tgt: List[int] = []
        self.b1_lifts: List[Optional[Tuple[int, int, int]]] = []
        self.is_dead_feeder = [s % 9 == 5 for s in self.states]

        for s in self.states:
            self.b0_tgt.append(self.idx[(2 * s) % self.mod3])
            if s % 3 == 2 and s % 9 != 5:
                u = ((2 * s - 1) // 3) % self.mod3_prev
                t0 = self.idx[u]
                t1 = self.idx[u + self.mod3_prev]
                t2 = self.idx[u + 2 * self.mod3_prev]
                self.b1_lifts.append((t0, t1, t2))
            else:
                self.b1_lifts.append(None)

    def howard_rho(
        self,
        alpha: float,
        init_policy: Optional[List[int]] = None,
        init_w: Optional[List[float]] = None,
    ) -> Tuple[float, List[float], List[int], int]:
        """Warm-started Howard policy iteration for min_pi rho(A_pi(alpha))."""
        w_b0 = 2.0 ** (-alpha)
        w_b1 = 1.5 ** alpha
        n = self.n
        b0 = self.b0_tgt
        b1 = self.b1_lifts

        policy = list(init_policy) if init_policy is not None else [0] * n
        w = list(init_w) if init_w is not None else [1.0] * n
        rho = 1.0

        for p_iter in range(1, 25):
            cur_w = w
            for _ in range(250):
                nw = [0.0] * n
                for i in range(n):
                    val = w_b0 * cur_w[b0[i]]
                    lifts = b1[i]
                    if lifts is not None:
                        val += w_b1 * cur_w[lifts[policy[i]]]
                    nw[i] = val
                s = sum(nw) / n
                mn_r = 1e30
                mx_r = 0.0
                for i in range(n):
                    r = nw[i] / cur_w[i]
                    if r < mn_r:
                        mn_r = r
                    if r > mx_r:
                        mx_r = r
                spread = (mx_r - mn_r) / max(1e-12, mx_r)
                nxt_w = [0.75 * (nw[i] / s) + 0.25 * cur_w[i] for i in range(n)]
                norm_c = sum(nxt_w) / n
                cur_w = [x / norm_c for x in nxt_w]
                if spread < 1e-9:
                    rho = 0.5 * (mx_r + mn_r)
                    break
            else:
                mn_r = 1e30
                for i in range(n):
                    val = w_b0 * cur_w[b0[i]]
                    lifts = b1[i]
                    if lifts is not None:
                        val += w_b1 * cur_w[lifts[policy[i]]]
                    r = val / cur_w[i]
                    if r < mn_r:
                        mn_r = r
                rho = mn_r

            new_policy = policy[:]
            for i in range(n):
                lifts = b1[i]
                if lifts is not None:
                    w0, w1, w2 = cur_w[lifts[0]], cur_w[lifts[1]], cur_w[lifts[2]]
                    if w0 <= w1 and w0 <= w2:
                        new_policy[i] = 0
                    elif w1 <= w2:
                        new_policy[i] = 1
                    else:
                        new_policy[i] = 2

            w = cur_w
            if new_policy == policy:
                return rho, w, policy, p_iter
            policy = new_policy

        return rho, w, policy, 25

    def verify_certificate(self, alpha: float, w: List[float]) -> float:
        """Independently check min_s (T_alpha(w))[s] / w[s]."""
        w_b0 = 2.0 ** (-alpha)
        w_b1 = 1.5 ** alpha
        mn = 1e30
        for i in range(self.n):
            assert w[i] > 0.0
            val = w_b0 * w[self.b0_tgt[i]]
            lifts = self.b1_lifts[i]
            if lifts is not None:
                val += w_b1 * min(w[lifts[0]], w[lifts[1]], w[lifts[2]])
            r = val / w[i]
            if r < mn:
                mn = r
        return mn

    def stationary_dead_end_share(self, alpha: float, policy: List[int]) -> float:
        """Forward stationary distribution of A_pi^T to measure 5 mod 9 dead-end feeder flow."""
        w_b0 = 2.0 ** (-alpha)
        w_b1 = 1.5 ** alpha
        n = self.n
        v = [1.0 / n] * n
        for _ in range(200):
            nv = [0.0] * n
            for i in range(n):
                vi = v[i]
                nv[self.b0_tgt[i]] += w_b0 * vi
                lifts = self.b1_lifts[i]
                if lifts is not None:
                    nv[lifts[policy[i]]] += w_b1 * vi
            tot = sum(nv)
            v = [x / tot for x in nv]
        return sum(v[i] for i in range(n) if self.is_dead_feeder[i])


def run_exp1() -> None:
    print("=" * 84)
    print("EXP 1: HIGH-k KRASIKOV-LAGARIAS SCALING (k = 2..7) & 5-MOD-9 DEAD-END FLOW")
    print("=" * 84)
    print("Note: Mean-field share of s == 5 (mod 9) dead-end feeder states is 1/6 = 0.166667.\n")
    print(
        f"{'k':>3} {'|S_k|':>7} {'alpha_adv':>11} {'alpha_cert':>11} {'min(Tw/w)':>11} "
        f"{'1-alpha':>10} {'k*(1-a)':>9} {'5mod9_Flow':>11}"
    )

    alphas: List[float] = []
    prev_lo = 0.40
    for k in range(2, 8):
        aut = FastKLAutomaton(k)
        lo = prev_lo
        hi = 0.90
        policy: Optional[List[int]] = None
        w: Optional[List[float]] = None

        rho_lo, w_lo, pol_lo, _ = aut.howard_rho(lo)
        assert rho_lo > 1.0
        policy, w = pol_lo, w_lo

        for _ in range(28):
            mid = 0.5 * (lo + hi)
            rho_m, w_m, pol_m, _ = aut.howard_rho(mid, policy, w)
            if rho_m > 1.0:
                lo = mid
            else:
                hi = mid
            policy, w = pol_m, w_m

        alpha_adv = 0.5 * (lo + hi)
        alpha_cert = alpha_adv - 1e-5
        _, w_cert, pol_cert, _ = aut.howard_rho(alpha_cert, policy, w)
        min_r = aut.verify_certificate(alpha_cert, w_cert)
        assert min_r >= 1.0, f"Dual certificate failed at k={k}: min_r={min_r}"
        dead_share = aut.stationary_dead_end_share(alpha_cert, pol_cert)

        gap = 1.0 - alpha_adv
        alphas.append(alpha_adv)
        prev_lo = alpha_adv - 0.01
        print(
            f"{k:>3d} {aut.n:>7d} {alpha_adv:>11.6f} {alpha_cert:>11.6f} {min_r:>11.7f} "
            f"{gap:>10.6f} {k * gap:>9.4f} {dead_share:>11.6f}"
        )

    # Aitken delta^2 extrapolation on last three (k = 5, 6, 7)
    a5, a6, a7 = alphas[-3], alphas[-2], alphas[-1]
    d1 = a6 - a5
    d2 = a7 - a6
    aitken = a7 - (d2 * d2) / (d2 - d1)
    print(f"\nAitken delta^2 limit estimate from k=5,6,7: {aitken:.6f} (ratio d2/d1 = {d2/d1:.4f})")
    print("Exp 1 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 2: Carry-Cascade Survival & Critical Glide Constant
# ---------------------------------------------------------------------------

def run_exp2() -> None:
    print("=" * 84)
    print("EXP 2: CARRY-CASCADE SURVIVAL ON S_B & CRITICAL GLIDE CONSTANT")
    print("=" * 84)

    dim_loss = 1.0 - h2(math.log(2.0) / math.log(3.0))
    gamma_crit = 1.0 / dim_loss
    print(f"Ballot-Cantor critical glide constant: gamma_crit = 1/(1 - H_2(log_3 2)) = {gamma_crit:.6f}\n")

    print("Part A: Exact Carry-Cascade Self-Return Test for x0 in S_B cap [0, 2^B):")
    print(
        f"{'B':>4} {'|S_B|':>8} {'mu_B=|S_B|/2^B':>16} {'Hits(T^B%2^B in S_B)':>22} "
        f"{'p_ret':>10} {'Bias(p_ret/mu_B)':>17} {'Max sig/B':>10}"
    )

    for B in (8, 10, 12, 14, 16):
        s_set = build_supercritical_r2_set(B)
        mod2 = 1 << B
        hits = 0
        max_sig = 0
        for x0 in s_set:
            cur = x0
            for _ in range(B):
                cur = (3 * cur + 1) >> 1 if (cur & 1) else (cur >> 1)
            if (cur % mod2) in s_set:
                hits += 1
            # Full accelerated stopping time from x0
            c = x0
            sig = 0
            while c >= x0:
                c = (3 * c + 1) >> 1 if (c & 1) else (c >> 1)
                sig += 1
            if sig > max_sig:
                max_sig = sig

        mu_b = len(s_set) / float(mod2)
        p_ret = hits / float(len(s_set))
        bias = p_ret / mu_b
        print(
            f"{B:>4d} {len(s_set):>8d} {mu_b:>16.8f} {hits:>22d} "
            f"{p_ret:>10.6f} {bias:>17.4f} {max_sig / float(B):>10.4f}"
        )

    # Part B: Sweep all odd integers 3 <= n < 2^18 and track max sigma(n) vs gamma_crit * B
    print("\nPart B: Empirical Maximum Accelerated Stopping Time vs Critical Threshold gamma_crit * B:")
    print(f"{'2^B':>10} {'max sigma(n)':>13} {'n*':>9} {'max_sig / B':>13} {'gamma_crit':>12} {'Fraction of crit':>17}")

    milestones = {1 << b: b for b in (8, 10, 12, 14, 16, 18)}
    max_sig_seen = 0
    n_star = 3
    next_cutoffs = sorted(milestones.keys())
    cut_idx = 0

    for n in range(3, (1 << 18) + 2, 2):
        while cut_idx < len(next_cutoffs) and n > next_cutoffs[cut_idx]:
            cap = next_cutoffs[cut_idx]
            b_val = milestones[cap]
            ratio_b = max_sig_seen / float(b_val)
            assert ratio_b < gamma_crit
            print(
                f"{'2^' + str(b_val):>10} {max_sig_seen:>13d} {n_star:>9d} "
                f"{ratio_b:>13.4f} {gamma_crit:>12.4f} {ratio_b / gamma_crit:>17.4f}"
            )
            cut_idx += 1
        if n >= (1 << 18):
            continue
        cur = n
        sig = 0
        while cur >= n:
            cur = (3 * cur + 1) >> 1 if (cur & 1) else (cur >> 1)
            sig += 1
        if sig > max_sig_seen:
            max_sig_seen = sig
            n_star = n

    print("Exp 2 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 3: Negative-Cycle Universal Obstruction & Karp Max-Plus Mean
# ---------------------------------------------------------------------------

def karp_max_cycle_mean(active_nodes: List[int], edges_by_u: Dict[int, List[Tuple[int, float]]]) -> Optional[float]:
    """
    Exact Karp max-plus cycle mean on induced subgraph `active_nodes`.
    Uses virtual super-source (dp[0][v] = 0.0 for all v in active_nodes) so every
    cycle in every strongly connected component is captured cleanly.
    """
    V = len(active_nodes)
    if V == 0:
        return None
    node_idx = {u: i for i, u in enumerate(active_nodes)}
    # Build compressed adjacency list (i, j, w)
    adj: List[Tuple[int, int, float]] = []
    for u in active_nodes:
        ui = node_idx[u]
        for v, w in edges_by_u.get(u, []):
            vi = node_idx.get(v)
            if vi is not None:
                adj.append((ui, vi, w))
    if not adj:
        return None

    NEG_INF = -1e100
    dp = [[0.0] * V]
    for _ in range(V):
        prev = dp[-1]
        cur = [NEG_INF] * V
        for u_i, v_i, w in adj:
            if prev[u_i] > -1e90:
                cand = prev[u_i] + w
                if cand > cur[v_i]:
                    cur[v_i] = cand
        dp.append(cur)

    dp_V = dp[V]
    best = NEG_INF
    found = False
    for v_i in range(V):
        if dp_V[v_i] <= -1e90:
            continue
        worst_over_k = 1e100
        for k in range(V):
            if dp[k][v_i] > -1e90:
                val = (dp_V[v_i] - dp[k][v_i]) / float(V - k)
                if val < worst_over_k:
                    worst_over_k = val
        if worst_over_k < 1e90:
            found = True
            if worst_over_k > best:
                best = worst_over_k
    return best if found else None


def run_exp3() -> None:
    print("=" * 84)
    print("EXP 3: NEGATIVE-CYCLE OBSTRUCTION AGAINST FINITE-MODULUS LYAPUNOV PROOFS")
    print("=" * 84)

    # Part A: Positive-integer lifting of negative cycles for arbitrary composite M
    neg_cycles = [
        ("C_{-1}", -1, 1, 1),
        ("C_{-5}", -5, 2, 3),
        ("C_{-17}", -17, 7, 11),
    ]
    moduli = [16, 36, 72, 108, 216, 432, 648]
    print("Part A: Positive-Integer Lifting Verification (100% cycle match mod M & exact expansion gain):")
    print(f"{'Cycle':>8} {'a':>3} {'b':>3} {'ExactGain':>11} {'Moduli Tested':>34} {'MaxGainErr':>12} {'ModMismatch':>12}")
    for label, y0, a, b in neg_cycles:
        ys_ref, ps_ref = trace_accel_orbit(y0, b)
        assert ys_ref[-1] == y0
        exact_gain = pow(3, a) / float(1 << b)
        max_g_err = 0.0
        mod_mismatches = 0
        for M in moduli:
            x0 = y0 + 1000 * (1 << b) * M
            assert x0 > 0
            xs, ps = trace_accel_orbit(x0, b)
            assert ps == ps_ref
            if (xs[-1] % M) != (x0 % M):
                mod_mismatches += 1
            err = abs((xs[-1] / float(x0)) - exact_gain)
            if err > max_g_err:
                max_g_err = err
        assert mod_mismatches == 0 and max_g_err < 1e-4
        print(
            f"{label:>8} {a:>3d} {b:>3d} {exact_gain:>11.6f} {str(moduli):>34} "
            f"{max_g_err:>12.2e} {mod_mismatches:>12d}"
        )

    # Compute exact element sets of C_{-1}, C_{-5}, C_{-17}
    orb_m1 = set(trace_accel_orbit(-1, 1)[0])
    orb_m5 = set(trace_accel_orbit(-5, 3)[0])
    orb_m17 = set(trace_accel_orbit(-17, 11)[0])
    all3_orb = orb_m1 | orb_m5 | orb_m17

    # Part B: Exact Karp max-plus cycle mean on Collatz 2-adic graph G_{2^H}
    w_odd = math.log2(1.5)
    w_even = math.log2(0.5)
    print("\nPart B: Exact Karp Max-Plus Cycle Mean mu_max (bits/accel step) on G_{2^H}:")
    print(f"  (Reference: C_{{-1}} = {w_odd:+.6f}, C_{{-5}} = {math.log2(9/8)/3:+.6f}, C_{{-17}} = {math.log2(2187/2048)/11:+.6f})")
    print(f"{'H':>3} {'|V|=2^H':>8} {'mu_full':>12} {'mu(no -1)':>13} {'mu(no -1,-5,-17)':>18} {'Expansion Remains?':>19}")

    for H in (3, 4, 5, 6, 7, 8):
        mod2 = 1 << H
        half = 1 << (H - 1)
        edges: Dict[int, List[Tuple[int, float]]] = {}
        for r in range(mod2):
            if (r & 1) == 0:
                t1 = r >> 1
                edges[r] = [(t1, w_even), (t1 + half, w_even)]
            else:
                t1 = ((3 * r + 1) >> 1) % mod2
                edges[r] = [(t1, w_odd), ((t1 + half) % mod2, w_odd)]

        nodes_full = list(range(mod2))
        mu_full = karp_max_cycle_mean(nodes_full, edges)
        assert mu_full is not None and abs(mu_full - w_odd) < 1e-11

        ban_m1 = {(-1) % mod2}
        nodes_no_m1 = [r for r in range(mod2) if r not in ban_m1]
        mu_no_m1 = karp_max_cycle_mean(nodes_no_m1, edges)
        assert mu_no_m1 is not None and mu_no_m1 > 0.0

        ban_all3 = {y % mod2 for y in all3_orb}
        nodes_no_all3 = [r for r in range(mod2) if r not in ban_all3]
        mu_no_all3 = karp_max_cycle_mean(nodes_no_all3, edges)

        if mu_no_all3 is None:
            mu3_str = "None (DAG)"
            exp_rem = f"NO ({len(nodes_no_all3)} verts)"
        else:
            mu3_str = f"{mu_no_all3:.6f}"
            exp_rem = "YES (+gain)" if mu_no_all3 > 1e-9 else "NO (<=0)"
        print(
            f"{H:>3d} {mod2:>8d} {mu_full:>12.6f} {mu_no_m1:>13.6f} "
            f"{mu3_str:>18} {exp_rem:>19}"
        )

    print("Exp 3 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 4: Cramer-Legendre Martingale Duality & Doob Maximal Tail
# ---------------------------------------------------------------------------

def run_exp4() -> None:
    print("=" * 84)
    print("EXP 4: CRAMER-LEGENDRE MARTINGALE DUALITY & DOOB MAXIMAL EXCURSIONS")
    print("=" * 84)

    ln2 = math.log(2.0)
    ln15 = math.log(1.5)
    ln3 = math.log(3.0)

    def phi(theta: float) -> float:
        return 0.5 * ((1.5 ** theta) + (2.0 ** (-theta)))

    theta_star = math.log(ln2 / ln15) / ln3
    phi_star = phi(theta_star)
    # Numerical derivative check at theta_star
    eps = 1e-7
    dphi = (phi(theta_star + eps) - phi(theta_star - eps)) / (2.0 * eps)
    dim_loss = 1.0 - h2(ln2 / ln3)
    cantor_factor = 2.0 ** (-dim_loss)

    assert abs(phi(0.0) - 1.0) < 1e-14
    assert abs(phi(1.0) - 1.0) < 1e-14
    assert abs(dphi) < 1e-9
    assert abs(phi_star - cantor_factor) < 1e-13
    assert abs(math.log2(phi_star) + dim_loss) < 1e-13

    print("Exact Martingale-Cantor Duality Identity:")
    print(f"  theta*             = {theta_star:.12f}")
    print(f"  phi'(theta*)       = {dphi:.3e}")
    print(f"  phi(theta*)        = {phi_star:.12f}")
    print(f"  2^(-(1-H2(log3 2)))= {cantor_factor:.12f}")
    print(f"  |phi - cantor|     = {abs(phi_star - cantor_factor):.3e}\n")

    # Sweep 50,000 odd integers in [3, 100001] and in [10001, 100001] for Doob M_theta*(n)
    N_all = 0
    N_large = 0
    thresholds = [2, 4, 8, 16, 32, 64]
    cnt_all = {K: 0 for K in thresholds}
    cnt_large = {K: 0 for K in thresholds}
    top_climbers: List[Tuple[float, float, int, int]] = []  # (M_theta, x_max/n, n, sig)

    for n in range(3, 100003, 2):
        cur = n
        mx = n
        sig = 0
        while cur >= n:
            cur = (3 * cur + 1) >> 1 if (cur & 1) else (cur >> 1)
            sig += 1
            if cur > mx:
                mx = cur
        m_theta = (mx / float(n)) ** theta_star
        N_all += 1
        for K in thresholds:
            if m_theta >= K:
                cnt_all[K] += 1
        if n >= 10001:
            N_large += 1
            for K in thresholds:
                if m_theta >= K:
                    cnt_large[K] += 1
        if len(top_climbers) < 5 or m_theta > top_climbers[-1][0]:
            top_climbers.append((m_theta, mx / float(n), n, sig))
            top_climbers.sort(reverse=True)
            if len(top_climbers) > 5:
                top_climbers.pop()

    print(f"Empirical Doob Supermartingale Tail K * P(M_{{theta*}}(n) >= K):")
    print(f"{'K':>5} {'[3, 1e5] P(>=K)':>16} {'K*P_all':>10} {'[1e4, 1e5] P(>=K)':>19} {'K*P_large':>11}")
    for K in thresholds:
        p_a = cnt_all[K] / float(N_all)
        p_l = cnt_large[K] / float(N_large)
        print(f"{K:>5d} {p_a:>16.6f} {K * p_a:>10.4f} {p_l:>19.6f} {K * p_l:>11.4f}")

    print("\nTop-5 Extremal M_{theta*}(n) Climbers in [3, 100001]:")
    print(f"{'n':>8} {'sigma(n)':>9} {'x_max / n':>14} {'M_{theta*}':>12}")
    for m_th, pk_rat, n_val, sig_val in top_climbers:
        print(f"{n_val:>8d} {sig_val:>9d} {pk_rat:>14.2f} {m_th:>12.4f}")

    print("Exp 4 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Entrypoint
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    args = sys.argv[1:]
    selected = {int(a) for a in args} if args else {1, 2, 3, 4}

    if 1 in selected:
        run_exp1()
    if 2 in selected:
        run_exp2()
    if 3 in selected:
        run_exp3()
    if 4 in selected:
        run_exp4()

    elapsed = time.perf_counter() - t0
    print(f"Total runtime: {elapsed:.3f}s")


if __name__ == "__main__":
    main()
