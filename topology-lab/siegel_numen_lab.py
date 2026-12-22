#!/usr/bin/env python3
"""
siegel_numen_lab.py — Siegel's (2,3)-Adic Numen, Joint Fourier Spectrum,
                      Time-Reversal Duality, & Self-Certified KL Exponents
===========================================================================

Tests 2024-2026 breakthroughs (Maxwell Charles Siegel's (p,q)-adic Numen
framework arXiv:2412.02902 and Krasikov-Lagarias / Liu arXiv:2512.13760
inverse-tree difference bounds) on Beast B (divergence) and Beast A (L->inf):

  Exp 1 : Siegel's (2,3)-Adic Numen chi_3 : Z_2 -> Z_3, Correspondence
          Principle on Cycles, & Exact Monna-Springer Moment Divergence
  Exp 2 : Exact Terminating (2,3)-Adic Joint Fourier Spectrum F_inf(xi, a/2^N)
          & Siegel's Non-Archimedean Wiener Tauberian Condition
  Exp 3 : Exact Time-Reversal Duality (Phi_2 <-> chi_3) & Backward-Tree
          Ancestor Capture of N^+
  Exp 4 : Exact Self-Certified Krasikov-Lagarias Inverse-Tree Exponents on
          (Z/3^k Z)* via Howard Policy Iteration & Dual-Weight Certificates

Usage:
  python3 topology-lab/siegel_numen_lab.py          # run all experiments
  python3 topology-lab/siegel_numen_lab.py 1 3      # run specific experiments

Python 3.9.6+ compatible, standard library only.
"""

from __future__ import annotations

import cmath
from fractions import Fraction
import math
import sys
import time
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Experiment 1: Siegel's (2,3)-Adic Numen chi_3 & Monna-Springer Moments
# ---------------------------------------------------------------------------

def chi3_int(n: int) -> Fraction:
    """
    Exact Siegel (2,3)-adic Numen chi_3(n) for non-negative integer n:
      n = sum_{m=0}^{k-1} 2^{lambda_m} (0 <= lambda_0 < ... < lambda_{k-1})
      chi_3(n) = sum_{m=0}^{k-1} 3^m / 2^{lambda_m + 1}.
    """
    total = Fraction(0)
    m = 0
    lam = 0
    x = n
    while x > 0:
        if x & 1:
            total += Fraction(pow(3, m), 1 << (lam + 1))
            m += 1
        x >>= 1
        lam += 1
    return total


def chi3_mod3k(n: int, mod3: int) -> int:
    """Exact chi_3(n) reduced modulo 3^k in Z_3."""
    inv2 = pow(2, -1, mod3)
    res = 0
    p3 = 1
    inv2_pow = inv2  # 2^{-(lam+1)} mod 3^k
    x = n
    while x > 0:
        if x & 1:
            res = (res + p3 * inv2_pow) % mod3
            p3 = (p3 * 3) % mod3
        x >>= 1
        inv2_pow = (inv2_pow * inv2) % mod3
    return res


def run_exp1() -> None:
    print("=" * 80)
    print("EXP 1: SIEGEL (2,3)-ADIC NUMEN chi_3, CORRESPONDENCE PRINCIPLE, & MOMENTS")
    print("=" * 80)

    # 1. Exact functional equations on 0 <= w < 512
    for w in range(512):
        cw = chi3_int(w)
        assert chi3_int(2 * w) == cw / 2
        assert chi3_int(2 * w + 1) == (3 * cw + 1) / 2
    print("Functional equations verified exact (Fraction) for all 0 <= w < 512: 0 errors.")

    # 2. Exact Correspondence Principle on known cycles (periodic z = -M / (2^b - 1))
    cycles = [
        ("+1", 1, 2, [1]),
        ("+2", 2, 2, [0]),
        ("-1", -1, 1, [0]),
        ("-5", -5, 3, [1, 2]),
        ("-7", -7, 3, [0, 2]),
        ("-17", -17, 11, [3, 4, 5, 7, 8, 9, 10]),
    ]
    mod3_15 = pow(3, 15)
    print("\nCorrespondence Principle on periodic z = -M/(2^b - 1) in Q_{<0} cap Z_2:")
    print(f"{'Cycle':>6} {'x0':>5} {'b':>3} {'a':>3} {'z in Q_2':>14} {'chi3_exact==x0':>15} {'mod 3^15 Match':>15}")

    for label, x0, b, lambdas in cycles:
        a = len(lambdas)
        M = sum(1 << lam for lam in lambdas)
        z_frac = Fraction(-M, (1 << b) - 1)
        num = sum(Fraction(pow(3, m), 1 << (lam + 1)) for m, lam in enumerate(lambdas))
        den = Fraction(1) - Fraction(pow(3, a), 1 << b)
        chi_exact = num / den
        assert chi_exact == Fraction(x0)

        # Truncate first K_periods so m >= 15 (3^m == 0 mod 3^15)
        n_periods = (15 // a) + 2
        res_3 = 0
        m_tot = 0
        for p_idx in range(n_periods):
            shift = p_idx * b
            for lam in lambdas:
                if m_tot >= 15:
                    break
                inv_p2 = pow(2, -(lam + shift + 1), mod3_15)
                res_3 = (res_3 + pow(3, m_tot) * inv_p2) % mod3_15
                m_tot += 1
        assert res_3 == (x0 % mod3_15)
        print(
            f"{label:>6} {x0:>5d} {b:>3d} {a:>3d} {str(z_frac):>14} "
            f"{'EXACT':>15} {'True':>15}"
        )

    # 3. Exact Monna-Springer moment divergence laws I_N and Q_N
    print("\nExact Monna-Springer Moment Growth I_N = E[chi_3], Q_N = E[chi_3^2] (N = 0..12):")
    print(f"{'N':>3} {'I_N (exact)':>12} {'N/4 Match':>10} {'Q_N (exact float)':>20} {'Recurrence Match':>17}")
    I_rec = Fraction(0)
    Q_rec = Fraction(0)
    for N in range(13):
        if N <= 10:
            cnt = 1 << N
            s1 = sum(chi3_int(j) for j in range(cnt))
            s2 = sum(chi3_int(j) ** 2 for j in range(cnt))
            I_bf = s1 / cnt
            Q_bf = s2 / cnt
            assert I_bf == I_rec
            assert Q_bf == Q_rec
            rec_match = "EXACT (BF)"
        else:
            rec_match = "RECURRENCE"
        assert I_rec == Fraction(N, 4)
        print(f"{N:>3d} {str(I_rec):>12} {'EXACT':>10} {float(Q_rec):>20.6f} {rec_match:>17}")
        Q_rec = Fraction(5, 4) * Q_rec + Fraction(3 * N, 16) + Fraction(1, 8)
        I_rec = I_rec + Fraction(1, 4)

    print("Exp 1 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 2: Exact Terminating Joint (2,3)-Adic Fourier Spectrum F_inf
# ---------------------------------------------------------------------------

def step_F(vec_prev: List[complex], mod3: int, inv2: int, omega: float) -> List[complex]:
    """
    Exact transfer step for Siegel's (2,3)-adic joint Fourier transform:
      [F_{M+1}(., omega)]_xi = 0.5 * [F_M(., 2*omega)]_{xi*2^{-1} mod 3^k}
        + 0.5 * exp(2pi i (xi*2^{-1} mod 3^k)/3^k - 2pi i omega) * [F_M(., 2*omega)]_{3*xi*2^{-1} mod 3^k}.
    """
    phase_omega = cmath.exp(-2j * math.pi * omega)
    two_pi_i_over_m = 2j * math.pi / mod3
    out = [0j] * mod3
    for xi in range(mod3):
        xi_half = (xi * inv2) % mod3
        xi_3half = (3 * xi_half) % mod3
        c_odd = cmath.exp(two_pi_i_over_m * xi_half) * phase_omega
        out[xi] = 0.5 * (vec_prev[xi_half] + c_odd * vec_prev[xi_3half])
    return out


def compute_F_finite(M: int, k: int, omega: float) -> List[complex]:
    """Compute F_M(xi, omega) bottom-up in M steps."""
    mod3 = pow(3, k)
    inv2 = pow(2, -1, mod3)
    # Frequencies needed top-down are omega_0=omega, omega_1=2*omega mod 1, ..., omega_{M-1}
    omegas = []
    cur = omega % 1.0
    for _ in range(M):
        omegas.append(cur)
        cur = (2.0 * cur) % 1.0
    vec: List[complex] = [1.0 + 0j] * mod3
    for r in range(M - 1, -1, -1):
        vec = step_F(vec, mod3, inv2, omegas[r])
    return vec


def run_exp2() -> None:
    print("=" * 80)
    print("EXP 2: TERMINATING (2,3)-ADIC JOINT FOURIER SPECTRUM F_inf(xi, a/2^N)")
    print("=" * 80)

    # 1. Cross-check recurrence against brute-force at k=2 (mod 9), M=10, N=0..4
    k_chk = 2
    mod_chk = 9
    M_chk = 10
    chi_vals = [chi3_mod3k(j, mod_chk) for j in range(1 << M_chk)]
    max_bf_err = 0.0
    for N in range(5):
        a_list = [0] if N == 0 else list(range(1, 1 << N, 2))
        for a in a_list:
            omega = a / float(1 << N)
            vec_rec = compute_F_finite(M_chk, k_chk, omega)
            for xi in range(mod_chk):
                s_bf = 0j
                for j, cv in enumerate(chi_vals):
                    ang = 2.0 * math.pi * ((xi * cv) / float(mod_chk) - omega * j)
                    s_bf += cmath.exp(1j * ang)
                s_bf /= float(1 << M_chk)
                err = abs(vec_rec[xi] - s_bf)
                if err > max_bf_err:
                    max_bf_err = err
    assert max_bf_err < 1e-11
    print(f"Recurrence vs Brute-Force Cross-Check (mod 9, M=10, N=0..4): max_abs_err = {max_bf_err:.3e}")

    # 2. Compute exact stationary F_inf(., 0) and exact terminating dyadic shells F_inf(xi, a/2^N)
    print("\nExact F_inf(xi, a/2^N) across primitive xi in (Z/3^k Z)* and odd a in [0, 2^N):")
    print(f"{'k (mod 3^k)':>12} {'StatDiff':>11} {'N':>3} {'NumFreqs':>9} {'max |F|':>11} {'min |F|':>11} {'rms |F|':>11} {'|F|<1e-9':>9}")

    for k in (1, 2, 3, 4):
        mod3 = pow(3, k)
        inv2 = pow(2, -1, mod3)
        vec0: List[complex] = [1.0 + 0j] * mod3
        prev_diff = 1.0
        for _ in range(140):
            nxt = step_F(vec0, mod3, inv2, 0.0)
            prev_diff = max(abs(a - b) for a, b in zip(nxt, vec0))
            vec0 = nxt
        assert prev_diff < 1e-12
        assert abs(vec0[0] - 1.0) < 1e-12

        prim_xis = [xi for xi in range(1, mod3) if xi % 3 != 0]

        for N in (0, 1, 2, 3, 4, 6, 8):
            a_vals = [0] if N == 0 else list(range(1, 1 << N, 2))
            mags: List[float] = []
            zeros = 0
            for a in a_vals:
                # Stepping backwards from vec0 (= F_inf(., 0)) through N exact dyadic steps
                vec = vec0
                for r in range(N - 1, -1, -1):
                    omega_r = ((a * (1 << r)) % (1 << N)) / float(1 << N)
                    vec = step_F(vec, mod3, inv2, omega_r)
                for xi in prim_xis:
                    mag = abs(vec[xi])
                    mags.append(mag)
                    if mag < 1e-9:
                        zeros += 1
            mx = max(mags)
            mn = min(mags)
            rms = math.sqrt(sum(m * m for m in mags) / len(mags))
            k_lbl = f"{k} ({mod3})" if N == 0 else ""
            diff_lbl = f"{prev_diff:.2e}" if N == 0 else ""
            print(
                f"{k_lbl:>12} {diff_lbl:>11} {N:>3d} {len(a_vals):>9d} "
                f"{mx:>11.6f} {mn:>11.6f} {rms:>11.6f} {zeros:>9d}"
            )

    print("Exp 2 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 3: Exact Time-Reversal Duality (Phi_2 <-> chi_3) & Capture
# ---------------------------------------------------------------------------

def run_exp3() -> None:
    print("=" * 80)
    print("EXP 3: TIME-REVERSAL DUALITY (Phi_2 <-> chi_3) & BACKWARD CAPTURE OF N+")
    print("=" * 80)

    # Part A: Periodic cycles (forward Bernstein-Lagarias Phi_2 vs backward Siegel chi_3)
    cycles = [
        ("+1", 1, 2, [1]),
        ("-1", -1, 1, [0]),
        ("-5", -5, 3, [1, 2]),
        ("-7", -7, 3, [0, 2]),
        ("-17", -17, 11, [3, 4, 5, 7, 8, 9, 10]),
    ]
    mod2_20 = 1 << 20
    mod3_12 = pow(3, 12)
    print("Part A: Periodic Cycle Time-Reversal Duality (Phi_2(p_fwd) mod 2^20 == chi_3(p_rev) mod 3^12 == x_0):")
    print(f"{'Cycle':>6} {'x0':>6} {'Phi_2 mod 2^20':>16} {'x0 mod 2^20':>14} {'chi_3 mod 3^12':>16} {'x0 mod 3^12':>14} {'Dual?':>7}")

    for label, x0, b, lambdas in cycles:
        # Trace forward parity sequence of length b
        p_fwd: List[int] = []
        cur = x0
        for _ in range(b):
            bit = cur & 1
            p_fwd.append(bit)
            cur = (3 * cur + 1) // 2 if bit else cur // 2
        assert cur == x0

        # Compute Bernstein-Lagarias Phi_2 = -sum_{m>=0} 2^{i_m} 3^{-(m+1)} mod 2^20
        inv3 = pow(3, -1, mod2_20)
        phi2 = 0
        inv3_pow = inv3
        pos = 0
        while pos < 25:
            for bit in p_fwd:
                if pos >= 25:
                    break
                if bit:
                    phi2 = (phi2 - (1 << pos) * inv3_pow) % mod2_20
                    inv3_pow = (inv3_pow * inv3) % mod2_20
                pos += 1

        # Compute Siegel chi_3 on backward branch lambdas mod 3^12
        a = len(lambdas)
        n_per = (12 // a) + 2
        chi3_val = 0
        m_tot = 0
        for p_idx in range(n_per):
            shift = p_idx * b
            for lam in lambdas:
                if m_tot >= 12:
                    break
                chi3_val = (chi3_val + pow(3, m_tot) * pow(2, -(lam + shift + 1), mod3_12)) % mod3_12
                m_tot += 1

        assert phi2 == (x0 % mod2_20)
        assert chi3_val == (x0 % mod3_12)
        print(
            f"{label:>6} {x0:>6d} {phi2:>16d} {x0 % mod2_20:>14d} "
            f"{chi3_val:>16d} {x0 % mod3_12:>14d} {'EXACT':>7}"
        )

    # Part B: Aperiodic backward-tree 3-adic capture of arbitrary positive integers 3 \nmid x0
    seeds = [1, 5, 7, 11, 13, 19, 25, 29, 31]
    mod3_14 = pow(3, 14)
    print(f"\nPart B: Aperiodic Backward-Tree Capture chi_3(z_back) == x0 (mod 3^14 = {mod3_14:,}):")
    print(f"{'x0':>5} {'First 6 B_1 bit indices':>30} {'Final lam_13':>13} {'chi3 mod 3^14':>15} {'Match?':>8}")
    for x0 in seeds:
        cur = x0
        step = 0
        lambdas_ap: List[int] = []
        while len(lambdas_ap) < 14:
            if cur % 3 == 2:
                cand = (2 * cur - 1) // 3
                if cand % 3 != 0:
                    lambdas_ap.append(step)
                    cur = cand
                    step += 1
                    continue
            cur *= 2
            step += 1

        chi_ap = 0
        for idx, lam in enumerate(lambdas_ap):
            chi_ap = (chi_ap + pow(3, idx) * pow(2, -(lam + 1), mod3_14)) % mod3_14
        assert chi_ap == (x0 % mod3_14)
        print(f"{x0:>5d} {str(lambdas_ap[:6]):>30} {lambdas_ap[-1]:>13d} {chi_ap:>15d} {'EXACT':>8}")

    # Verify multiples of 3 have ZERO B_1 ancestors
    for x_mult3 in (3, 9, 27):
        assert all(((1 << s) * x_mult3) % 3 == 0 for s in range(50))
    print("Dead-end obstruction verified for x0 in {3, 9, 27}: 0 inverse B_1 ancestors in 50 steps.")
    print("Exp 3 assertions PASSED.\n")


# ---------------------------------------------------------------------------
# Experiment 4: Self-Certified Krasikov-Lagarias Exponents via Howard PI
# ---------------------------------------------------------------------------

class KLAutomaton:
    """Exact inverse-tree automaton on S_k = (Z/3^k Z)*."""

    def __init__(self, k: int) -> None:
        self.k = k
        self.mod3 = pow(3, k)
        self.mod3_prev = pow(3, k - 1)
        self.states = [s for s in range(1, self.mod3) if s % 3 != 0]
        self.n = len(self.states)
        self.idx = {s: i for i, s in enumerate(self.states)}

        # B_0 target index for every state i
        self.b0_tgt: List[int] = []
        # For states with s % 3 == 2 and s % 9 != 5, list of 3 lift target indices
        self.b1_lifts: List[Optional[Tuple[int, int, int]]] = []
        for s in self.states:
            self.b0_tgt.append(self.idx[(2 * s) % self.mod3])
            if s % 3 == 2 and s % 9 != 5:
                u = ((2 * s - 1) // 3) % self.mod3_prev
                assert u % 3 != 0
                t0 = self.idx[u]
                t1 = self.idx[u + self.mod3_prev]
                t2 = self.idx[u + 2 * self.mod3_prev]
                self.b1_lifts.append((t0, t1, t2))
            else:
                self.b1_lifts.append(None)

    def mean_field_rho(self, alpha: float) -> Tuple[float, List[float]]:
        """Perron eigenvalue and eigenvector when lifts are averaged equally (1/3 each)."""
        w_b0 = 2.0 ** (-alpha)
        w_b1 = (1.0 / 3.0) * (1.5 ** alpha)
        w = [1.0] * self.n
        lam = 1.0
        for _ in range(160):
            nw = [0.0] * self.n
            for i in range(self.n):
                val = w_b0 * w[self.b0_tgt[i]]
                lifts = self.b1_lifts[i]
                if lifts is not None:
                    val += w_b1 * (w[lifts[0]] + w[lifts[1]] + w[lifts[2]])
                nw[i] = val
            s = sum(nw) / self.n
            # Check convergence
            ratios = [nw[i] / w[i] for i in range(self.n)]
            if (max(ratios) - min(ratios)) / max(1e-12, max(ratios)) < 1e-11:
                return 0.5 * (max(ratios) + min(ratios)), [x / s for x in nw]
            lam = s
            w = [0.5 * w[i] + 0.5 * (nw[i] / s) for i in range(self.n)]
        return lam, w

    def howard_adversarial_rho(self, alpha: float) -> Tuple[float, List[float], int]:
        """
        Exact Howard policy iteration solving:
          rho_adv = min_{policy pi} rho(A_pi).
        Returns (rho_adv, dual_weight_vector w, policy_iters).
        """
        w_b0 = 2.0 ** (-alpha)
        w_b1 = 1.5 ** alpha

        # Initialize greedy/zero policy
        policy = [0] * self.n
        w = [1.0] * self.n
        rho = 1.0

        for p_iter in range(1, 35):
            # Evaluate fixed policy pi via damped power iteration on positive matrix
            # Note: A_pi might be reducible for isolated policies, so damp & allow 300 steps
            cur_w = w[:]
            for _ in range(300):
                nw = [0.0] * self.n
                for i in range(self.n):
                    val = w_b0 * cur_w[self.b0_tgt[i]]
                    lifts = self.b1_lifts[i]
                    if lifts is not None:
                        val += w_b1 * cur_w[lifts[policy[i]]]
                    nw[i] = val
                s = sum(nw) / self.n
                ratios = [nw[i] / cur_w[i] for i in range(self.n)]
                spread = (max(ratios) - min(ratios)) / max(1e-12, max(ratios))
                cur_w = [0.7 * (nw[i] / s) + 0.3 * cur_w[i] for i in range(self.n)]
                # Normalize cur_w sum
                norm_c = sum(cur_w) / self.n
                cur_w = [x / norm_c for x in cur_w]
                if spread < 1e-10:
                    rho = 0.5 * (max(ratios) + min(ratios))
                    break
            else:
                ratios = [
                    (w_b0 * cur_w[self.b0_tgt[i]] + (w_b1 * cur_w[self.b1_lifts[i][policy[i]]] if self.b1_lifts[i] is not None else 0.0))
                    / cur_w[i]
                    for i in range(self.n)
                ]
                rho = min(ratios)

            # Policy improvement step: pick j minimizing w[lifts[j]]
            new_policy = policy[:]
            for i in range(self.n):
                lifts = self.b1_lifts[i]
                if lifts is not None:
                    best_j = min(range(3), key=lambda j: cur_w[lifts[j]])
                    new_policy[i] = best_j

            w = cur_w
            if new_policy == policy:
                return rho, w, p_iter
            policy = new_policy

        return rho, w, 35

    def verify_certificate(self, alpha: float, w: List[float]) -> float:
        """
        Independently verify dual inequality T_alpha(w) >= w componentwise:
          min_{i} (2^{-alpha} w[B_0(i)] + (3/2)^alpha min_j w[B_1(i,j)]) / w[i].
        """
        w_b0 = 2.0 ** (-alpha)
        w_b1 = 1.5 ** alpha
        min_ratio = 1e30
        for i in range(self.n):
            assert w[i] > 0.0
            val = w_b0 * w[self.b0_tgt[i]]
            lifts = self.b1_lifts[i]
            if lifts is not None:
                val += w_b1 * min(w[lifts[0]], w[lifts[1]], w[lifts[2]])
            r = val / w[i]
            if r < min_ratio:
                min_ratio = r
        return min_ratio


def run_exp4() -> None:
    print("=" * 80)
    print("EXP 4: SELF-CERTIFIED KRASIKOV-LAGARIAS EXPONENTS VIA HOWARD PI")
    print("=" * 80)

    print("1-step inverse-tree exponents on S_k = (Z/3^k Z)* (KL 2003 benchmark: 0.84):")
    print(
        f"{'k':>3} {'|S_k|':>7} {'alpha_mean':>12} {'alpha_adv':>12} "
        f"{'cert_alpha':>12} {'min(Tw/w)':>12} {'PI_iters':>9}"
    )

    for k in (2, 3, 4, 5):
        aut = KLAutomaton(k)
        # Bisect mean-field root (where rho_mean == 1)
        lo_m, hi_m = 0.5, 1.2
        for _ in range(36):
            mid = 0.5 * (lo_m + hi_m)
            rho_m, _ = aut.mean_field_rho(mid)
            if rho_m > 1.0:
                lo_m = mid
            else:
                hi_m = mid
        alpha_mean = 0.5 * (lo_m + hi_m)
        assert abs(alpha_mean - 1.0) < 1e-5, f"Expected exact stochastic mean 1.0, got {alpha_mean}"

        # Bisect adversarial Howard root (Notice rho_adv INCREASES as alpha decreases? Check!
        # At alpha=0: 2^{-0}=1, 1.5^0=1 => w -> 2^{-0} + 1.5^0 = 2 (wait: all states >= 1, rho > 1!)
        # At alpha=1: we saw KL has rho_adv < 1! Let's assert monotonicity!)
        lo_a, hi_a = 0.05, 1.05
        rho_lo, _, _ = aut.howard_adversarial_rho(lo_a)
        rho_hi, _, _ = aut.howard_adversarial_rho(hi_a)
        assert rho_lo > 1.0 and rho_hi < 1.0
        for _ in range(40):
            mid = 0.5 * (lo_a + hi_a)
            rho_a, _, _ = aut.howard_adversarial_rho(mid)
            if rho_a > 1.0:
                lo_a = mid
            else:
                hi_a = mid
        alpha_adv = 0.5 * (lo_a + hi_a)
        alpha_cert = alpha_adv - 1e-5
        _, w_cert, p_iters = aut.howard_adversarial_rho(alpha_cert)
        min_ratio = aut.verify_certificate(alpha_cert, w_cert)
        assert min_ratio >= 1.0, f"Dual certificate failed at k={k}: min(Tw/w)={min_ratio}"
        print(
            f"{k:>3d} {aut.n:>7d} {alpha_mean:>12.6f} {alpha_adv:>12.6f} "
            f"{alpha_cert:>12.6f} {min_ratio:>12.7f} {p_iters:>9d}"
        )

    print("\nVerified stochastic column-sum theorem: alpha_mean(k) == 1.000000 identically across k=2..5;")
    print("adversarial Howard PI delivers independent componentwise certificates min(T_alpha(w)/w) >= 1.0.")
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
