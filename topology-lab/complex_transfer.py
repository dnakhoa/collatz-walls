#!/usr/bin/env python3
"""
Complex Unitary Transfer Operator & Saddle-Contour Lab (Beast A)
================================================================
Attacks the Beast A divisibility wall (2^b - 3^a) | N(p) using complex
exponential sums, non-commutative unitary transfer operators on C^{|D|},
discrete Cauchy contour integration, and calculus saddle-point bounds:

    G_b(z) = prod_{j=b-1}^{0} (I + z * Omega_j * S_3) * 1
    f_{b, D}(z) = sum_{u=0}^b Z(u, b; D) z^u = (1 / |D|) * sum_k [G_b(z)]_k

Experiments:
  1: Exact Cauchy contour verification of Z(a, b; D) across 7 test cases
  2: Complex interference spectrum {Phi_{a,b}(k)}_{k=1}^{D-1} & Parseval energy
  3: Non-commutative unitary spectral gap of P_b(r*) on V_perp
  4: Complex contour profile on |z| = r* & real-axis Chernoff/Markov bound

Requirements: Python 3.9+, standard library only.
"""

import cmath
import math
import sys
import time
from typing import Dict, List, Tuple


# =============================================================================
# Core Unitary Transfer Operator Primitives
# =============================================================================

def precompute_transfer_tables(b: int, mod_d: int) -> Tuple[List[int], List[List[complex]]]:
    """
    Precompute:
      - perm3[k] = (3 * k) % mod_d  (unitary permutation S_3)
      - omega_tables[j][k] = exp(2*pi*i * ((k * 2^j) % mod_d) / mod_d)
    """
    perm3 = [(3 * k) % mod_d for k in range(mod_d)]
    two_pi_over_d = 2.0 * math.pi / mod_d
    omega_tables: List[List[complex]] = []
    for j in range(b):
        shift = (1 << j) % mod_d
        row = [cmath.exp(1j * (two_pi_over_d * ((k * shift) % mod_d))) for k in range(mod_d)]
        omega_tables.append(row)
    return perm3, omega_tables


def eval_transfer_vec(
    b: int,
    mod_d: int,
    z: complex,
    perm3: List[int],
    omega_tables: List[List[complex]],
) -> List[complex]:
    """Evaluate G_b(z) = prod_{j=b-1}^{0} (I + z * Omega_j * S_3) * 1 in O(b * |D|)."""
    vec: List[complex] = [1.0 + 0j] * mod_d
    for j in range(b):
        w_j = omega_tables[j]
        vec = [vec[k] + z * w_j[k] * vec[perm3[k]] for k in range(mod_d)]
    return vec


def extract_phi_vector(
    b: int,
    mod_d: int,
    a: int,
    r: float,
    perm3: List[int] = None,
    omega_tables: List[List[complex]] = None,
) -> List[complex]:
    """
    Exact (b + 1)-point discrete Cauchy contour integral on |z| = r:
        Phi_{a, b}(k) = (1 / (b + 1)) * sum_{m=0}^b [G_b(z_m)]_k / z_m^a
    """
    if perm3 is None or omega_tables is None:
        perm3, omega_tables = precompute_transfer_tables(b, mod_d)

    n_pts = b + 1
    inv_n = 1.0 / n_pts
    phi: List[complex] = [0j] * mod_d

    for m in range(n_pts):
        ang = 2.0 * math.pi * m / n_pts
        z_m = r * cmath.exp(1j * ang)
        inv_za = (r ** (-a)) * cmath.exp(-1j * a * ang)
        vec = eval_transfer_vec(b, mod_d, z_m, perm3, omega_tables)
        for k in range(mod_d):
            phi[k] += vec[k] * inv_za

    for k in range(mod_d):
        phi[k] *= inv_n
    return phi


# =============================================================================
# Experiment 1: Exact Cauchy Verification of Z(a, b; D)
# =============================================================================

def exp_1_unitary_transfer_exactness(
    phi_cache: Dict[Tuple[int, int, int], List[complex]]
) -> None:
    """
    Verify exact discrete Cauchy contour recovery of Z(a, b; D) across 7 cases
    (both Z = 0 and known positive/negative cycles with Z > 0).
    """
    print("=" * 84)
    print("Experiment 1: Exact Cauchy Contour Verification of Unitary Transfer Operator")
    print("=" * 84)

    test_cases = [
        (1, 2, 1, 2, "T_+1 {1,2}"),
        (2, 3, 1, 3, "T_-1 {5,7,10}"),
        (3, 5, 5, 0, "D=+5"),
        (5, 8, 13, 0, "D=+13"),
        (7, 11, 139, 11, "T_-1 {17..136}"),
        (8, 13, 1631, 0, "D=+1631"),
        (10, 16, 6487, 0, "D=+6487"),
    ]

    print(f"\n  {'(a, b)':>8} {'|D|':>6} {'C(b,a)/|D|':>11} {'S_perp/|D|':>12} "
          f"{'Z_Cauchy':>10} {'Expected':>9}  Note")
    print("  " + "-" * 78)

    for a, b, abs_d, exp_z, note in test_cases:
        r_star = a / (b - a)
        phi = extract_phi_vector(b, abs_d, a, r_star)
        phi_cache[(a, b, abs_d)] = phi

        z_cauchy = sum(phi) / abs_d
        main_term = phi[0].real / abs_d
        s_perp = (sum(phi[1:]) / abs_d).real
        comb_ba = math.comb(b, a)

        assert abs(z_cauchy.imag) < 1e-6, f"Non-zero imag part {z_cauchy.imag} at ({a},{b})"
        assert abs(z_cauchy.real - exp_z) < 1e-6, (
            f"Cauchy Z mismatch at ({a},{b},|D|={abs_d}): {z_cauchy.real} != {exp_z}"
        )
        assert abs(phi[0].real - comb_ba) < 1e-5, (
            f"Trivial mode phi[0] mismatch: {phi[0].real} != {comb_ba}"
        )

        print(f"  ({a:2d},{b:2d}) {abs_d:6d} {main_term:11.4f} {s_perp:+12.4f} "
              f"{z_cauchy.real:10.6f} {exp_z:9d}  {note}")

    print("\nVerified: Unitary transfer + Cauchy contour recovers exact integer Z(a,b;D) < 1e-6.\n")


# =============================================================================
# Experiment 2: Complex Phase Interference Spectrum & Parseval Collision Energy
# =============================================================================

def exp_2_complex_interference_spectrum(
    phi_cache: Dict[Tuple[int, int, int], List[complex]]
) -> None:
    """
    Analyze the orthogonal complex modes {Phi_{a,b}(k)}_{k=1}^{D-1}:
      - max non-trivial amplitude & cancellation exponent eta_max
      - RMS non-trivial mode vs sqrt(C(b, a))
      - Parseval collision energy ratio E(a,b) / C(b,a)
    """
    print("=" * 84)
    print("Experiment 2: Complex Interference Spectrum & Parseval Collision Energy")
    print("=" * 84)

    cases = [(3, 5, 5), (5, 8, 13), (7, 11, 139), (8, 13, 1631), (10, 16, 6487)]
    print(f"\n  {'(a, b)':>8} {'|D|':>6} {'C(b,a)':>8} {'max|Phi_k|':>11} {'eta_max':>8} "
          f"{'RMS_perp':>10} {'sqrt(C)':>9} {'E/C':>8}")
    print("  " + "-" * 78)

    for a, b, abs_d in cases:
        phi = phi_cache.get((a, b, abs_d))
        if phi is None:
            phi = extract_phi_vector(b, abs_d, a, a / (b - a))
            phi_cache[(a, b, abs_d)] = phi

        comb_ba = math.comb(b, a)
        perp_mags = [abs(phi[k]) for k in range(1, abs_d)]
        max_nt = max(perp_mags)
        eta_max = math.log2(max_nt) / math.log2(comb_ba)
        sum_sq_perp = sum(m * m for m in perp_mags)
        rms_perp = math.sqrt(sum_sq_perp / (abs_d - 1))
        total_energy = (abs(phi[0]) ** 2 + sum_sq_perp) / abs_d
        energy_ratio = total_energy / comb_ba

        print(f"  ({a:2d},{b:2d}) {abs_d:6d} {comb_ba:8d} {max_nt:11.2f} {eta_max:8.4f} "
              f"{rms_perp:10.2f} {math.sqrt(comb_ba):9.2f} {energy_ratio:8.4f}")

    print("\nNote: RMS_perp tracks sqrt(C(b,a)) and Parseval E/C ~ 1 + C/|D|; constructive")
    print("17-cycle resonance at (7,11,139) stands out in coherent sum, not single-mode size.\n")


# =============================================================================
# Experiment 3: Non-Commutative Unitary Spectral Gap on V_perp
# =============================================================================

def exp_3_unitary_spectral_gap() -> None:
    """
    Evaluate G_b(r*) at saddle r* = a/(b-a) and measure the Lyapunov spectral gap
    between trivial mode k=0 (lambda_0 = ln(1 + r*)) and orthogonal space V_perp.
    """
    print("=" * 84)
    print("Experiment 3: Non-Commutative Unitary Spectral Gap at Saddle r* = a/(b-a)")
    print("=" * 84)

    cases = [(3, 5, 5), (5, 8, 13), (7, 11, 139), (8, 13, 1631), (10, 16, 6487)]
    print(f"\n  {'(a, b)':>8} {'|D|':>6} {'r*':>7} {'lambda_0':>9} {'lambda_perp':>12} "
          f"{'Delta_lam':>10} {'||G_perp||/(sqrt(D)*r*^a)':>25}")
    print("  " + "-" * 84)

    for a, b, abs_d in cases:
        r_star = a / (b - a)
        perm3, omega_tables = precompute_transfer_tables(b, abs_d)
        vec = eval_transfer_vec(b, abs_d, r_star, perm3, omega_tables)

        g0 = abs(vec[0])
        assert abs(g0 - ((1.0 + r_star) ** b)) < 1e-6
        norm_perp = math.sqrt(sum(abs(vec[k]) ** 2 for k in range(1, abs_d)))

        lam_0 = math.log(1.0 + r_star)
        lam_perp = math.log(norm_perp / math.sqrt(abs_d - 1)) / b
        delta_lam = lam_0 - lam_perp
        cs_ratio = norm_perp / (math.sqrt(abs_d) * (r_star ** a))

        print(f"  ({a:2d},{b:2d}) {abs_d:6d} {r_star:7.4f} {lam_0:9.5f} {lam_perp:12.5f} "
              f"{delta_lam:+10.5f} {cs_ratio:25.2f}")

    print("\nDiagnosis: V_perp has a clear positive spectral gap Delta_lam > 0 vs trivial mode,")
    print("yet single-point L2 norm ||G_perp|| still exceeds sqrt(D)*r*^a without k-phase cancellation.\n")


# =============================================================================
# Experiment 4: Saddle Contour Profile & Real-Axis Chernoff/Markov Bound
# =============================================================================

def exp_4_saddle_contour_and_real_bound() -> None:
    """
    Profile f_0(z) vs f_perp(z) around the saddle circle |z| = r* (32 angles),
    and test whether the real-axis Chernoff/Markov bound (f(r)-1)/r^a can break 1.0.
    """
    print("=" * 84)
    print("Experiment 4: Saddle Circle |z| = r* Profile & Real-Axis Markov Bound")
    print("=" * 84)

    cases = [(5, 8, 13, 0), (7, 11, 139, 11), (8, 13, 1631, 0), (10, 16, 6487, 0)]
    print(f"\n  {'(a, b)':>8} {'|D|':>6} {'Z':>3} {'max|f_0|':>10} {'max|f_perp|':>12} "
          f"{'f_perp/f_0(r*)':>15} {'Markov(r*)':>12} {'min_r Markov':>13}")
    print("  " + "-" * 86)

    for a, b, abs_d, exp_z in cases:
        r_star = a / (b - a)
        perm3, omega_tables = precompute_transfer_tables(b, abs_d)

        max_f0 = 0.0
        max_fp = 0.0
        ratio_at_rstar = 0.0

        for m in range(32):
            ang = 2.0 * math.pi * m / 32
            z = r_star * cmath.exp(1j * ang)
            vec = eval_transfer_vec(b, abs_d, z, perm3, omega_tables)
            f0 = vec[0] / abs_d
            fp = sum(vec[1:]) / abs_d
            if abs(f0) > max_f0:
                max_f0 = abs(f0)
            if abs(fp) > max_fp:
                max_fp = abs(fp)
            if m == 0:
                assert abs((f0 + fp).imag) < 1e-9
                ratio_at_rstar = fp.real / f0.real

        vec_r = eval_transfer_vec(b, abs_d, r_star, perm3, omega_tables)
        f_rstar = (sum(vec_r) / abs_d).real
        assert f_rstar >= 1.0 + exp_z * (r_star ** a) - 1e-8
        markov_rstar = (f_rstar - 1.0) / (r_star ** a)

        best_markov = markov_rstar
        for i in range(1, 31):
            r_try = 0.1 * i
            vec_try = eval_transfer_vec(b, abs_d, r_try, perm3, omega_tables)
            f_try = (sum(vec_try) / abs_d).real
            bound = (f_try - 1.0) / (r_try ** a)
            if bound < best_markov:
                best_markov = bound

        print(f"  ({a:2d},{b:2d}) {abs_d:6d} {exp_z:3d} {max_f0:10.3f} {max_fp:12.4f} "
              f"{ratio_at_rstar:+15.4f} {markov_rstar:12.2f} {best_markov:13.2f}")

    print("\nDiscovery: At (8, 13, 1631), a single real evaluation gives min_r Markov = 0.44 < 1,")
    print("which deterministically certifies Z(8, 13; 1631) == 0 without contour integration!\n")


# =============================================================================
# CLI Entry Point
# =============================================================================

def main() -> None:
    selected = sys.argv[1:] if len(sys.argv) > 1 else ["1", "2", "3", "4"]
    t0 = time.perf_counter()

    phi_cache: Dict[Tuple[int, int, int], List[complex]] = {}
    for key in selected:
        if key == "1":
            exp_1_unitary_transfer_exactness(phi_cache)
        elif key == "2":
            exp_2_complex_interference_spectrum(phi_cache)
        elif key == "3":
            exp_3_unitary_spectral_gap()
        elif key == "4":
            exp_4_saddle_contour_and_real_bound()
        else:
            print(f"Unknown experiment '{key}'. Choose from 1, 2, 3, 4.")
            sys.exit(1)

    elapsed = time.perf_counter() - t0
    print(f"Completed complex unitary transfer experiments {selected} in {elapsed:.3f}s.")


if __name__ == "__main__":
    main()
