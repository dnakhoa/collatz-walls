#!/usr/bin/env python3
"""
Complex Spectral, Plancherel, and <3>-Orbit Analysis of Beast A
================================================================

Deepens complex_transfer.py along four exact directions:
  Exp 1: Full integer generating polynomials f_{b,D}(z) and Lee-Yang zeros.
  Exp 2: Exact Plancherel circle-average proof on |z|=r and the L^2 floor.
  Exp 3: Invariant <3>-orbit and CRT decomposition of S_perp / |D|.
  Exp 4: Exact L x L operator norms ||P_b(r*)|_O||_op on invariant <3>-orbits.

Usage:
  python3 topology-lab/complex_spectral.py          # run all experiments
  python3 topology-lab/complex_spectral.py 1 3      # run selected experiments
"""

import cmath
import math
import sys
import time
from typing import Dict, List, Optional, Tuple


CASES = [
    (3, 5, 5),
    (5, 8, 13),
    (7, 11, 139),
    (8, 13, 1631),
    (10, 16, 6487),
]


def binary_entropy(alpha: float) -> float:
    if alpha <= 0.0 or alpha >= 1.0:
        return 0.0
    return -alpha * math.log2(alpha) - (1.0 - alpha) * math.log2(1.0 - alpha)


def precompute_transfer_tables(
    b: int, mod_d: int
) -> Tuple[List[int], List[List[complex]]]:
    """Precompute 3*k mod D permutation and Fourier phase tables Omega_j."""
    perm3 = [(3 * k) % mod_d for k in range(mod_d)]
    two_pi_over_d = 2.0 * math.pi / mod_d
    omega_tables: List[List[complex]] = []
    for j in range(b):
        p2 = pow(2, j, mod_d)
        row = [cmath.exp(1j * two_pi_over_d * ((k * p2) % mod_d)) for k in range(mod_d)]
        omega_tables.append(row)
    return perm3, omega_tables


def eval_transfer_vec(
    b: int,
    mod_d: int,
    z: complex,
    perm3: List[int],
    omega_tables: List[List[complex]],
) -> List[complex]:
    """Evaluate G_{b,k}(z) for k = 0..mod_d-1 via unitary transfer products."""
    vec = [1.0 + 0j] * mod_d
    for j in range(b):
        w_j = omega_tables[j]
        vec = [vec[k] + z * w_j[k] * vec[perm3[k]] for k in range(mod_d)]
    return vec


def extract_phi_vector(
    b: int,
    mod_d: int,
    a: int,
    r: float,
    perm3: Optional[List[int]] = None,
    omega_tables: Optional[List[List[complex]]] = None,
) -> List[complex]:
    """Extract exact Fourier coefficients Phi_k = [z^a] G_{b,k}(z) by Cauchy FFT."""
    if perm3 is None or omega_tables is None:
        perm3, omega_tables = precompute_transfer_tables(b, mod_d)
    m_pts = b + 1
    acc = [0j] * mod_d
    for m in range(m_pts):
        theta = 2.0 * math.pi * m / m_pts
        z = r * cmath.exp(1j * theta)
        g_vec = eval_transfer_vec(b, mod_d, z, perm3, omega_tables)
        phase = cmath.exp(-1j * theta * a)
        for k in range(mod_d):
            acc[k] += g_vec[k] * phase
    scale = 1.0 / (m_pts * (r ** a))
    return [val * scale for val in acc]


def extract_full_polynomial_and_residues(
    b: int, mod_d: int
) -> Tuple[List[int], List[List[int]]]:
    """
    Exact integer DP for Z(m, b; D, u) = #{ |p|=m : N(p) == u mod D },
    for all 0 <= m <= b and 0 <= u < mod_d.
    Returns (c_coeffs, dp_counts) where c_coeffs[m] = dp_counts[m][0].
    """
    dp = [[0] * mod_d for _ in range(b + 1)]
    dp[0][0] = 1
    for j in range(b):
        p2 = pow(2, j, mod_d)
        for m in range(j, -1, -1):
            src = dp[m]
            dst = dp[m + 1]
            for s in range(mod_d):
                cnt = src[s]
                if cnt:
                    dst[(3 * s + p2) % mod_d] += cnt
    c_coeffs = [dp[m][0] for m in range(b + 1)]
    return c_coeffs, dp


def eval_poly_and_deriv(coeffs: List[float], z: complex) -> Tuple[complex, complex]:
    """Evaluate p(z) and p'(z) via Horner's method for coeffs[0] + ... + coeffs[n]*z^n."""
    n = len(coeffs) - 1
    val = complex(coeffs[n], 0.0)
    deriv = 0.0 + 0j
    for idx in range(n - 1, -1, -1):
        deriv = deriv * z + val
        val = val * z + coeffs[idx]
    return val, deriv


def aberth_ehrlich_roots(
    coeffs_int: List[int], max_iter: int = 800, tol: float = 1e-12
) -> Tuple[List[complex], float]:
    """
    Find all complex roots of p(z) = sum_{m=0}^n coeffs_int[m] * z^m using
    Aberth-Ehrlich simultaneous iteration with safe zero-denominator guards.
    Returns (roots, max_scaled_residual).
    """
    n = max((i for i, c in enumerate(coeffs_int) if c != 0), default=0)
    if n <= 0:
        return [], 0.0
    lead = float(coeffs_int[n])
    coeffs = [float(c) / lead for c in coeffs_int[: n + 1]]
    abs_coeffs = [abs(c) for c in coeffs]

    # Asymmetric perturbation near |z| = 1 to avoid conjugate/symmetry stalls
    roots: List[complex] = []
    for k in range(n):
        rad = 0.92 + 0.16 * ((k * 7 % n) / max(1, n))
        ang = 2.0 * math.pi * (k + 0.31830988618) / n
        roots.append(rad * cmath.exp(1j * ang))

    for _ in range(max_iter):
        max_step = 0.0
        for i in range(n):
            zi = roots[i]
            pval, dpval = eval_poly_and_deriv(coeffs, zi)
            if abs(pval) < 1e-15:
                continue
            if abs(dpval) < 1e-30:
                dpval = 1e-30 + 1e-30j
            newton_inv = dpval / pval
            sum_inv = 0.0 + 0j
            for j in range(n):
                if j == i:
                    continue
                diff = zi - roots[j]
                if abs(diff) < 1e-30:
                    diff = 1e-15 + 1e-15j
                sum_inv += 1.0 / diff
            denom = newton_inv - sum_inv
            if abs(denom) < 1e-30:
                step = -0.1 * pval / dpval
            else:
                step = 1.0 / denom
            roots[i] = zi - step
            step_rel = abs(step) / max(1.0, abs(zi))
            if step_rel > max_step:
                max_step = step_rel
        if max_step < tol:
            break

    max_res = 0.0
    for zi in roots:
        pval, _ = eval_poly_and_deriv(coeffs, zi)
        az = abs(zi)
        scale = 0.0
        pow_az = 1.0
        for ac in abs_coeffs:
            scale += ac * pow_az
            pow_az *= az
        res = abs(pval) / max(1e-30, scale)
        if res > max_res:
            max_res = res

    roots.sort(key=lambda w: (abs(w), cmath.phase(w)))
    return roots, max_res


def multiplicative_3_orbits(mod_d: int) -> List[List[int]]:
    """Partition {1, ..., mod_d - 1} into disjoint <3>-orbits mod mod_d."""
    visited = [False] * mod_d
    visited[0] = True
    orbits: List[List[int]] = []
    for k in range(1, mod_d):
        if visited[k]:
            continue
        orb: List[int] = []
        cur = k
        while not visited[cur]:
            visited[cur] = True
            orb.append(cur)
            cur = (3 * cur) % mod_d
        orbits.append(orb)
    return orbits


def eval_orbit_matrix(
    b: int, mod_d: int, orbit: List[int], z: complex
) -> List[List[complex]]:
    """
    Construct the exact L x L transfer matrix P_b(z)|_O on an invariant <3>-orbit.
    Column `col` evolves standard basis vector e_col through j = 0..b-1.
    """
    length = len(orbit)
    idx_map: Dict[int, int] = {k: i for i, k in enumerate(orbit)}
    local_perm3 = [idx_map[(3 * k) % mod_d] for k in orbit]
    two_pi_over_d = 2.0 * math.pi / mod_d
    w_tables = [
        [cmath.exp(1j * two_pi_over_d * ((k * pow(2, j, mod_d)) % mod_d)) for k in orbit]
        for j in range(b)
    ]

    cols: List[List[complex]] = []
    for col in range(length):
        vec = [0.0 + 0j] * length
        vec[col] = 1.0 + 0j
        for j in range(b):
            w_j = w_tables[j]
            vec = [vec[i] + z * w_j[i] * vec[local_perm3[i]] for i in range(length)]
        cols.append(vec)

    mat = [[cols[col][row] for col in range(length)] for row in range(length)]
    return mat


def mat_vec_mul(mat: List[List[complex]], vec: List[complex]) -> List[complex]:
    return [sum(row[j] * vec[j] for j in range(len(vec))) for row in mat]


def operator_norm_power_iter(
    mat: List[List[complex]], max_iter: int = 300, tol: float = 1e-11
) -> float:
    """
    Exact operator norm ||M||_op = sqrt(lambda_max(M^* M)) via power iteration
    on the Hermitian positive-semidefinite Gram matrix H = M^* M.
    """
    n = len(mat)
    # H[i][j] = sum_r conj(mat[r][i]) * mat[r][j]
    gram = [[0.0 + 0j] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            s = 0.0 + 0j
            for r in range(n):
                s += mat[r][i].conjugate() * mat[r][j]
            gram[i][j] = s
            if i != j:
                gram[j][i] = s.conjugate()

    # Try two deterministic seeds to guard against hitting a zero eigenspace
    best_lam = 0.0
    for seed_kind in (0, 1):
        if seed_kind == 0:
            v = [1.0 + 0j] * n
        else:
            v = [cmath.exp(1j * (0.73 * (i + 1))) for i in range(n)]
        norm_v = math.sqrt(sum((x.real * x.real + x.imag * x.imag) for x in v))
        v = [x / norm_v for x in v]
        lam = 0.0
        for _ in range(max_iter):
            hv = mat_vec_mul(gram, v)
            new_lam = sum((v[i].conjugate() * hv[i]).real for i in range(n))
            norm_hv = math.sqrt(sum((x.real * x.real + x.imag * x.imag) for x in hv))
            if norm_hv < 1e-30:
                lam = 0.0
                break
            v_next = [x / norm_hv for x in hv]
            # Check Hermitian residual ||H v - new_lam v||
            res_sq = sum(
                abs(hv[i] - new_lam * v[i]) ** 2 for i in range(n)
            )
            v = v_next
            lam = new_lam
            if math.sqrt(res_sq) / max(1e-30, abs(new_lam)) < tol:
                break
        if lam > best_lam:
            best_lam = lam
    return math.sqrt(max(0.0, best_lam))


# ---------------------------------------------------------------------------
# Experiment 1: Full Generating Polynomial f_{b,D}(z) and Lee-Yang Zeros
# ---------------------------------------------------------------------------
def run_exp1() -> None:
    print("=" * 78)
    print("EXP 1: Full Integer Generating Polynomials f_{b,D}(z) & Lee-Yang Zeros")
    print("=" * 78)
    print(
        f"{'(a,b,|D|)':>15} | {'c_0':>3} {'c_a':>4} {'deg':>3} | "
        f"{'sum(c_m)':>8} | {'min|z|':>7} {'max|z|':>7} {'|z|<1':>5} | "
        f"{'min|z-r*|':>9} | {'max_res':>9}"
    )
    print("-" * 78)

    for a, b, mod_d in CASES:
        coeffs, dp = extract_full_polynomial_and_residues(b, mod_d)
        assert coeffs[0] == 1, f"Expected c_0 == 1, got {coeffs[0]}"
        deg = max((i for i, c in enumerate(coeffs) if c != 0), default=0)
        assert sum(coeffs) == sum(dp[m][0] for m in range(b + 1))

        # Verify against transfer evaluation at z = 1.0
        perm3, omega = precompute_transfer_tables(b, mod_d)
        g_at_1 = eval_transfer_vec(b, mod_d, 1.0 + 0j, perm3, omega)
        total_from_g = sum(g_at_1).real / mod_d
        assert abs(total_from_g - sum(coeffs)) < 1e-6, (
            f"Polynomial sum mismatch at z=1: {total_from_g} vs {sum(coeffs)}"
        )

        roots, max_res = aberth_ehrlich_roots(coeffs)
        assert max_res < 1e-6, f"Root solver residual too high: {max_res}"

        r_star = a / (b - a)
        moduli = [abs(w) for w in roots]
        inside_unit = sum(1 for rad in moduli if rad < 1.0)
        min_dist_r = min(abs(w - r_star) for w in roots)
        label = f"({a},{b},{mod_d})"
        print(
            f"{label:>15} | {coeffs[0]:>3d} {coeffs[a]:>4d} {deg:>3d} | "
            f"{sum(coeffs):>8d} | {min(moduli):>7.4f} {max(moduli):>7.4f} {inside_unit:>5d} | "
            f"{min_dist_r:>9.4f} | {max_res:>9.2e}"
        )

    print("\nPolynomial coefficients c_m = Z(m, b; D) for selected cases:")
    for a, b, mod_d in CASES:
        coeffs, _ = extract_full_polynomial_and_residues(b, mod_d)
        print(f"  ({a},{b},{mod_d}): {coeffs}")
    print()


# ---------------------------------------------------------------------------
# Experiment 2: Exact Plancherel Circle-Average Proof on |z| = r
# ---------------------------------------------------------------------------
def run_exp2() -> None:
    print("=" * 78)
    print("EXP 2: Exact Plancherel Circle-Average Proof & L^2 Floor 2^(0.5 * b * H2)")
    print("=" * 78)
    cases_exp2 = [(3, 5, 5), (5, 8, 13), (7, 11, 139), (8, 13, 1631)]

    print(
        f"{'(a,b,|D|)':>14} | {'r_type':>6} {'r':>7} | {'rel_err':>9} | "
        f"{'lam_Plan':>8} {'0.5ln(1+r2)':>11} | {'L2_bnd':>8} {'2^(0.5bH)':>9} {'|S_p|/D':>8}"
    )
    print("-" * 78)

    for a, b, mod_d in cases_exp2:
        coeffs, dp = extract_full_polynomial_and_residues(b, mod_d)
        perm3, omega = precompute_transfer_tables(b, mod_d)

        r_saddle = a / (b - a)
        r_quad = math.sqrt(a / (b - a))
        m_pts = 2 * b + 2
        h2 = binary_entropy(a / b)
        l2_analytic_floor = 2.0 ** (0.5 * b * h2)

        # Direct Phi_k at degree a for exact |S_perp| / |D|
        phi_vec = extract_phi_vector(b, mod_d, a, r_saddle, perm3, omega)
        s_perp_abs = abs(sum(phi_vec[1:])) / mod_d

        for r_label, r_val in [("r*", r_saddle), ("r_quad", r_quad)]:
            # LHS: numerical circle average of sum_{k=1}^{D-1} |G_{b,k}(r e^{i theta})|^2
            lhs = 0.0
            for m in range(m_pts):
                theta = 2.0 * math.pi * m / m_pts
                z = r_val * cmath.exp(1j * theta)
                g_vec = eval_transfer_vec(b, mod_d, z, perm3, omega)
                lhs += sum((g_vec[k].real ** 2 + g_vec[k].imag ** 2) for k in range(1, mod_d))
            lhs /= m_pts

            # RHS: exact combinatorial Parseval identity over Z(m, b; D, u)
            rhs = 0.0
            for m in range(b + 1):
                binom_m = math.comb(b, m)
                sum_z2 = sum(cnt * cnt for cnt in dp[m])
                rhs += (mod_d * sum_z2 - binom_m * binom_m) * (r_val ** (2 * m))

            rel_err = abs(lhs - rhs) / max(1e-30, rhs)
            assert rel_err < 1e-9, f"Plancherel mismatch on ({a},{b},{mod_d}): {rel_err}"

            lam_plan = math.log(rhs / (mod_d - 1)) / (2.0 * b)
            lam_pyth = 0.5 * math.log(1.0 + r_val * r_val)

            # L^2 Plancherel upper bound on |S_perp|/|D| via circle average
            l2_bound = (
                math.sqrt(mod_d - 1) / mod_d
            ) * math.sqrt(rhs) / (r_val ** a)

            label = f"({a},{b},{mod_d})"
            print(
                f"{label:>14} | {r_label:>6} {r_val:>7.4f} | {rel_err:>9.2e} | "
                f"{lam_plan:>8.5f} {lam_pyth:>11.5f} | "
                f"{l2_bound:>8.2f} {l2_analytic_floor:>9.2f} {s_perp_abs:>8.4f}"
            )
    print()


# ---------------------------------------------------------------------------
# Experiment 3: Invariant <3>-Orbit and CRT Decomposition of S_perp
# ---------------------------------------------------------------------------
def run_exp3() -> None:
    print("=" * 78)
    print("EXP 3: Invariant <3>-Orbit & CRT Decomposition of S_perp / |D|")
    print("=" * 78)

    for a, b, mod_d in CASES:
        coeffs, _ = extract_full_polynomial_and_residues(b, mod_d)
        expected_z = coeffs[a]
        perm3, omega = precompute_transfer_tables(b, mod_d)
        r_star = a / (b - a)
        phi = extract_phi_vector(b, mod_d, a, r_star, perm3, omega)

        orbits = multiplicative_3_orbits(mod_d)
        main_term = math.comb(b, a) / mod_d
        orb_contribs: List[Tuple[int, int, complex, float]] = []
        for orb in orbits:
            c_o = sum(phi[k] for k in orb) / mod_d
            rms_o = math.sqrt(sum(abs(phi[k]) ** 2 for k in orb) / len(orb))
            orb_contribs.append((orb[0], len(orb), c_o, rms_o))

        total_reconstructed = main_term + sum(item[2] for item in orb_contribs)
        assert abs(total_reconstructed.real - expected_z) < 1e-6, (
            f"Orbit sum mismatch on ({a},{b},{mod_d}): {total_reconstructed} vs {expected_z}"
        )
        assert abs(total_reconstructed.imag) < 1e-6, (
            f"Nonzero imaginary part in Z sum: {total_reconstructed.imag}"
        )

        # Size distribution of orbits
        size_hist: Dict[int, int] = {}
        for _, sz, _, _ in orb_contribs:
            size_hist[sz] = size_hist.get(sz, 0) + 1

        s_perp = sum(item[2].real for item in orb_contribs)
        print(
            f"Case ({a},{b},{mod_d}): Z={expected_z}, main=C({b},{a})/{mod_d}={main_term:.4f}, "
            f"S_perp/|D|={s_perp:+.4f}, #orbits={len(orbits)}, sizes={size_hist}"
        )

        # Top orbits by |Re(c_O)| (or |c_O|)
        sorted_orbs = sorted(orb_contribs, key=lambda x: abs(x[2]), reverse=True)
        for rep, sz, c_o, rms_o in sorted_orbs[:5]:
            print(
                f"    orbit rep={rep:>4d}, len={sz:>3d}, "
                f"c_O=({c_o.real:+.4f}{c_o.imag:+.4f}j), RMS|Phi|={rms_o:7.2f}"
            )

        # CRT decomposition for composite |D|
        if mod_d in (1631, 6487):
            p, q = (7, 233) if mod_d == 1631 else (13, 499)
            assert p * q == mod_d
            layers = [
                (f"mod {p} (q|k)", [item for item in orb_contribs if item[0] % q == 0]),
                (f"mod {q} (p|k)", [item for item in orb_contribs if item[0] % p == 0]),
                (
                    f"primitive mod {mod_d}",
                    [item for item in orb_contribs if item[0] % p != 0 and item[0] % q != 0],
                ),
            ]
            print(f"  CRT layer split for {mod_d} = {p} * {q}:")
            for lname, l_items in layers:
                n_freqs = sum(item[1] for item in l_items)
                sum_c = sum(item[2] for item in l_items)
                layer_keys = [k for k in range(1, mod_d) if (
                    (k % q == 0) if "q|k" in lname else
                    ((k % p == 0) if "p|k" in lname else (k % p != 0 and k % q != 0))
                )]
                layer_rms = math.sqrt(
                    sum(abs(phi[k]) ** 2 for k in layer_keys) / max(1, len(layer_keys))
                )
                print(
                    f"    {lname:>22}: freqs={n_freqs:>4d}, orbits={len(l_items):>2d}, "
                    f"sum c_O=({sum_c.real:+.4f}{sum_c.imag:+.4f}j), RMS|Phi|={layer_rms:7.2f}"
                )
    print()


# ---------------------------------------------------------------------------
# Experiment 4: Exact L x L Operator Norms ||P_b(r*)|_O||_op on Orbits
# ---------------------------------------------------------------------------
def run_exp4() -> None:
    print("=" * 78)
    print("EXP 4: Exact L x L Operator Norms ||P_b(r*)|_O||_op on Orbits (L <= 80)")
    print("=" * 78)
    cases_exp4 = [(3, 5, 5), (5, 8, 13), (7, 11, 139), (8, 13, 1631)]

    for a, b, mod_d in cases_exp4:
        r_star = a / (b - a)
        lam0 = math.log(1.0 + r_star)
        lam_pyth = 0.5 * math.log(1.0 + r_star * r_star)
        perm3, omega = precompute_transfer_tables(b, mod_d)
        g_full = eval_transfer_vec(b, mod_d, r_star + 0j, perm3, omega)
        orbits = multiplicative_3_orbits(mod_d)
        small_orbits = [orb for orb in orbits if len(orb) <= 80]

        print(
            f"Case ({a},{b},{mod_d}), r*={r_star:.4f}: "
            f"lam0={lam0:.5f}, lam_Pyth={lam_pyth:.5f}, "
            f"orbits(L<=80)={len(small_orbits)}/{len(orbits)}"
        )
        if not small_orbits:
            lengths = sorted(len(o) for o in orbits)
            print(f"  [No orbits with L <= 80; orbit lengths = {lengths}]")
            continue

        print(
            f"  {'rep':>5} {'L':>3} | {'||M||_op':>10} | {'lam_op':>8} | "
            f"{'lam0-lam_op':>11} | {'lam_op-lamPy':>12} | {'||M*1||/(sqL*r^a)':>17}"
        )
        for orb in small_orbits:
            mat = eval_orbit_matrix(b, mod_d, orb, r_star + 0j)
            # Self-test M @ 1 == G_b(r*)[orbit]
            ones = [1.0 + 0j] * len(orb)
            m_ones = mat_vec_mul(mat, ones)
            err = max(abs(m_ones[i] - g_full[k]) for i, k in enumerate(orb))
            assert err < 1e-9, f"Orbit matrix consistency error: {err}"

            op_norm = operator_norm_power_iter(mat)
            lam_op = math.log(op_norm) / b
            norm_ones = math.sqrt(sum(abs(x) ** 2 for x in m_ones))
            ratio_ones = norm_ones / (math.sqrt(len(orb)) * (r_star ** a))
            print(
                f"  {orb[0]:>5d} {len(orb):>3d} | {op_norm:>10.4f} | {lam_op:>8.5f} | "
                f"{lam0 - lam_op:>+11.5f} | {lam_op - lam_pyth:>+12.5f} | {ratio_ones:>17.4f}"
            )
    print()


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
