#!/usr/bin/env python3
"""Stage 243 -- the sum-conditioned Syracuse offset: the twist factors out of
every block kernel, and no fixed-depth kernel contracts.

CORE_AXES: neither cut is in this object.  It is the law of the affine offset
  F_n modulo 3^n jointly with the exponent |a|; negation sends F to -F and
  leaves every modulus below unchanged (test F5), and the law does not see
  integrality of a starting value at all.  The object answers a density
  question, not a cycle question.
KILL_GATE_1_STAGE: Tao's Remark 1.16 asks for fine-scale mixing of the whole
  random affine map, that is of F_n mod 3^n jointly with |a|.  Do the exact
  sum-conditioned (twisted) characteristic functions for n = 3..8 show an
  obstruction, and is there a fixed-depth inductive contraction?  Killed as a
  near-term target if (a) the twisted supremum decays like the untwisted one
  (no obstruction to find), (b) the fixed-depth contraction constants tend to
  1, and (c) 3x-1 and 5x+1 behave the same way.

Object.  a_1, a_2, ... independent with P(a = j) = 2^-j.  X_0 = 0 and
X_(n+1) = 2^(-a)(3 X_n + 1) mod 3^(n+1), so X_n = F_n(a) mod 3^n.  With
z = e(theta):

    Phi_n(theta, xi) = E[ z^|a| e(-xi X_n / 3^n) ],
    Phi_(n+1)(xi) = sum_a (z/2)^a e(-xi 2^-a / 3^(n+1)) Phi_n(xi 2^-a mod 3^n).

theta = 0 is the characteristic function of Tao's Proposition 1.17.  The
coefficient of z^s is P(|a| = s) times the characteristic function of X_n
conditioned on |a| = s.

Run:  python3 stage243_affine_twist_lab.py        (about two minutes)
"""
import itertools
import math
import sys
import time

import numpy as np

checks = 0
errors = 0


def check(ok, msg):
    global checks, errors
    checks += 1
    if not ok:
        errors += 1
        print("  FAIL:", msg)
    return ok


def order2(M):
    t, r = 2 % M, 1
    while t != 1:
        t, r = t * 2 % M, r + 1
    return r


def level_up(Phi, n, z, q=3, c=1):
    """Phi_n on Z/q^n (rows: theta) -> Phi_(n+1) on Z/q^(n+1), exactly:
    a is summed over one period of 2 modulo q^(n+1) with a geometric series."""
    M1, M0 = q ** (n + 1), q ** n
    P = order2(M1)
    xi = np.arange(M1)
    out = np.zeros((len(z), M1), dtype=complex)
    inv2, t = pow(2, -1, M1), 1
    half = z / 2
    zr = np.ones(len(z), dtype=complex)
    den = 1 - half ** P
    for _ in range(P):
        t = t * inv2 % M1
        zr = zr * half
        idx = (xi * t) % M1
        out += (zr / den)[:, None] * (np.exp(-2j * np.pi * c * idx / M1) * Phi[:, idx % M0])
    return out


def tower(thetas, nmax, q=3, c=1):
    z = np.exp(2j * np.pi * np.asarray(thetas, dtype=float))
    Phi = np.ones((len(z), 1), dtype=complex)
    out = []
    for n in range(nmax):
        Phi = level_up(Phi, n, z, q, c)
        out.append(Phi)
    return out


def unit_max(Phi, q=3):
    M = Phi.shape[1]
    return np.abs(Phi[:, np.arange(M) % q != 0]).max(axis=1)


def pow2_table(M, L):
    pw = np.ones(1, dtype=np.int64)
    while len(pw) < L:
        pw = np.concatenate([pw, (pw * pow(2, len(pw), M)) % M])
    return pw[:L]


def fast_unit_max(thetas, nmax, q=3, budget=6_000_000):
    """max over unit xi of |Phi_n(theta, xi)| for n = 1..nmax; rows are levels.

    2 is a primitive root modulo q^m for q = 3, 5.  On the stratum
    xi = q^v 2^j the recursion is a cyclic convolution in j, done by FFT.
    theta is processed in chunks to bound memory."""
    thetas = np.asarray(thetas, dtype=float)
    g0 = q - 1
    chunk = max(1, budget // (g0 * q ** (nmax - 1)))
    out = np.zeros((nmax, len(thetas)))
    for lo in range(0, len(thetas), chunk):
        z = np.exp(2j * np.pi * thetas[lo:lo + chunk])
        A, phi0 = [], np.ones(len(z), dtype=complex)
        for n in range(nmax):
            new = []
            for v in range(n + 1):
                m = n + 1 - v
                M, L = q ** m, g0 * q ** (m - 1)
                ph = np.exp(-2j * np.pi * pow2_table(M, L) / M)
                prev = np.tile(A[v], (1, q)) if v <= n - 1 else np.repeat(phi0[:, None], L, axis=1)
                r = np.arange(L)
                r[0] = L
                w = (z[:, None] / 2) ** r[None, :] / (1 - (z[:, None] / 2) ** L)
                new.append(np.fft.ifft(np.fft.fft(ph[None, :] * prev, axis=1)
                                       * np.fft.fft(w, axis=1), axis=1))
            A, phi0 = new, phi0 * z / (2 - z)
            out[n, lo:lo + chunk] = np.abs(A[0]).max(axis=1)
    return out


def sup_theta(nmax, T, q=3):
    """U_n = max over unit xi at theta = 0; W_n = sup over theta as well.
    |Phi_n(-theta, -xi)| = |Phi_n(theta, xi)|, so theta in [0, 1/2] suffices."""
    th = np.arange(T // 2 + 1) / T
    vals = fast_unit_max(th, nmax, q)
    U = [vals[n][0] for n in range(nmax)]
    W = [vals[n].max() for n in range(nmax)]
    arg = [th[vals[n].argmax()] for n in range(nmax)]
    for width in (1.0 / T, 0.1 / T):
        for n in range(nmax):
            loc = arg[n] + np.linspace(-width, width, 11)
            m = fast_unit_max(loc, n + 1, q)[n]
            if m.max() > W[n]:
                W[n], arg[n] = m.max(), abs(loc[m.argmax()])
    return U, W, arg


# ------------------------------------------------------ F1  the recursion

def f1_recursion():
    print("F1  the exact recursion against a published table and a direct sum")
    lev = tower([0.0, 0.137, 0.5], 3)
    # Tao, after Lemma 1.12: Syrac(Z/9) has law (0, 8, 16, 0, 11, 4, 0, 2, 22)/63
    law = list(np.fft.ifft(lev[1][0]).real * 63)
    check(np.allclose(law, [0, 8, 16, 0, 11, 4, 0, 2, 22], atol=1e-9), "law modulo 9")
    print("    law of the offset modulo 9, times 63:", [int(round(v)) for v in law])
    A, M = 44, 27
    inv = [pow(2, -a, M) for a in range(3 * A + 1)]
    for row, theta in enumerate([0.0, 0.137, 0.5]):
        z = np.exp(2j * np.pi * theta)
        direct = np.zeros(M, dtype=complex)
        for a1, a2, a3 in itertools.product(range(1, A + 1), repeat=3):
            x = (inv[a3] + 3 * inv[a2 + a3] + 9 * inv[a1 + a2 + a3]) % M
            direct[x] += (z / 2) ** (a1 + a2 + a3)
        ft = np.array([np.sum(direct * np.exp(-2j * np.pi * xi * np.arange(M) / M))
                       for xi in range(M)])
        err = np.abs(ft - lev[2][row]).max()
        check(err < 1e-9, "direct sum at theta = %.3f, error %.1e" % (theta, err))
    print("    direct sum over a in [1, 44]^3 agrees at theta = 0, 0.137, 0.5")
    th = [0.0, 0.137, 0.5, 0.8361, 0.0583]
    slow = tower(th, 6)
    fast = fast_unit_max(th, 6)
    d = max(np.abs(unit_max(slow[n]) - fast[n]).max() for n in range(6))
    check(d < 1e-12, "FFT evaluation against the direct recursion, %.1e" % d)
    neg = fast_unit_max([1 - t for t in th], 6)
    check(np.abs(neg - fast).max() < 1e-12, "symmetry theta -> -theta")
    print("    FFT evaluation agrees with the direct recursion for n <= 6 (%.1e)" % d)


# --------------------------------------------- F2  twisted against untwisted

def f2_decay(nmax=14):
    print("F2  U_n (theta = 0) and W_n (supremum over theta), unit frequencies")
    U, W, arg = sup_theta(nmax, 120)
    for n in range(nmax):
        r = "" if n == 0 else "  ratios %.3f %.3f" % (U[n] / U[n - 1], W[n] / W[n - 1])
        print("    n = %2d  U = %.6f  W = %.6f  at theta = %.4f  W/U = %.3f%s"
              % (n + 1, U[n], W[n], arg[n], W[n] / U[n], r))
    for n in range(1, nmax):
        check(U[n] < U[n - 1], "U decreasing at n = %d" % (n + 1))
        check(W[n] < W[n - 1], "W decreasing at n = %d" % (n + 1))
        check(W[n] / W[n - 1] < 0.93, "twisted ratio below 0.93 at n = %d" % (n + 1))
    # Two readings were tried and both failed on the wider sweep: "W/U -> 1"
    # (from n <= 6) and "W/U increases from n = 9" (from n <= 13).  What the
    # data support is only a band.
    check(W[5] / U[5] < 1.03, "W/U near 1 at n = 6")
    check(W[nmax - 1] / U[nmax - 1] > 1.3, "W/U above 1.3 at the last level")
    check(all(1.0 <= W[n] / U[n] < 1.6 for n in range(nmax)), "W/U stays in [1, 1.6)")
    check(all(0.75 < U[n] / U[n - 1] < 0.93 and 0.75 < W[n] / W[n - 1] < 0.93
              for n in range(6, nmax)), "both ratios in (0.75, 0.93) for n >= 7")
    return U, W


# ---------------------------------------- F3  the twist factors out of kernels

def kernels(m, N, q=3, smax=96):
    """K_m(s, xi) = sum over 0 < t_1 < ... < t_(m-1) < s of
    e(-xi sum_i q^(i-1) 2^(-t_i) / q^N), for unit xi; shape (units, smax+1)."""
    M = q ** N
    xi = np.arange(M)
    xi = xi[xi % q != 0]
    inv2, t, tt = pow(2, -1, M), 1, [1]
    for _ in range(smax):
        t = t * inv2 % M
        tt.append(t)
    tt = np.array(tt, dtype=np.int64)
    P = np.ones((len(xi), smax + 1), dtype=complex)
    P[:, 0] = 0
    for i in range(1, m):
        ph = np.exp(-2j * np.pi * ((q ** (i - 1) * xi[:, None] * tt[None, :]) % M) / M)
        cs = np.cumsum(ph * P, axis=1)
        P = np.zeros_like(P)
        P[:, 1:] = cs[:, :-1]
    return xi, tt, P


def f3_factorisation():
    print("F3  block identity: Phi_N = sum_s (z/2)^s K_m(s) e(.) Phi_(N-m), K_m free of theta")
    worst = 0.0
    for N, m in ((4, 2), (5, 2), (5, 3), (6, 3), (6, 4)):
        thetas = [0.0, 0.137, 0.5, 0.8361]
        lev = tower(thetas, N)
        xi, tt, K = kernels(m, N)
        M, M0 = 3 ** N, 3 ** (N - m)
        s = np.arange(K.shape[1])
        for row, theta in enumerate(thetas):
            z = np.exp(2j * np.pi * theta)
            eta = (xi[:, None] * tt[None, :]) % M                 # xi 2^-s
            last = np.exp(-2j * np.pi * ((3 ** (m - 1) * eta) % M) / M)
            rhs = (((z / 2) ** s)[None, :] * K * last * lev[N - m - 1][row][eta % M0]).sum(axis=1)
            err = np.abs(rhs - lev[N - 1][row][xi]).max()
            worst = max(worst, err)
            check(err < 1e-10, "block identity N = %d m = %d theta = %.3f" % (N, m, theta))
    print("    five (N, m) pairs, four theta each: worst error %.1e" % worst)


def f4_contraction(W):
    print("F4  fixed-depth constants rho_m(N) = max_xi sum_s 2^-s |K_m(s, xi)|")
    table = {}
    for m in (2, 3, 4, 6):
        row = []
        for N in range(max(m, 2), 9):
            xi, tt, K = kernels(m, N)
            w = 0.5 ** np.arange(K.shape[1])
            val = (np.abs(K) * w[None, :]).sum(axis=1)
            j = val.argmax()
            table[(m, N)] = (val.max(), int(xi[j]))
            row.append("%.4f (xi = %d)" % (val.max(), xi[j]))
            check(val.max() < 1.0, "rho below 1")
            if N - m >= 1:
                check(W[N - 1] <= val.max() * W[N - m - 1] + 1e-9,
                      "W_N <= rho_m(N) W_(N-m) at N = %d m = %d" % (N, m))
        print("    m = %d, N = %d..8:  %s" % (m, max(m, 2), "   ".join(row)))
    for m in (2, 3, 4):
        vals = [table[(m, N)][0] for N in range(5, 9)]
        check(all(b > a for a, b in zip(vals, vals[1:])), "rho_%d increasing in N" % m)
    check(table[(2, 8)][0] > 0.99, "rho_2(8) above 0.99")
    check(table[(2, 8)][1] == 512 and table[(3, 8)][1] == 512, "worst frequency is a power of 2")
    # the mechanism: at xi = 2^K all phases xi 2^-t / 3^N with t <= K are near 0
    N = 8
    xi, tt, K = kernels(2, N)
    row = K[list(xi).index(512)]
    check(abs(abs(row[8]) - 7) < 0.6, "seven aligned terms at s = 8 for xi = 512")
    print("    at xi = 512, N = 8: |K_2(8)| = %.3f of 7 terms" % abs(row[8]))


# --------------------------------------------------------------- F5  siblings

def f5_siblings(U, W):
    print("F5  3x-1 and 5x+1")
    th = np.arange(60) / 60
    a = tower(th, 6, 3, 1)
    b = tower(th, 6, 3, -1)
    for n in range(6):
        d = np.abs(unit_max(a[n]) - unit_max(b[n])).max()
        check(d < 1e-12, "3x-1 has the same moduli at n = %d" % (n + 1))
    print("    3x-1: unit maxima identical to 3x+1 at all 60 theta, n = 1..6")
    slow5 = tower([0.0, 0.3], 4, 5, 1)
    fast5 = fast_unit_max([0.0, 0.3], 4, q=5)
    d = max(np.abs(unit_max(slow5[n], 5) - fast5[n]).max() for n in range(4))
    check(d < 1e-12, "5x+1 FFT evaluation against the direct recursion")
    U5, W5, _ = sup_theta(8, 60, q=5)
    print("    5x+1: U_n = %s" % " ".join("%.4f" % v for v in U5))
    print("          W_n = %s" % " ".join("%.4f" % v for v in W5))
    for n in range(1, 8):
        check(U5[n] < U5[n - 1] and W5[n] < W5[n - 1], "5x+1 decreasing at n = %d" % (n + 1))


def main():
    t0 = time.time()
    f1_recursion()
    U, W = f2_decay()
    f3_factorisation()
    f4_contraction(W)
    f5_siblings(U, W)
    verdict = "TWIST_FACTORS_OUT_NO_FIXED_DEPTH_CONTRACTION" if errors == 0 else "CHECKS_FAILED"
    print("checks = %d   total_errors = %d   %.1f s" % (checks, errors, time.time() - t0))
    print("VERDICT:", verdict)
    return 0 if errors == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
