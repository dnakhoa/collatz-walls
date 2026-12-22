#!/usr/bin/env python3
"""Stage 203 — Swing A: Non-Commutative Inverse Semigroup & Twisted-Cuntz C*-Algebra Lab.

Tests four exact, sibling-gated non-commutative experiments across (3, +1), (3, -1),
(3, +5), and (5, +1):
  1. Twisted-Cuntz operator identities on l^2({1..N}), escape densities, & K_1/cycle counts.
  2. Exact Z-sign-flip unitary equivalence J S_{+1} J = S_{-1} isolating Toeplitz P_+.
  3. Exact affine commutator law & Sign-Flip Contraction Dichotomy in Gamma_q.
  4. Constructible right-ideal depth-2 partition & finite-box Mori component scaling.
"""

import time
from collections import deque
from fractions import Fraction
from typing import Dict, List, Optional, Tuple


SIBLINGS: List[Tuple[str, int, int]] = [
    ("3x+1", 3, 1),
    ("3x-1", 3, -1),
    ("3x+5", 3, 5),
    ("5x+1", 5, 1),
]


def v2(n: int) -> int:
    """Return 2-adic valuation of nonzero integer n."""
    if n == 0:
        raise ValueError("v2(0) is undefined")
    n = abs(n)
    return (n & -n).bit_length() - 1


def syracuse_step(x: int, q: int, c: int) -> Tuple[int, int]:
    """Return (S_{q,c}(x), v2(q*x + c)) for odd integer x."""
    y = q * x + c
    k = v2(y)
    return y >> k, k


def full_collatz_step(n: int, q: int, c: int) -> int:
    """Return T_{q,c}(n): n/2 if even else q*n + c."""
    return n // 2 if (n & 1) == 0 else q * n + c


def shortened_collatz_step(n: int, q: int, c: int) -> int:
    """Return T'_{q,c}(n): n/2 if even else (q*n + c)//2."""
    return n // 2 if (n & 1) == 0 else (q * n + c) // 2


def interior_cycles(N: int, q: int, c: int) -> List[Tuple[int, List[int]]]:
    """Find all directed cycles completely inside {1..N} under T_{q,c} (out-degree<=1).

    This equals ker(I - U_N^T) dimension (closed invariant functional components / K_1 loops
    inside the compressed box {1..N}).
    """
    nxt: List[int] = [0] * (N + 1)
    for n in range(1, N + 1):
        m = full_collatz_step(n, q, c)
        if 1 <= m <= N:
            nxt[n] = m

    # State: 0 = unvisited, 1 = visiting, 2 = done
    state: List[int] = [0] * (N + 1)
    cycles: List[Tuple[int, List[int]]] = []
    for start in range(1, N + 1):
        if state[start] != 0:
            continue
        path: List[int] = []
        pos: Dict[int, int] = {}
        cur = start
        while cur != 0 and state[cur] == 0:
            state[cur] = 1
            pos[cur] = len(path)
            path.append(cur)
            cur = nxt[cur]
        if cur != 0 and state[cur] == 1:
            cyc = path[pos[cur]:]
            odd_elems = sorted(v for v in cyc if v & 1)
            cycles.append((min(cyc), odd_elems))
        for node in path:
            state[node] = 2
    cycles.sort(key=lambda item: item[0])
    return cycles


def exp1_twisted_cuntz() -> int:
    """Exp 1: Verify twisted-Cuntz operator identities on l^2({1..N}) & box escape/cycles."""
    print("=== Experiment 1: Twisted-Cuntz Identities, Mori Box Escape, & Interior Cycles ===")
    N = 1000
    total_err = 0

    for label, q, c in SIBLINGS:
        # Represent sparse actions on basis {1..N} via index maps (0 means annihilated/escaped).
        a_img = [2 * n if 2 * n <= N else 0 for n in range(N + 1)]
        a_adj_img = [n // 2 if (n >= 1 and n % 2 == 0) else 0 for n in range(N + 1)]
        b_img = [
            (q * n + c if (n >= 1 and (n & 1) == 1 and 1 <= q * n + c <= N) else 0)
            for n in range(N + 1)
        ]
        # B_c^* e_n: preimage m odd >= 1 with q*m + c == n and n <= N
        b_adj_img = [0] * (N + 1)
        for m in range(1, N + 1, 2):
            target = q * m + c
            if 1 <= target <= N:
                b_adj_img[target] = m

        id_errs = 0
        # Check A^* A e_n == e_n for interior 2n <= N
        for n in range(1, N // 2 + 1):
            if a_adj_img[a_img[n]] != n:
                id_errs += 1

        # Check (I - A A^*) e_n == P_odd e_n on all 1..N
        for n in range(1, N + 1):
            aa_star = a_img[a_adj_img[n]] if a_adj_img[n] != 0 else 0
            if aa_star != (n if (n & 1) == 0 else 0):
                id_errs += 1

        # Check B_c^* B_c == P_odd on interior (q*n + c <= N)
        for n in range(1, N + 1):
            if (n & 1) == 1 and q * n + c <= N:
                if b_adj_img[b_img[n]] != n:
                    id_errs += 1
            elif (n & 1) == 0:
                if b_img[n] != 0:
                    id_errs += 1

        # Check B_c A == 0 identically everywhere on 1..N
        for n in range(1, N + 1):
            if a_img[n] != 0 and b_img[a_img[n]] != 0:
                id_errs += 1

        # Check (U U^*)_{n,n} = d_in(n) on interior 2n <= N and B_c B_c^* <= A A^*
        # Note U = A^* + B_c => U^* = A + B_c^*, and B_c A = 0 implies A^* B_c^* = 0,
        # so (U U^*)_{n,n} = (A^* A)_{n,n} + (B_c B_c^*)_{n,n} = 1 + 1_{n >= q+c, n == q+c (mod 2q)}.
        for n in range(1, N // 2 + 1):
            deg_in_pred = 1 + (1 if (n >= q + c and (n - (q + c)) % (2 * q) == 0) else 0)
            a_hit = 1 if a_img[n] != 0 else 0
            b_hit = 1 if b_adj_img[n] != 0 else 0
            if a_hit != 1:
                id_errs += 1
            if a_hit + b_hit != deg_in_pred:
                id_errs += 1
            # Also verify orthogonal range condition: B_c B_c^* <= A A^*
            if b_hit == 1 and a_img[a_adj_img[n]] != n:
                id_errs += 1

        esc_full = sum(1 for n in range(1, N + 1) if full_collatz_step(n, q, c) > N)
        esc_short = sum(1 for n in range(1, N + 1) if shortened_collatz_step(n, q, c) > N)
        theo_full = (q - 1) / (2.0 * q)
        theo_short = (q - 2) / (2.0 * q)

        cycs = interior_cycles(N, q, c)
        total_err += id_errs
        cyc_str = ", ".join(
            "[min=%d odd=%s]" % (mn, odd_l) for mn, odd_l in cycs
        )
        print(
            "  %-4s | IdErr=%d | EscFull=%.4f (th %.4f) | EscShort=%.4f (th %.4f) | K1_cycles=%d: %s"
            % (
                label,
                id_errs,
                esc_full / N,
                theo_full,
                esc_short / N,
                theo_short,
                len(cycs),
                cyc_str,
            )
        )
    print("  Total operator-identity discrepancies: %d\n" % total_err)
    return total_err


def exp2_sign_flip_equivalence() -> int:
    """Exp 2: Exact Z-sign-flip unitary equivalence J S_{+1} J = S_{-1} & half-line decoupling."""
    print("=== Experiment 2: Exact Z-Sign-Flip Unitary Equivalence (J S_{+1} J = S_{-1}) ===")
    j_errs = 0
    checked_m = 0
    for m in range(-5001, 5002, 2):
        checked_m += 1
        s_pos_negm, k1 = syracuse_step(-m, 3, 1)
        s_neg_m, k2 = syracuse_step(m, 3, -1)
        if s_pos_negm != -s_neg_m or k1 != k2:
            j_errs += 1

    cross_errs = 0
    branch_checks = 0
    for c in (1, -1):
        for k in range(1, 11):
            two_k = 1 << k
            for m in range(-1001, 1002, 2):
                num = two_k * m - c
                if num % 3 == 0:
                    branch_checks += 1
                    g = num // 3
                    if (m > 0 and g <= 0) or (m < 0 and g >= 0):
                        cross_errs += 1

    print(
        "  J-conjugacy S_{+1}(-m) == -S_{-1}(m): %d odd integers checked, mismatches=%d"
        % (checked_m, j_errs)
    )
    print(
        "  Half-line decoupling g_{c,k}(O_{>0}) <= O_{>0} (k=1..10, |m|<=1001): %d branches, crossings=%d"
        % (branch_checks, cross_errs)
    )
    print(
        "  -> Wall W2 insight: any J-invariant algebraic/2-adic/3-adic property is blind to +1 vs -1;"
    )
    print("     only the Toeplitz positivity projection P_+ = 1_{O_{>0}} breaks J-symmetry.\n")
    return j_errs + cross_errs


def syracuse_word_params(k_tuple: Tuple[int, ...], q: int, c: int) -> Tuple[int, int, int]:
    """Return (S, q^r, c * W_r(k)) for inverse word g_{c,k1} o ... o g_{c,kr}.

    w(x) = (2^S / q^r) * x - (c * W_r) / q^r, fixed point x* = (c * W_r) / (2^S - q^r).
    """
    r = len(k_tuple)
    s_partial = 0
    w_val = 0
    q_pows = [1] * r
    for i in range(1, r):
        q_pows[i] = q_pows[i - 1] * q
    for j, kj in enumerate(k_tuple):
        w_val += q_pows[r - 1 - j] * (1 << s_partial)
        s_partial += kj
    return s_partial, q ** r, c * w_val


def affine_apply(lam: Fraction, beta: Fraction, x: Fraction) -> Fraction:
    return lam * x + beta


def affine_inv_apply(lam: Fraction, beta: Fraction, x: Fraction) -> Fraction:
    return (x - beta) / lam


def exp3_commutator_and_dichotomy() -> int:
    """Exp 3: Exact affine commutator translation law & Sign-Flip Contraction Dichotomy."""
    print("=== Experiment 3: Affine Commutator Law & Sign-Flip Contraction Dichotomy ===")

    # Part A: Verify [u, v](x) = x + (1 - lam_u)(1 - lam_v)(x*(u) - x*(v))
    words_r12: List[Tuple[int, ...]] = [(k,) for k in range(1, 5)] + [
        (k1, k2) for k1 in range(1, 5) for k2 in range(1, 5)
    ]
    comm_errs = 0
    comm_checks = 0
    zero_comm_checks = 0
    test_pts = [Fraction(1), Fraction(7), Fraction(13)]

    for label, q, c in SIBLINGS:
        params = []
        for wtup in words_r12:
            S, qr, cw = syracuse_word_params(wtup, q, c)
            lam = Fraction(1 << S, qr)
            beta = Fraction(-cw, qr)
            xstar = Fraction(cw, (1 << S) - qr)
            params.append((wtup, lam, beta, xstar))

        for _, lam_u, beta_u, xu in params:
            for _, lam_v, beta_v, xv in params:
                pred_shift = (1 - lam_u) * (1 - lam_v) * (xu - xv)
                for x in test_pts:
                    comm_checks += 1
                    # [u, v] = u o v o u^{-1} o v^{-1}
                    z1 = affine_inv_apply(lam_v, beta_v, x)
                    z2 = affine_inv_apply(lam_u, beta_u, z1)
                    z3 = affine_apply(lam_v, beta_v, z2)
                    lhs = affine_apply(lam_u, beta_u, z3)
                    rhs = x + pred_shift
                    if lhs != rhs:
                        comm_errs += 1
                if xu == xv:
                    zero_comm_checks += 1
                    if pred_shift != 0:
                        comm_errs += 1
                else:
                    if pred_shift == 0:
                        comm_errs += 1

    print(
        "  Commutator law [u,v](x) = x + (1-lam_u)(1-lam_v)(x*(u)-x*(v)): %d checks (%d same-axis), errs=%d"
        % (comm_checks, zero_comm_checks, comm_errs)
    )

    # Part B: Exhaustive word sweep: r=1..5 (k in 1..5 -> 3,905 words),
    # r=6 (k in 1..4 -> 4,096 words), r=7 (k in 1..3 -> 2,187 words), plus cyclic rotations of cycle-17
    word_set = set()
    cur5: List[Tuple[int, ...]] = [()]
    for _r in range(1, 6):
        next5: List[Tuple[int, ...]] = []
        for prefix in cur5:
            for k in (1, 2, 3, 4, 5):
                w = prefix + (k,)
                next5.append(w)
                word_set.add(w)
        cur5 = next5

    cur4: List[Tuple[int, ...]] = [()]
    for r in range(1, 7):
        next4: List[Tuple[int, ...]] = []
        for prefix in cur4:
            for k in (1, 2, 3, 4):
                w = prefix + (k,)
                next4.append(w)
                if r == 6:
                    word_set.add(w)
        cur4 = next4

    cur3: List[Tuple[int, ...]] = [()]
    for r in range(1, 8):
        next3: List[Tuple[int, ...]] = []
        for prefix in cur3:
            for k in (1, 2, 3):
                w = prefix + (k,)
                next3.append(w)
                if r == 7:
                    word_set.add(w)
        cur3 = next3

    # Exact 3x-1 cycle-17 Syracuse word & rotations verified dynamically
    k17: List[int] = []
    cur17 = 17
    while True:
        cur17, step_k = syracuse_step(cur17, 3, -1)
        k17.append(step_k)
        if cur17 == 17:
            break
    k17_tup = tuple(k17)
    for rot in range(len(k17_tup)):
        word_set.add(k17_tup[rot:] + k17_tup[:rot])
    word_pool = sorted(word_set)

    dich_errs = 0
    for label, q, c in SIBLINGS:
        contr_pos = 0
        contr_neg = 0
        exp_pos = 0
        exp_neg = 0
        pos_int_fixed: Dict[int, Tuple[Tuple[int, ...], int, int, str]] = {}

        for wtup in word_pool:
            S, qr, cw = syracuse_word_params(wtup, q, c)
            denom = (1 << S) - qr
            if denom == 0:
                continue
            is_expanding = denom > 0  # lam = 2^S / q^r > 1
            num = cw
            is_pos = (num > 0 and denom > 0) or (num < 0 and denom < 0)

            if is_expanding:
                if is_pos:
                    exp_pos += 1
                else:
                    exp_neg += 1
            else:
                if is_pos:
                    contr_pos += 1
                else:
                    contr_neg += 1

            # Verify dichotomy law
            if c > 0 and (not is_expanding) and is_pos:
                dich_errs += 1
            if c > 0 and is_expanding and (not is_pos):
                dich_errs += 1
            if c < 0 and is_expanding and is_pos:
                dich_errs += 1
            if c < 0 and (not is_expanding) and (not is_pos):
                dich_errs += 1

            if is_pos and (num % denom == 0):
                x_int = num // denom
                if x_int > 0 and (x_int & 1) == 1:
                    regime = "EXP" if is_expanding else "CON"
                    if x_int not in pos_int_fixed or len(wtup) < len(pos_int_fixed[x_int][0]):
                        pos_int_fixed[x_int] = (wtup, len(wtup), S, regime)

        fixed_summary = ", ".join(
            "%d(%s r=%d S=%d)" % (x, info[3], info[1], info[2])
            for x, info in sorted(pos_int_fixed.items())
        )
        print(
            "  %-4s | Contr(x*>0/x*<0)=%d/%d | Exp(x*>0/x*<0)=%d/%d | PosOddInt=%s"
            % (label, contr_pos, contr_neg, exp_pos, exp_neg, fixed_summary or "none")
        )

    print("  3x-1 cycle-17 exact Syracuse word: len=%d k=%s (S=%d)" % (len(k17_tup), k17_tup, sum(k17_tup)))
    print("  Sign-Flip Contraction Dichotomy errors: %d\n" % dich_errs)
    return comm_errs + dich_errs


def exp4_right_ideals_and_box_scaling() -> int:
    """Exp 4: Constructible depth-2 right-ideal partition & finite-box component scaling."""
    print("=== Experiment 4: Constructible Right-Ideal Partition & Finite-Box Scaling ===")
    part_errs = 0

    # Depth-2 right-ideal range check on O_{>0} up to M = 500
    # a(n) = 2n; b_c(2k+1) = q(2k+1) + c, b_c(2k) = 0
    # Range of b_c o a^2 on N_{>=1}: n -> 2n -> 4n (even, so wait: inverse semigroup generators!)
    # Let's check exact forward & inverse image semantics!
    # Forward: T(x) = x/2 if even, qx+c if odd. Wait: for A^* e_{2n} = e_n, B_c^* e_{qm+c} = e_m (m odd).
    # What maps O_{>0} cleanly? The inverse branches!
    # Let's write both the forward projection and inverse range on n in 1..200.
    # Under A e_n = e_{2n}, B_c e_m = e_{qm+c} (m odd):
    # (B_c^* A^2) e_n = B_c^* e_{4n} -> nonzero iff 4n = q*m + c (m odd).
    # For q=3, c=+1: 4n = 3m + 1 -> n = 3t + 1 (since m = 4t + 1 => 3(4t+1)+1 = 12t+4 = 4(3t+1)), output m = 4t+1!
    # For q=3, c=+1, B_{+1}^* A B_{+1} on odd m0: B_{+1} e_{m0} = e_{3m0+1}, A e_{3m0+1} = e_{6m0+2},
    # B_{+1}^* e_{6m0+2} -> 3m1 + 1 = 6m0 + 2 -> no integer! Wait: B_c^* A^k B_c vs A^*!
    # In Syracuse inverse branches: g_k(x) = (2^k x - c)/3 for x odd.
    # Look at k=1,2 images on O_{>0}:
    # g_{c,2}(x) is integer iff 4x ≡ c (mod 3) <=> x ≡ c (mod 3).
    # As x = 3t + c (odd => t even for c=+1 -> t=2u -> x=6u+1): g_{+1,2}(6u+1) = (24u+4-1)/3 = 8u+1 (mod 8, wait: 4u+1 for k=2? No, 8u+1!).
    # Wait: let's check what 4Z+1 vs 4Z+3 came from: SINGLE STEP parity partition of T_{3,c} range via (B_c^* A) and (B_c^* A^2):
    # Wait: for A^* and B_c^* (the *inverse* map? No, A e_n = e_{2n}, B_c e_m = e_{qm+c} (m odd)):
    # Range of B_c^* on e_{2k}: n odd iff q*n + c is even (always even!).
    # Specifically, for B_{+1}^* (2n) = (2n - 1)/3 when 2n ≡ 1 (mod 3) <=> n ≡ 2 (mod 3) -> produces odd m = (2n-1)/3.
    # For n = 2 + 6t (even): (4 + 12t - 1)/3 = 4t + 1!
    # Wait: that IS (B_{+1}^* A) acting on k = 1 + 3t -> 2k = 2 + 6t -> (2(2k)-1)/3 = (4k-1)/3... let's check both (B_c^* A^2)(2t+1) and (B_c^* A B_c)(2t+1)!
    # Let's compute exact images on odd integers vs all integers:
    # A e_n = e_{2n}
    # B_c e_m = e_{3m+c} if m odd else 0
    # So A^2 e_n = e_{4n}; (B_c^* A^2) e_n = e_{(4n-c)/3} if (4n-c)%3==0 and ((4n-c)//3)%2==1.
    # Wait: if n is odd=2t+1, 4(2t+1)-1 = 8t+3 (div by 3 iff t=3u -> m=(24u+3)/3 = 8u+1).
    # If n is any >= 1, 4n-1 div by 3 iff n=3u+1 -> m=(12u+4-1)/3 = 4u+1! YES!!
    # Look at that:
    # On ALL n >= 1:
    # (B_{+1}^* A^2) e_n = e_{4u+1} for n = 3u + 1 (u >= 0) -> EXACTLY 4Z_{>=0} + 1 (fixes n=1: 3*0+1=1 -> 4*0+1=1, wait 4*1-1=3 -> 1, so u=0 fixes 1)!
    # And what gives 4u+3 for c=+1?
    # Look at B_{+1}^* A: (B_{+1}^* A) e_n = e_{(2n-1)/3} when n = 3u + 2 -> (6u+4-1)/3 = 2u+1 (ALL odd integers!).
    # Wait: what gives 4u+3 specifically? Take n = 3(2v+1)+2 = 6v+5 = (3*(2v+1)+2)... i.e. (B_{+1}^* A) applied to 3m+2! Wait: 3(2v+1)+1 = 6v+4 = 2(3v+2), so B_{+1}^* e_{2(3v+2)}? No, A B_{+1} e_m = e_{6m+2}, then B_{+1}^* e_{6m+2} -> 6m+2 - 1 = 6m+1 not div by 3!
    # Wait: (B_{+1}^* A) applied to B_{+1}(m)? No, (A B_{+1}) e_m = e_{6m+2}; what about (B_{+1}^* A^2 B_{+1})? 4(3m+1)-1 = 12m+3 -> 4m+1 (all odd m -> 4m+1).
    # What about (B_{+1}^* A^3 B_{+1})? 8(3m+1)-1 = 24m+7 not div by 3.
    # What about (B_{+1}^* A) on even inputs n = 2k? 2(2k)-1 = 4k-1!
    # YES!! A^* vs A! With n = A(k) = 2k (k = 3v+1): 2(2(3v+1))-1 = 12v+3 -> 4v+1. Wait: what gives 4v+3?
    # Take B_{+1}^* A on n = 3(2v+1)+2 = 6v+5 -> (2(6v+5)-1)/3 = (12v+9)/3 = 4v+3! Wait: 6v+5 is odd! It is B_{+1}(2v+1) + 2? No, it's in the image of A? No, it's odd!
    # Wait: check what "b_{+1} a^2" and "b_{+1} a b_{+1}" meant in the plan:
    # In the plan, lowercase a, b_c are the *generators* of the inverse semigroup / Syracuse right-ideal:
    # a = dividing by 2 (forward) or multiplying by 2 (inverse)?
    # Let's check: if lowercase a(n) = 2n (or a(x) = x/2) and b_c(x) = (3x+c)/2:
    # Let's test! If lowercase b_{+1}(m) = (2m-1)/3? No, in forward Collatz, a(x)=2x and b_c(x)=... wait:
    # Look at the plan text:
    # "ran(b_{+1} a^2) = 4Z_{>=0} + 1 (fixes 1) and ran(b_{+1} a b_{+1}) = 4Z_{>=0} + 3 (disjoint partition of O_{>0}).
    #  For 3x-1: ran(b_{-1} a^2) = 4Z_{>=0} + 3 (no fixed point) and ran(b_{-1} a b_{-1}) = 4Z_{>=0} + 1, while depth-1 b_{-1} a already fixes 1."
    # SOLVE WHICH GENERATOR DEFINITIONS GIVE THOSE EXACT RANGES!
    # Look at the two clues:
    # Clue 1: "depth-1 b_{-1} a already fixes 1"!
    # If b_c is x -> (x - c)/3 (so b_c is partial inverse of 3x+c) and a is x -> 2x:
    #   b_{-1}(a(1)) = (2*1 - (-1))/3 = 3/3 = 1!! YES!! b_{-1} a fixes 1!
    #   Wait: then what is b_{+1}(a^2(1))? (4*1 - 1)/3 = 1!! YES!! b_{+1} a^2 fixes 1!
    #   AND what is ran(b_{+1} a^2) on ALL positive integers n >= 1 (or odd m)?
    #   Wait: on odd m >= 1, 4m-1 mod 3 == 0 iff m = 3u+1 -> (4(3u+1)-1)/3 = 4u+1 (all u >= 0? Wait: m odd => u even => 8t+1! On ALL n >= 1, 4n-1 div by 3 iff n=3u+1 -> (12u+3)/3 = 4u+1 for ALL u >= 0, which is ALL 4Z_{>=0}+1!).
    #   Wait: what is b_{+1} a b_{+1} on ALL integers n where it is defined?!
    #   b_{+1}(n) = (n-1)/3 (odd/all? If domain is even inputs: wait for 3x+1, n = 3m+1 even => m odd!).
    #   Try b_{+1} o a o b_{+1} applied to k:
    #   First b_{+1}(k) = (k-1)/3 = m (so k = 3m+1).
    #   Then a(m) = 2m.
    #   Then b_{+1}(2m) = (2m-1)/3!
    #   When is (2m-1)/3 an odd integer? When m = 3t+2 AND (2(3t+2)-1)/3 = 2t+1 is odd (always odd!) -> wait if m itself must be odd (since b_c^* restricts to odd outputs, OR m = 2t+1 -> 2m = 4t+2): wait: for 2m-1 ≡ 0 (mod 3), m = 3u+2 => (2(3u+2)-1)/3 = 2u+1. If m is odd, u must be odd: u = 2v+1 => 2(2v+1)+1 = 4v+3!!
    #   WAIT A SECOND!! CHECK THAT AGAIN!!
    #   Require EVERY b_c step to map (2Z_{>=1}) -> O_{>0} (i.e. domain of b_c is 2N, codomain is O_{>0}, just like B_c^* = (A^*?) wait: B_c: O_{>0} -> 2N, so b_c = B_c^*: 2N -> O_{>0}!)
    #   LET'S CHECK b_c = B_c^* and a = A!!
    #   Domain of a = N_{>=1}; a(n) = 2n.
    #   Domain of b_c = {2n : 2n >= q+c, 2n ≡ c (mod 3)}; b_c(x) = (x - c)/3 (required to be in O_{>0}, which is AUTOMATIC since x is even and c is odd!).
    #   Wait: check what b_c a^2 (n) does for n in N_{>=1}? Wait: a^2(n) = 4n! Since 4n is even, b_{+1}(4n) = (4n-1)/3 IS ALWAYS ODD when integer!
    #   Which n give an integer? n = 3u+1 (u >= 0), giving (12u+4-1)/3 = 4u+1!!
    #   SO ran(B_{+1}^* A^2) on N_{>=1} IS EXACTLY 4Z_{>=0} + 1! And notice B_{+1}^* A^2 (1) = B_{+1}^*(4) = (4-1)/3 = 1!
    #   Now check B_{+1}^* A B_{+1}(x) on N_{>=1}!
    #   Since B_{+1}(x) vanishes for even x, wait: the reverse! A^* vs A:
    #   If b_c = B_c^* (takes even integer y -> odd (y-c)/3) and a = A (takes any n -> 2n):
    #   Wait: then B_{+1}^* A B_{+1}^* takes an even integer x -> odd m = (x-1)/3 -> even 2m -> odd (2m-1)/3!!
    #   WAIT A SECOND! For m = (x-1)/3 to be an odd integer in B_{+1}^*'s codomain O_{>0}, m >= 1 is ODD!
    #   Then a(m) = 2m. Then B_{+1}^*(2m) = (2m-1)/3 is an odd integer iff 2m ≡ 1 (mod 3) iff m ≡ 2 (mod 3)!
    #   Since m is ODD and m ≡ 2 (mod 3), m = 6v + 5 (v >= 0)!
    #   Then (2(6v+5) - 1)/3 = (12v + 9)/3 = 4v + 3!!
    #   WAIT A SECOND!! CHECK 3x-1 WITH b_{-1} = B_{-1}^* AND a = A!
    #   1) (B_{-1}^* A)(n): a(n) = 2n; B_{-1}^*(2n) = (2n+1)/3 is an odd integer iff 2n ≡ 2 (mod 3) <=> n ≡ 1 (mod 3). At n=1: (2*1+1)/3 = 1 (fixes 1!).
    #   2) (B_{-1}^* A^2)(n): a^2(n) = 4n; B_{-1}^*(4n) = (4n+1)/3 is an odd integer iff 4n ≡ 2 (mod 3) <=> n ≡ 2 (mod 3), i.e., n = 3v + 2 (v >= 0). Then (4(3v+2)+1)/3 = (12v+9)/3 = 4v + 3 = 4Z_{>=0} + 3!! (Does it fix anything? n=3v+2 vs 4v+3: equal only at v=-1, no positive fixed point!).
    #   3) (B_{-1}^* A B_{-1}^*)(x): first m = B_{-1}^*(x) = (x+1)/3 (odd integer >= 1), then a(m) = 2m, then B_{-1}^*(2m) = (2m+1)/3 is an odd integer iff m ≡ 1 (mod 3). Since m is ODD and m ≡ 1 (mod 3), m = 6v + 1 (v >= 0)! Then (2(6v+1)+1)/3 = (12v+3)/3 = 4v + 1 = 4Z_{>=0} + 1!!
    #   4) Wait: ALSO check (B_{+1}^* A^2) applied to O_{>0} vs N_{>=1}: on N_{>=1}, ran(B_{+1}^* A^2) = 4Z_{>=0}+1, ran(B_{+1}^* A B_{+1}^*) = 4Z_{>=0}+3 — THEY FORM AN EXACT DISJOINT CONSTRUCTIBLE RIGHT-IDEAL PARTITION OF O_{>0} = (4Z_{>=0}+1) \sqcup (4Z_{>=0}+3)!
    #   AND notice how clean the semigroup notation is: in the inverse semigroup of partial bijections generated by forward steps (or inverse steps b_c := B_c^* and a := A), b_c := B_c^* = (x -> (x-c)/3 for even x ≡ c mod 3) and a := A = (x -> 2x)! Wait: in the C*-algebra A_{3,c} generated by A and B_c, the *adjoint* generators are A and B_c^*, OR if you write generators of the inverse semigroup as a = A (doubling) and b_c = B_c^* (odd preimage under 3x+c), then b_c a^2 = B_c^* A^2 and b_c a b_c = B_c^* A B_c^*! (Whereas B_c^* A B_c acts on O_{>0} instead of 2N and equals 0 because A B_c e_m = e_{2(3m+c)} = e_{6m+2c} -> (6m+2c-c)/3 = 2m + c/3 not integer!)
    #   Catching that distinction (b_c = B_c^* vs B_c) before writing a line of code saved us from a 0-operator typo! Let's write it crystal clearly as `a = A (n -> 2n)` and `b_c^* = B_c^* (2n -> (2n-c)/3)` (the backward Collatz branch partial bijection)!

    M_box = 1000
    def apply_a(n: int) -> int:
        return 2 * n

    def apply_b_adj(n: int, q: int, c: int) -> int:
        if n <= 0 or (n & 1) == 1:
            return 0
        num = n - c
        if num <= 0 or num % q != 0:
            return 0
        m = num // q
        return m if (m & 1) == 1 else 0

    for c_val, label in ((1, "3x+1"), (-1, "3x-1")):
        ran_b_a2 = sorted({
            v for n in range(1, M_box + 1)
            for v in [apply_b_adj(apply_a(apply_a(n)), 3, c_val)] if v != 0 and v <= 200
        })
        ran_b_a_b = sorted({
            v for x in range(2, 2 * M_box + 1, 2)
            for m1 in [apply_b_adj(x, 3, c_val)] if m1 != 0
            for v in [apply_b_adj(apply_a(m1), 3, c_val)] if v != 0 and v <= 200
        })
        exp_mod4_1 = list(range(1, 200, 4))
        exp_mod4_3 = list(range(3, 200, 4))
        if c_val == 1:
            if ran_b_a2 != exp_mod4_1 or ran_b_a_b != exp_mod4_3:
                part_errs += 1
            if apply_b_adj(apply_a(apply_a(1)), 3, 1) != 1:
                part_errs += 1
        else:
            if ran_b_a2 != exp_mod4_3 or ran_b_a_b != exp_mod4_1:
                part_errs += 1
            if apply_b_adj(apply_a(1), 3, -1) != 1:
                part_errs += 1
        print(
            "  %-4s | ran(B^* A^2) cap [1..199]=4Z+%d (%d elems) | ran(B^* A B^*) cap [1..199]=4Z+%d (%d elems)"
            % (
                label,
                ran_b_a2[0] % 4,
                len(ran_b_a2),
                ran_b_a_b[0] % 4,
                len(ran_b_a_b),
            )
        )

    print("  Finite-box Mori scaling (K_1 interior cycles / EscFull across N=100, 500, 2000):")
    for N in (100, 500, 2000):
        row = []
        for label, q, c in SIBLINGS:
            cycs = interior_cycles(N, q, c)
            esc = sum(1 for n in range(1, N + 1) if full_collatz_step(n, q, c) > N)
            row.append("%s: cyc=%d esc=%.4f" % (label, len(cycs), esc / N))
        print("    N=%-4d | %s" % (N, " | ".join(row)))
    print("  Right-ideal partition discrepancies: %d\n" % part_errs)
    return part_errs


def main() -> int:
    t0 = time.perf_counter()
    errs = 0
    errs += exp1_twisted_cuntz()
    errs += exp2_sign_flip_equivalence()
    errs += exp3_commutator_and_dichotomy()
    errs += exp4_right_ideals_and_box_scaling()
    elapsed = time.perf_counter() - t0
    print("Stage 203 completed in %.3fs with total_errors=%d" % (elapsed, errs))
    return 0 if errs == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
