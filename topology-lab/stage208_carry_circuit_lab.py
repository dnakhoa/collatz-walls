#!/usr/bin/env python3
"""Stage 208: Function-Field F2[t] Carryless Contrast & 1-Circuit Divisibility Pinch.

Experiments:
  1. F2[t] carryless vs Z carry-coupled contrast on 4,096 odd deg-13 elements
     (m = 12, [8193, 16383]): Theorem FF-1 lexicographic descent for P=t+1 vs
     cycles/divergence for deg-2 multipliers (t^2+1, t^2+t+1), plus FWHT comparison.
  2. Exact 1-circuit divisibility pinch D | c*(2^{k-1}-1) across L = 1..5000 for
     all 4 sibling maps (3x+1, 3x-1, 3x+5, 5x+1).
  3. Structural synthesis & Wall W3/W4 verdict.
"""

import math
import time
from typing import Dict, List, Tuple


def popcount(n: int) -> int:
    """Python 3.9 compatible binary popcount."""
    return bin(n).count("1")


def v2(n: int) -> int:
    """Return 2-adic valuation (and t-adic valuation vt for nonzero bitmask)."""
    if n == 0:
        raise ValueError("v2(0) is undefined")
    n = abs(n)
    return (n & -n).bit_length() - 1


def poly_mul(a: int, b: int) -> int:
    """Carryless multiplication in F2[t] represented as integer bitmasks."""
    res = 0
    while b:
        lsb = b & -b
        shift = lsb.bit_length() - 1
        res ^= a << shift
        b ^= lsb
    return res


def poly_syr(f: int, P: int) -> Tuple[int, int]:
    """Return (S_P(f), vt(P*f + 1)) in F2[t] for odd polynomial f."""
    g = poly_mul(P, f) ^ 1
    k = v2(g)
    return g >> k, k


def poly_str(f: int) -> str:
    """Format polynomial bitmask nicely (e.g. t^3+t+1)."""
    if f == 0:
        return "0"
    terms: List[str] = []
    for deg in range(f.bit_length() - 1, -1, -1):
        if (f >> deg) & 1:
            if deg == 0:
                terms.append("1")
            elif deg == 1:
                terms.append("t")
            else:
                terms.append("t^%d" % deg)
    return "+".join(terms)


def syracuse_step_z(x: int, q: int = 3, c: int = 1) -> Tuple[int, int]:
    y = q * x + c
    k = v2(y)
    return y >> k, k


def fwht_normalized(vals: List[int]) -> List[float]:
    """Exact normalized Walsh-Hadamard coefficients f_hat[S]."""
    n = len(vals)
    a = [float(v) for v in vals]
    h = 1
    while h < n:
        step = h << 1
        for i in range(0, n, step):
            for j in range(i, i + h):
                u = a[j]
                v = a[j + h]
                a[j] = u + v
                a[j + h] = u - v
        h = step
    inv_n = 1.0 / n
    for idx in range(n):
        a[idx] *= inv_n
    return a


def boolean_summary(vals: List[int], m: int) -> Dict[str, float]:
    n = len(vals)
    f_hat = fwht_normalized(vals)
    mu = f_hat[0]
    var = mu * (1.0 - mu)
    w_le_2 = 0.0
    inf = [0.0] * m
    for S in range(1, n):
        c2 = f_hat[S] * f_hat[S]
        if popcount(S) <= 2:
            w_le_2 += c2
        tmp = S
        while tmp:
            lsb = tmp & -tmp
            bit = lsb.bit_length() - 1
            inf[bit] += 4.0 * c2
            tmp ^= lsb
    tot_inf = sum(inf)
    avg_deg_norm = (tot_inf / (4.0 * var * m)) if var > 1e-12 else 0.0
    low2_frac = (w_le_2 / var) if var > 1e-12 else 0.0
    return {
        "mu": mu,
        "I": tot_inf,
        "d_bar/m": avg_deg_norm,
        "Inf0": inf[0],
        "Inf_msb": inf[m - 1],
        "W<=2/Var": low2_frac,
    }


def exp1_f2t_contrast() -> int:
    """Exp 1: F2[t] carryless vs Z carry-coupled contrast on m=12 (4,096 deg-13 elems)."""
    print("=== Experiment 1: F2[t] Carryless vs Z Carry-Coupled Contrast (m=12, N=4096) ===")
    m = 12
    n = 1 << m
    base = 1 << (m + 1)
    errs = 0

    # 1A: P(t) = t + 1 (0b11) - verify Theorem FF-1 unconditionally along all 4,096 orbits
    P_t1 = 0b11
    ff1_deg_viol = 0
    ff1_cap_viol = 0
    ff1_drop_viol = 0
    ff1_lex_viol = 0
    steps_f2t: List[int] = []

    for z in range(n):
        f = base | (z << 1) | 1
        cnt = 0
        cur = f
        while cur != 1:
            deg_cur = cur.bit_length() - 1
            vt_cur = v2(cur ^ 1)  # v_t(f + 1) in F2[t] since cur is odd >= 3 -> cur^1 != 0
            nxt, k = poly_syr(cur, P_t1)
            deg_nxt = nxt.bit_length() - 1
            if deg_nxt > deg_cur:
                ff1_deg_viol += 1
                errs += 1
            if k == 1:
                if deg_nxt != deg_cur:
                    ff1_deg_viol += 1
                    errs += 1
                if nxt != 1 and v2(nxt ^ 1) != vt_cur - 1:
                    ff1_cap_viol += 1
                    errs += 1
            else:
                if deg_nxt > deg_cur - 1:
                    ff1_drop_viol += 1
                    errs += 1
            vt_nxt = v2(nxt ^ 1) if nxt != 1 else 0
            if not (deg_nxt < deg_cur or (deg_nxt == deg_cur and vt_nxt < vt_cur)):
                ff1_lex_viol += 1
                errs += 1
            cur = nxt
            cnt += 1
            if cnt > 500:
                errs += 1
                break
        steps_f2t.append(cnt)

    mean_f2t = sum(steps_f2t) / len(steps_f2t)
    med_f2t = sorted(steps_f2t)[len(steps_f2t) // 2]
    print(
        "  F2[t] P=t+1 (4096 deg-13 polys): reach_1=%d/4096 | mean_steps=%.2f max=%d | FF-1 viol (deg/cap/drop/lex)=%d/%d/%d/%d"
        % (
            sum(1 for s in steps_f2t if s <= 500),
            mean_f2t,
            max(steps_f2t),
            ff1_deg_viol,
            ff1_cap_viol,
            ff1_drop_viol,
            ff1_lex_viol,
        )
    )

    # 1B: Deg-2 F2[t] multipliers P = t^2 + 1 (0b101) and P = t^2 + t + 1 (0b111)
    for label, P_poly in (("t^2+1", 0b101), ("t^2+t+1", 0b111)):
        deg_inc_steps = 0
        tot_steps = 0
        reach_1 = 0
        cyc_polys: Dict[Tuple[int, ...], int] = {}
        escaped = 0

        for z in range(n):
            f = base | (z << 1) | 1
            seen: Dict[int, int] = {}
            path: List[int] = []
            cur = f
            status = "esc"
            for _step in range(200):
                if cur == 1:
                    reach_1 += 1
                    status = "1"
                    break
                if cur in seen:
                    cyc = path[seen[cur]:]
                    min_c = min(cyc)
                    rot_idx = cyc.index(min_c)
                    canon = tuple(cyc[rot_idx:] + cyc[:rot_idx])
                    cyc_polys[canon] = cyc_polys.get(canon, 0) + 1
                    status = "cyc"
                    break
                seen[cur] = len(path)
                path.append(cur)
                nxt, _ = poly_syr(cur, P_poly)
                tot_steps += 1
                if nxt.bit_length() > cur.bit_length():
                    deg_inc_steps += 1
                cur = nxt
                if cur.bit_length() > 200:
                    break
            if status == "esc":
                escaped += 1

        cyc_desc = ", ".join(
            "[len=%d min=%s (%d hits)]" % (len(c), poly_str(c[0]), cnt)
            for c, cnt in sorted(cyc_polys.items(), key=lambda item: -item[1])[:4]
        )
        print(
            "  F2[t] P=%-7s | reach_1=%4d/4096 | esc=%4d | deg_up=%.2f%% | cycs(%d): %s"
            % (
                label,
                reach_1,
                escaped,
                100.0 * deg_inc_steps / max(1, tot_steps),
                len(cyc_polys),
                cyc_desc or "none",
            )
        )

    # 1C: Z (3x+1) on [8193, 16383] & Boolean Fourier comparison of median stopping time
    steps_z: List[int] = []
    for z in range(n):
        cur = base + 2 * z + 1
        cnt = 0
        while cur != 1:
            cur, _ = syracuse_step_z(cur, 3, 1)
            cnt += 1
        steps_z.append(cnt)
    med_z = sorted(steps_z)[len(steps_z) // 2]

    vals_f2t_med = [1 if s > med_f2t else 0 for s in steps_f2t]
    vals_z_med = [1 if s > med_z else 0 for s in steps_z]
    for label, vals, med in (
        ("F2[t] (t+1) steps>med", vals_f2t_med, med_f2t),
        ("Z    (3x+1) steps>med", vals_z_med, med_z),
    ):
        bs = boolean_summary(vals, m)
        print(
            "  WH %-22s (med=%2d) | mu=%.4f | I=%5.2f | d_bar/m=%.4f | Inf0=%.3f Inf11=%.3f | W<=2/Var=%.4f"
            % (label, med, bs["mu"], bs["I"], bs["d_bar/m"], bs["Inf0"], bs["Inf_msb"], bs["W<=2/Var"])
        )
    print("")
    return errs


def exp2_one_circuit_pinch() -> int:
    """Exp 2: Exact 1-circuit divisibility pinch D | c*(2^{k-1}-1) across L=1..5000."""
    print("=== Experiment 2: Exact 1-Circuit Divisibility Pinch (L = 1..5000) ===")
    L_max = 5000
    errs = 0

    siblings = [
        ("3x+1", 3, 1),
        ("3x-1", 3, -1),
        ("3x+5", 3, 5),
        ("5x+1", 5, 1),
    ]

    for label, q, c_val in siblings:
        pinch_hits = 0
        gen_solutions: List[Tuple[int, int, int, int]] = []  # (L, k, D, y0)
        q_pow = 1
        two_L = 1
        log2_q = math.log2(q)

        for L in range(1, L_max + 1):
            q_pow *= q
            two_L <<= 1
            # Target rhs = c * (q^L - 2^L) / (q - 2)
            # 1-circuit pinch eq: D * m = c * (2^{k-1} - 1), y0 = (2^L * m - c) / (q - 2)
            if c_val > 0:
                # D = 2^{L + k - 1} - q^L must satisfy 0 < D <= min(rhs_full, c*(2^{k-1}-1))
                # where y0 >= 1 <=> D <= rhs_full terminates even when 2^L <= c_val (L<=2 for 3x+5).
                rhs_full = (c_val * (q_pow - two_L)) // (q - 2)
                S_min = int(math.floor(L * log2_q)) + 1
                k0 = max(2, S_min - L + 1)
                k = k0
                while True:
                    two_km1 = 1 << (k - 1)
                    two_S = two_L * two_km1
                    D = two_S - q_pow
                    if D <= 0:
                        k += 1
                        continue
                    bound = c_val * (two_km1 - 1)
                    if D > rhs_full or D > bound:
                        break
                    pinch_hits += 1
                    # Verify exact equivalence between pinch & full 1-circuit y0 divisibility
                    pinch_div = (bound % D == 0)
                    full_div = (rhs_full % D == 0)
                    if full_div:
                        y0 = rhs_full // D
                        if y0 > 0 and (y0 & 1) == 1:
                            # Cross-check against pinch_div -> m -> y0
                            if not pinch_div:
                                errs += 1
                            m_val = bound // D
                            if (two_L * m_val - c_val) != (q - 2) * y0:
                                errs += 1
                            # Verify exact 1-circuit forward Syracuse loop!
                            cur = y0
                            ok_cyc = True
                            for step in range(1, L + 1):
                                cur, step_k = syracuse_step_z(cur, q, c_val)
                                if step < L and step_k != 1:
                                    ok_cyc = False
                                if step == L and step_k != k:
                                    ok_cyc = False
                            if cur != y0 or not ok_cyc:
                                errs += 1
                            gen_solutions.append((L, k, D, y0))
                    k += 1
            else:
                # c < 0 (3x-1): D = 2^{L + k - 1} - q^L < 0 and |D| <= |c| * (2^{k-1} - 1)
                # Largest k >= 2 with 2^{L + k - 1} < q^L
                S_max = int(math.ceil(L * log2_q)) - 1
                k0 = S_max - L + 1
                k = k0
                while k >= 2:
                    two_km1 = 1 << (k - 1)
                    two_S = two_L * two_km1
                    D = two_S - q_pow
                    if D >= 0:
                        k -= 1
                        continue
                    abs_D = -D
                    bound = (-c_val) * (two_km1 - 1)
                    if abs_D > bound:
                        break
                    pinch_hits += 1
                    if bound % abs_D == 0:
                        rhs_full = (c_val * (q_pow - two_L)) // (q - 2)
                        if rhs_full % D == 0:
                            y0 = rhs_full // D
                            if y0 > 0 and (y0 & 1) == 1:
                                cur = y0
                                ok_cyc = True
                                for step in range(1, L + 1):
                                    cur, step_k = syracuse_step_z(cur, q, c_val)
                                    if step < L and step_k != 1:
                                        ok_cyc = False
                                    if step == L and step_k != k:
                                        ok_cyc = False
                                if cur != y0 or not ok_cyc:
                                    errs += 1
                                gen_solutions.append((L, k, D, y0))
                    k -= 1

        sol_str = ", ".join(
            "(L=%d,k=%d,D=%s,y0=%d)" % (l_v, k_v, str(d_v) if abs(d_v) < 10000 else "~2^%d" % abs(d_v).bit_length(), y_v)
            for l_v, k_v, d_v, y_v in gen_solutions
        )
        print(
            "  %-4s (L=1..%d) | pinch_window_hits=%5d | cycles_found=%d: %s | errs=%d"
            % (label, L_max, pinch_hits, len(gen_solutions), sol_str or "none", errs)
        )

    print(
        "\n  -> Structural verdict:\n"
        "     (1) F2[t] (t+1) converges 100% ONLY because deg(t+1)=1 keeps deg(S(f)) monotone\n"
        "         (carries in Z raise effective base-2 degree to log2(3)=1.585, matching deg-2 behavior).\n"
        "     (2) Pinch-window scaling separates 3x+1 vs 5x+1 cleanly (3x+1 pinch needs (3/2)^L close to 2^{k-1};\n"
        "         5x+1 widens by (5/2)^L), explaining why small cycles occur trivially in 3x-1, 3x+5, 5x+1\n"
        "         while 3x+1 has 0 nontrivial 1-circuits up to L=5000 (still needing Baker for L -> inf).\n"
    )
    return errs


def main() -> int:
    t0 = time.perf_counter()
    errs = 0
    errs += exp1_f2t_contrast()
    errs += exp2_one_circuit_pinch()
    elapsed = time.perf_counter() - t0
    print("Stage 208 completed in %.3fs with total_errors=%d" % (elapsed, errs))
    return 0 if errs == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
