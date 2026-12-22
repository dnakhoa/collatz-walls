#!/usr/bin/env python3
"""Stage 210: De Mol (2008) Post 2-Tag Systems, Mane-Aubry Excess Potential, and Cramer-Lundberg Tail.

Tests two genuinely non-local routes identified after the Stage 209 closure:
1. Section 58 untouched meta-angle: Liesbeth De Mol (2008) universal 2-tag system
   over {a, b, c} ({a: bc, b: a, c: a^q}) and exhaustive search over small 3-symbol
   v=2 tag rules {a: p_a, b: a, c: p_c}.
2. Non-local dynamical cohomology: Mane-Aubry excess potential
   M_{q,c}(x) = sup_{n >= 0} (n * log2(q) - S_n(x)), exact Bellman equation check,
   non-locality test under 2^14 perturbations (small & 64-bit), and exact Cramer-Lundberg
   root theta* = 1 (2^(theta+1) - 3^theta = 1) across small and 64-bit odd integers
   and all 4 siblings.

Compatible with Python 3.9.6 standard library only.
"""

import collections
import math
import random
import time
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Experiment 1: De Mol (2008) 2-Tag Systems & Exhaustive 3-Symbol Tag Hunt
# ---------------------------------------------------------------------------

def step_to_next_a_block(
    start_n: int,
    rules: Dict[str, str],
    max_tag_steps: int = 2000,
    max_len: int = 2000,
) -> Tuple[str, Optional[int], int]:
    """Run a v=2 Post tag system from 'a' * start_n until halting, cycling, or hitting pure 'a'^m."""
    dq = collections.deque("a" * start_n)
    seen = set()
    steps = 0
    while steps < max_tag_steps:
        if len(dq) < 2:
            return ("halted", len(dq), steps)
        head = dq[0]
        dq.popleft()
        dq.popleft()
        dq.extend(rules[head])
        steps += 1
        if len(dq) > max_len:
            return ("overflow", len(dq), steps)
        if dq and all(ch == "a" for ch in dq):
            return ("a_block", len(dq), steps)
        state = "".join(dq)
        if state in seen:
            return ("cycle", len(dq), steps)
        seen.add(state)
    return ("timeout", len(dq), steps)


def run_tag_to_halt(
    start_n: int,
    rules: Dict[str, str],
    max_tag_steps: int = 120000,
    max_len: int = 15000,
) -> Tuple[str, int]:
    """Simulate a v=2 tag system from 'a' * start_n to halt, cycle, or overflow."""
    dq = collections.deque("a" * start_n)
    seen = set()
    steps = 0
    while steps < max_tag_steps:
        if len(dq) < 2:
            return ("halted", steps)
        head = dq[0]
        dq.popleft()
        dq.popleft()
        dq.extend(rules[head])
        steps += 1
        if len(dq) > max_len:
            return ("overflow", steps)
        if len(dq) <= 128 and (steps & 7) == 0:
            state = "".join(dq)
            if state in seen:
                return ("cycle", steps)
            seen.add(state)
    return ("timeout", steps)


def generate_strings(alphabet: str, min_len: int, max_len: int) -> List[str]:
    """Return all strings over alphabet with lengths in [min_len, max_len]."""
    out = []  # type: List[str]
    layer = [""]
    for length in range(1, max_len + 1):
        nxt = []
        for s in layer:
            for ch in alphabet:
                nxt.append(s + ch)
        layer = nxt
        if length >= min_len:
            out.extend(layer)
    return out


def run_exp1() -> int:
    print("=== Experiment 1: De Mol (2008) 2-Tag Systems & Small-Rule Search ===")
    errors = 0

    # 1A. Verify exact unary a^n -> a^{f_q(n)} transition for q in {3, 5, 7}
    for q in (3, 5, 7):
        rules = {"a": "bc", "b": "a", "c": "a" * q}
        mismatches = 0
        halted_count = 0
        cycle_count = 0
        overflow_count = 0
        for n in range(2, 151):
            status, m, _ = step_to_next_a_block(n, rules, max_tag_steps=2000, max_len=2000)
            expected = (n // 2) if (n % 2 == 0) else ((q * n + q - 2) // 2)
            if status != "a_block" or m != expected:
                mismatches += 1
        for n in range(1, 151):
            fate, _ = run_tag_to_halt(n, rules, max_tag_steps=120000, max_len=15000)
            if fate == "halted":
                halted_count += 1
            elif fate == "cycle":
                cycle_count += 1
            else:
                overflow_count += 1
        if mismatches > 0:
            errors += 1
        if q == 3 and halted_count != 150:
            errors += 1
        print(
            "  De Mol {a:bc, b:a, c:a^%d}: a^n->a^{f(n)} mismatches(n=2..150)=%d | "
            "fates(n=1..150): halt=%d, cycle=%d, overflow=%d"
            % (q, mismatches, halted_count, cycle_count, overflow_count)
        )

    # 1B. Exhaustive scan of 3-symbol v=2 tag systems {a: p_a, b: a, c: p_c}
    # with 1 <= len(p_a) <= 2 (12 rules) and 1 <= len(p_c) <= 3 (39 rules) -> 468 systems.
    # Evaluate on n = 2..26 (below Collatz n=27 9232-peak) with max_len=500, max_tag_steps=2500.
    pa_list = generate_strings("abc", 1, 2)
    pc_list = generate_strings("abc", 1, 3)
    total_rules = len(pa_list) * len(pc_list)
    all_halted = 0
    has_cycle = 0
    has_overflow = 0
    nontrivial_expanding_halters = []

    for pa in pa_list:
        for pc in pc_list:
            rules = {"a": pa, "b": "a", "c": pc}
            fates = []
            max_step_seen = 0
            for n in range(2, 27):
                fate, steps = run_tag_to_halt(n, rules, max_tag_steps=2500, max_len=500)
                fates.append(fate)
                if steps > max_step_seen:
                    max_step_seen = steps
                if fate != "halted":
                    break
            if len(fates) == 25 and all(f == "halted" for f in fates):
                all_halted += 1
                if max_step_seen >= 300:
                    nontrivial_expanding_halters.append((pa, pc, max_step_seen))
            elif any(f in ("overflow", "timeout") for f in fates):
                has_overflow += 1
            else:
                has_cycle += 1

    print(
        "  Exhaustive scan ({a:p_a, b:a, c:p_c}, |p_a|<=2, |p_c|<=3): total=%d | "
        "all_halted(n=2..26)=%d | has_cycle=%d | overflow_or_timeout=%d"
        % (total_rules, all_halted, has_cycle, has_overflow)
    )
    print(
        "  Non-trivial expanding halters (max_tag_steps >= 300 on n=2..26): %s"
        % nontrivial_expanding_halters
    )
    if ("bc", "aaa") not in [(p[0], p[1]) for p in nontrivial_expanding_halters]:
        errors += 1
    return errors


# ---------------------------------------------------------------------------
# Experiment 2 & 3: Mane-Aubry Excess Potential & Cramer-Lundberg Root theta*=1
# ---------------------------------------------------------------------------

MemoEntry = Tuple[str, Optional[float]]


def solve_mane_memo(
    x0: int,
    q: int,
    c: int,
    memo: Dict[int, MemoEntry],
    log2_q: float,
    max_steps: int = 3500,
    max_bits: int = 400,
) -> MemoEntry:
    """Exact memoized solver for M_{q,c}(x) = sup_{n >= 0} (n * log2(q) - S_n(x)).

    Returns (fate_tag, M_val_or_None) where fate_tag is one of:
      'neg_cycle' : orbit settles into a negative-drift cycle -> exact finite M
      'pos_cycle' : orbit enters a positive-drift cycle -> exact M = +inf
      'escaped'   : orbit exceeds max_bits with positive excess -> unresolved/divergent
      'nonpos'    : q*x + c <= 0
      'timeout'   : exceeded max_steps
    """
    if x0 in memo:
        return memo[x0]

    path = []  # type: List[Tuple[int, float]]
    seen_pos = {}  # type: Dict[int, int]
    x = x0
    e_cur = 0.0

    for step in range(max_steps):
        val = q * x + c
        if val <= 0:
            for y, _ in path:
                memo[y] = ("nonpos", None)
            return ("nonpos", None)
        k = (val & -val).bit_length() - 1
        nxt = val >> k
        inc = log2_q - k
        seen_pos[x] = len(path)
        path.append((x, inc))
        e_cur += inc

        if nxt in seen_pos:
            c0 = seen_pos[nxt]
            cyc_len = len(path) - c0
            cyc_drift = sum(path[i][1] for i in range(c0, len(path)))
            if cyc_drift > 1e-12:
                for y, _ in path:
                    memo[y] = ("pos_cycle", None)
                return memo[x0]
            # Exact finite sup on each cycle node via rotating around one cycle pass
            cyc_incs = [path[c0 + j][1] for j in range(cyc_len)]
            m_cycle = [0.0] * cyc_len
            for j in range(cyc_len):
                acc = 0.0
                best = 0.0
                for t in range(cyc_len):
                    acc += cyc_incs[(j + t) % cyc_len]
                    if acc > best:
                        best = acc
                m_cycle[j] = best
                memo[path[c0 + j][0]] = ("neg_cycle", best)
            # Propagate backwards up the stem using exact Bellman optimality
            cur_m = m_cycle[0]
            for i in range(c0 - 1, -1, -1):
                cur_m = max(0.0, path[i][1] + cur_m)
                memo[path[i][0]] = ("neg_cycle", cur_m)
            return memo[x0]

        if nxt in memo:
            tag, m_nxt = memo[nxt]
            if m_nxt is None:
                for y, _ in path:
                    memo[y] = (tag, None)
            else:
                cur_m = m_nxt
                for i in range(len(path) - 1, -1, -1):
                    cur_m = max(0.0, path[i][1] + cur_m)
                    memo[path[i][0]] = (tag, cur_m)
            return memo[x0]

        if nxt.bit_length() > max_bits and e_cur > 0.0:
            for y, _ in path:
                memo[y] = ("escaped", None)
            return memo[x0]

        x = nxt

    for y, _ in path:
        memo[y] = ("timeout", None)
    return memo[x0]


def brute_mane_check(x0: int, q: int, c: int, max_steps: int = 1000) -> Optional[float]:
    """Direct un-memoized check on negative-drift orbits for self-verification."""
    log2_q = math.log2(q)
    x = x0
    e_cur = 0.0
    max_e = 0.0
    seen = {x0: 0.0}
    for _ in range(max_steps):
        val = q * x + c
        k = (val & -val).bit_length() - 1
        nxt = val >> k
        e_cur += log2_q - k
        if e_cur > max_e:
            max_e = e_cur
        if nxt in seen:
            return None if (e_cur - seen[nxt] > 1e-12) else max_e
        seen[nxt] = e_cur
        x = nxt
    return None


def run_exp2_and_exp3() -> int:
    print("\n=== Experiment 2: Mane-Aubry Excess Potential M_{q,c}(x) & Non-Locality ===")
    errors = 0

    odd_sample = list(range(3, 20002, 2))  # 10,000 odd integers [3, 20001]
    siblings = [
        ("3x+1", 3, 1),
        ("3x-1", 3, -1),
        ("3x+5", 3, 5),
        ("5x+1", 5, 1),
    ]

    # Self-check memoized solver vs direct trace on 250 small odd numbers of 3x+1 and 3x+5
    for q_chk, c_chk in ((3, 1), (3, 5)):
        m_chk = {}  # type: Dict[int, MemoEntry]
        lq_chk = math.log2(q_chk)
        for x in range(3, 502, 2):
            _, mv = solve_mane_memo(x, q_chk, c_chk, m_chk, lq_chk)
            bv = brute_mane_check(x, q_chk, c_chk)
            assert mv is not None and bv is not None and abs(mv - bv) < 1e-11

    memos = {}  # type: Dict[str, Dict[int, MemoEntry]]
    for label, q, c in siblings:
        lq = math.log2(q)
        memo = {}  # type: Dict[int, MemoEntry]
        counts = collections.Counter()
        vals = []  # type: List[float]
        bellman_errs = 0

        for x in odd_sample:
            tag, mval = solve_mane_memo(x, q, c, memo, lq)
            counts[tag] += 1
            if mval is not None:
                vals.append(mval)
                val = q * x + c
                k = (val & -val).bit_length() - 1
                nxt = val >> k
                _, m_nxt = solve_mane_memo(nxt, q, c, memo, lq)
                if m_nxt is None:
                    bellman_errs += 1
                else:
                    rhs = max(0.0, (lq - k) + m_nxt)
                    if abs(mval - rhs) > 1e-11:
                        bellman_errs += 1

        memos[label] = memo
        mean_m = (sum(vals) / len(vals)) if vals else float("nan")
        max_m = max(vals) if vals else float("nan")
        if counts["timeout"] > 0 or bellman_errs > 0:
            errors += 1
        print(
            "  %-4s | neg_cyc=%5d | pos_cyc=%5d | escaped(>400b)=%5d | timeout=%d | "
            "bellman_err=%d | mean(M)=%.4f | max(M)=%.4f"
            % (
                label,
                counts["neg_cycle"],
                counts["pos_cycle"],
                counts["escaped"],
                counts["timeout"],
                bellman_errs,
                mean_m,
                max_m,
            )
        )

    # Check Lyapunov coordinate bound: Phi(T(x)) - Phi(x) <= log2(1 + 1/(3*x)) for 3x+1
    phi_violations = 0
    strict_drops = 0
    m_collatz = memos["3x+1"]
    lq3 = math.log2(3)
    for x in odd_sample:
        val = 3 * x + 1
        k = (val & -val).bit_length() - 1
        nxt = val >> k
        _, m_x = m_collatz[x]
        _, m_nxt = solve_mane_memo(nxt, 3, 1, m_collatz, lq3)
        assert m_x is not None and m_nxt is not None
        diff = (math.log2(nxt) + m_nxt) - (math.log2(x) + m_x)
        bound = math.log2(1.0 + 1.0 / (3.0 * x))
        if diff > bound + 1e-11:
            phi_violations += 1
        if diff < -1e-12:
            strict_drops += 1
    if phi_violations > 0:
        errors += 1
    print(
        "  3x+1 Corrected Lyapunov Phi(x)=log2(x)+M(x): bound violations=%d/10000 | "
        "strict single-step drops=%d/10000"
        % (phi_violations, strict_drops)
    )

    # Non-locality audit against Wall W1: perturb by +2^14 on both small and 64-bit odd ints
    def nonlocality_stats(xs_list: List[int], label: str) -> None:
        a_vals = []
        b_vals = []
        diffs = []
        for x in xs_list:
            _, m1 = solve_mane_memo(x, 3, 1, m_collatz, lq3)
            _, m2 = solve_mane_memo(x + (1 << 14), 3, 1, m_collatz, lq3)
            assert m1 is not None and m2 is not None
            a_vals.append(m1)
            b_vals.append(m2)
            diffs.append(abs(m1 - m2))
        ma = sum(a_vals) / len(a_vals)
        mb = sum(b_vals) / len(b_vals)
        cov = sum((u - ma) * (v - mb) for u, v in zip(a_vals, b_vals))
        va = sum((u - ma) ** 2 for u in a_vals)
        vb = sum((v - mb) ** 2 for v in b_vals)
        r = cov / math.sqrt(va * vb)
        gt2 = sum(1 for d in diffs if d > 2.0)
        print(
            "  Wall W1 Non-Locality (%s, N=%d pairs x vs x+2^14): Pearson_r=%.4f | "
            "frac(|dM|>2)=%.2f%% | mean(|dM|)=%.4f"
            % (label, len(xs_list), r, 100.0 * gt2 / len(diffs), sum(diffs) / len(diffs))
        )

    nonlocality_stats(list(range(3, 4002, 2)), "[3, 4001] small")
    rng_nl = random.Random(21001)
    nonlocality_stats([((rng_nl.getrandbits(63) << 1) | 1) for _ in range(2000)], "64-bit odd")

    # -----------------------------------------------------------------------
    # Experiment 3: Exact Cramer-Lundberg Root theta* = 1 (2^(theta+1) - 3^theta = 1)
    # -----------------------------------------------------------------------
    print("\n=== Experiment 3: Exact Cramer-Lundberg Root theta* = 1 ===")
    psi_1 = (3.0 ** 1.0) / (2.0 ** (1.0 + 1.0) - 1.0)
    if abs(psi_1 - 1.0) > 1e-15:
        errors += 1
    print("  Theoretical MGF root check: psi_3(1) = 3 / (2^2 - 1) = %.15f (theta* = 1 exact)" % psi_1)

    def tail_fit(m_values: List[float], label: str) -> float:
        lambdas = [2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0]
        counts = []
        used_lam = []
        log_probs = []
        n_tot = float(len(m_values))
        for lam in lambdas:
            cnt = sum(1 for m in m_values if m >= lam)
            counts.append(cnt)
            if cnt >= 10:
                used_lam.append(lam)
                log_probs.append(math.log2(cnt / n_tot))
        mx = sum(used_lam) / len(used_lam)
        my = sum(log_probs) / len(log_probs)
        num = sum((x - mx) * (y - my) for x, y in zip(used_lam, log_probs))
        den = sum((x - mx) ** 2 for x in used_lam)
        theta_hat = -(num / den)
        surv_str = ", ".join(
            "lam=%d:%.5f(n=%d)" % (int(l), c / n_tot, c) for l, c in zip(lambdas, counts)
        )
        print("  %s survival: %s" % (label, surv_str))
        print(
            "  %s fitted Cramer-Lundberg exponent theta_hat = %.4f (exact theory: 1.0000)"
            % (label, theta_hat)
        )
        return theta_hat

    m_small = [m_collatz[x][1] for x in odd_sample]  # type: ignore
    theta_small = tail_fit(m_small, "[3, 20001] (N=10000)")

    rng = random.Random(210)
    m_64 = []  # type: List[float]
    unk_64 = 0
    for _ in range(10000):
        x = (rng.getrandbits(63) << 1) | 1
        tag, mval = solve_mane_memo(x, 3, 1, m_collatz, lq3, max_steps=5000, max_bits=1000)
        if tag == "neg_cycle" and mval is not None:
            m_64.append(mval)
        else:
            unk_64 += 1
    if unk_64 > 0:
        errors += 1
    print(
        "  64-bit random odd sample (N=10000, Random(210)): finite=%d | unk_or_inf=%d"
        % (len(m_64), unk_64)
    )
    theta_64 = tail_fit(m_64, "64-bit odd (N=10000)")

    if abs(theta_64 - 1.0) > 0.15 or abs(theta_small - 1.0) > 0.25:
        errors += 1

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
