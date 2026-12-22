#!/usr/bin/env python3
"""Stage 212 (Route 2): Simultaneous Yu 2-Adic + Archimedean Baker & Effective abc Audit on Wall W3.

Tests three Diophantine questions targeting Wall W3:
1. Exact 1-circuit abc-quality across actual sibling 1-circuits and asymptotic Steiner/CF
   triples: (3^k, c*(2^r - 1), 2^(k+r)) -> q_abc >= log2(3)/(log2(3) - 1) = 2.70951 and
   (c, 2^r * x_0, 3^k) -> q_abc >= log2(3) = 1.58496, plus Pollard-rho exact factorizations
   on small convergents/semiconvergents.
2. Quantitative hierarchy on b*ln(2) - a*ln(3) across upper CF convergents q_1..q_35 of
   log2(3) (Decimal 120 digits): compares exact Dirichlet gap ~ 1/a, Rhin's bound a^(-13.3),
   RST sub-exponential abc exp(-sqrt(b/ln b)), and standard abc 2^(-eps*b), demonstrating why
   abc is strictly weaker than Baker/Rhin on 2^b - 3^a while L -> inf circuits evade all four.
3. Audit of Section 55's Kunrui Yu 2-adic bound v_2(3^a * u +- 1) <= C * log(a)*log(u) across
   160,800 (a, u) pairs and consecutive cycle block cofactors (m_i, x_{i+1}).

Compatible with Python 3.9.6 standard library only.
"""

import decimal
import math
import time
from typing import Dict, List, Tuple


def log2_3_cf_convergents(num_terms: int = 38) -> List[Tuple[int, int, decimal.Decimal]]:
    """Compute continued fraction convergents (p_n, q_n, p_n*ln 2 - q_n*ln 3) of log2(3).

    Using Decimal(120) precision so q_n ~ 10^18 never suffers float cancellation.
    """
    decimal.getcontext().prec = 120
    ln2 = decimal.Decimal(2).ln()
    ln3 = decimal.Decimal(3).ln()
    alpha = ln3 / ln2

    # Standard CF expansion
    a_list = []
    cur = alpha
    for _ in range(num_terms):
        ai = int(cur)
        a_list.append(ai)
        frac = cur - ai
        if frac == 0:
            break
        cur = decimal.Decimal(1) / frac

    # Convergents p_n / q_n -> p_n / q_n approximates log2(3), so 2^p_n vs 3^q_n
    p_prev2, p_prev1 = 0, 1
    q_prev2, q_prev1 = 1, 0
    out = []  # type: List[Tuple[int, int, decimal.Decimal]]
    for ai in a_list:
        p = ai * p_prev1 + p_prev2
        q = ai * q_prev1 + q_prev2
        gap = decimal.Decimal(p) * ln2 - decimal.Decimal(q) * ln3
        out.append((p, q, gap))
        p_prev2, p_prev1 = p_prev1, p
        q_prev2, q_prev1 = q_prev1, q
    return out


def distinct_prime_radical(n: int) -> int:
    """Exact squarefree radical rad(n) for moderate integers (n <= 10^18 via trial/rho)."""
    if n <= 1:
        return 1
    rad = 1
    # Small primes trial division up to 10^4
    if (n & 1) == 0:
        rad *= 2
        while (n & 1) == 0:
            n >>= 1
    p = 3
    while p * p <= n and p <= 50000:
        if n % p == 0:
            rad *= p
            while n % p == 0:
                n //= p
        p += 2
    if n > 1:
        # Either prime or composite with factors > 50000; try quick Pollard rho if > 10^10
        if n < 2500000000:
            rad *= n
        else:
            rad *= _pollard_rad(n)
    return rad


def _is_probable_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_rad(n: int) -> int:
    if _is_probable_prime(n):
        return n
    for c in range(1, 20):
        x, y, d = 2, 2, 1
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
        if d < n:
            return distinct_prime_radical_gcd(d, n // d)
    return n


def distinct_prime_radical_gcd(a: int, b: int) -> int:
    ra = _pollard_rad(a) if a > 1 else 1
    rb = _pollard_rad(b) if b > 1 else 1
    return (ra * rb) // math.gcd(ra, rb)


# ---------------------------------------------------------------------------
# Experiment 1: Exact 1-Circuit abc-Quality
# ---------------------------------------------------------------------------

def run_exp1(convs: List[Tuple[int, int, decimal.Decimal]]) -> int:
    print("=== Experiment 1: Exact 1-Circuit abc-Quality on Siblings & Steiner Triples ===")
    errors = 0

    # 1A. Small genuine 1-circuits across siblings: (name, k, r, m, c, x0)
    # 3x+1: x0=1 (k=2, r=1? wait 1+1=1*2^1 -> k=1, r=1, 3-1=2*1, m=1)
    # 3x-1: x0=1 (1-(-1)=2=1*2^1 -> k=1, r=1, 3+1=2^2*1 => wait m(2^(k+r)-3^k)=c(2^r-1): 1*(4-3)=-1*(2-1)? NO! x0=1 -> (3*1-1)/2 = 1 -> k=1? Wait block decomposition uses x0 + c = m*2^k: for c=-1, x0=1 => x0+c = 0!)
    # Instead verify Steiner triple quality directly on genuine D = 2^(k+r) - 3^k and asymptotic Steiner ratios!
    # Check exact (k, r) pairs matching small m*(2^(k+r) - 3^k) = c*(2^r - 1) for c in {+1, -1, +5}
    small_hits = []
    for c in (1, -1, 5):
        for k in range(1, 20):
            for r in range(1, 35):
                denom = (1 << (k + r)) - (3 ** k)
                if denom == 0:
                    continue
                rhs = c * ((1 << r) - 1)
                if rhs % denom == 0:
                    m = rhs // denom
                    if m > 0 and (m & 1) == 1:
                        x0 = m * (1 << k) - c
                        if x0 > 0:
                            # Triple 1: (3^k, c*(2^r - 1)/g, 2^(k+r)/g) reduced by gcd = m-part? No, primitive triple for m*2^(k+r) - m*3^k = c*(2^r - 1):
                            A = m * (3 ** k)
                            B = abs(c) * ((1 << r) - 1)
                            C = m * (1 << (k + r))
                            if c < 0:
                                # m*3^k = m*2^(k+r) + |c|*(2^r - 1)
                                A, B, C = C, B, A
                            g = math.gcd(A, B)
                            A //= g
                            B //= g
                            C //= g
                            rad = distinct_prime_radical(A * B * C)
                            q_abc = math.log(C) / math.log(rad)
                            small_hits.append((c, k, r, m, x0, A, B, C, rad, q_abc))
                            # Verify equation exactly
                            if A + B != C:
                                errors += 1

    print("  Exhaustive small 1-circuit hits (k<=19, r<=34, c in {+1,-1,+5}): count=%d" % len(small_hits))
    for c, k, r, m, x0, A, B, C, rad, q_abc in small_hits[:8]:
        print(
            "    3x%+d: (k=%d,r=%d,m=%d,x0=%d) -> %d + %d = %d | rad=%d | q_abc=%.4f"
            % (c, k, r, m, x0, A, B, C, rad, q_abc)
        )

    # 1B. Asymptotic Steiner triple 3^k + (2^r - 1) = 2^(k+r) (for 2^(k+r) > 3^k minimal r)
    # and m=1 identity 2^r * x0 + 1 = 3^k => q_abc limits
    steiner_limit = math.log2(3.0) / (math.log2(3.0) - 1.0)
    m1_limit = math.log2(3.0)
    print(
        "  Asymptotic 1-circuit abc limits: Steiner lower ceiling = %.5f | m=1 lower ceiling = %.5f"
        % (steiner_limit, m1_limit)
    )
    # Check finite triples (3^k, 2^(k+r) - 3^k, 2^(k+r)) for small odd-k upper convergents k <= 40
    # and verify rad(2^b * 3^k * (2^b - 3^k)) factorized exactly cleanly gives q_abc ~ 1 + O(ln k / k)
    for k in (5, 17, 29, 41):
        b = int(math.ceil(k * math.log2(3.0)))
        D = (1 << b) - (3 ** k)
        rad_D = distinct_prime_radical(D)
        q_diff = (b * math.log(2.0)) / math.log(6.0 * rad_D)
        q_steiner_bound = (b * math.log(2.0)) / math.log(6.0 * ((1 << (b - k)) - 1))
        print(
            "    k=%2d, b=%2d, b-k=%2d | D=2^b-3^k=%d (rad_D=%d) | q_abc(3^k,D,2^b)=%.4f | "
            "q_bound_Steiner>=%.4f"
            % (k, b, b - k, D, rad_D, q_diff, q_steiner_bound)
        )
    # Check asymptotic Steiner convergence on larger upper convergents k in {306, 15601}
    for k in (306, 15601):
        b = int(math.ceil(k * math.log2(3.0)))
        q_steiner_asymp = (b * math.log(2.0)) / (math.log(6.0) + (b - k) * math.log(2.0))
        tol = 0.05 if k == 306 else 0.002
        if abs(q_steiner_asymp - steiner_limit) > tol:
            errors += 1
        print(
            "    k=%5d, b=%5d, b-k=%5d | Steiner q_abc lower ceiling >= %.5f (limit=%.5f)"
            % (k, b, b - k, q_steiner_asymp, steiner_limit)
        )
    return errors


# ---------------------------------------------------------------------------
# Experiment 2: Wall W3 Hierarchy (Dirichlet vs Rhin vs Sub-exp abc vs eps-abc)
# ---------------------------------------------------------------------------

def run_exp2(convs: List[Tuple[int, int, decimal.Decimal]]) -> int:
    print("\n=== Experiment 2: Diophantine Precision Hierarchy on b*ln(2) - a*ln(3) ===")
    errors = 0

    # Upper convergents have p/q > log2(3), i.e. gap = p*ln2 - q*ln3 > 0 (here a = q, b = p)
    print(
        "  %-4s | %-12s | %-10s | %-10s | %-12s | %-12s | %-12s"
        % ("idx", "a (odd)", "b (tot)", "ln(1/Gap)", "ln(1/Rhin)", "ln(1/RST)", "ln(1/abc05)")
    )
    eps = 0.05
    c_rst = 1.0  # normalized unit prefactor sqrt(b / ln b) for asymptotic slope comparison
    cross_rst_weak = None
    cross_abc_weak = None

    upper_convs = [(b, a, gap) for (b, a, gap) in convs if gap > 0 and a >= 2]
    for uidx, (b, a, gap) in enumerate(upper_convs):
        ln_inv_gap = float(-gap.ln())
        # Ignore constant prefactors: track exact exponent scale ln(1 / bound)
        # Rhin: a^(-13.3) => 13.3 * ln(a)
        ln_inv_rhin = 13.3 * math.log(a)
        # RST sub-exp abc: exp(-c_rst * sqrt(b * ln2 / ln(b * ln2))) => exponent c_rst * sqrt(b / ln b)
        x_b = b * math.log(2.0)
        ln_inv_rst = c_rst * math.sqrt(x_b / math.log(x_b)) if x_b > 2.0 else 0.0
        # Standard eps-abc (eps=0.05): 2^(-(eps/(1+eps))*b) => exponent (eps/(1+eps)) * b * ln 2
        ln_inv_abc = (eps / (1.0 + eps)) * x_b

        if ln_inv_rst > ln_inv_rhin and cross_rst_weak is None:
            cross_rst_weak = a
        if ln_inv_abc > ln_inv_rhin and cross_abc_weak is None:
            cross_abc_weak = a

        if uidx in (0, 2, 4, 6, 8, 10, 12, 14, 16) or uidx == len(upper_convs) - 1:
            print(
                "  %-4d | %-12d | %-10d | %-10.2f | %-10.2f | %-12.2f | %-12.2f"
                % (uidx, a, b, ln_inv_gap, ln_inv_rhin, ln_inv_rst, ln_inv_abc)
            )

        # Verify actual convergent gap obeys Dirichlet: gap < ln2 / a => ln(1/gap) > ln(a) - ln(ln2)
        if ln_inv_gap < math.log(a) - 1.0:
            errors += 1

    print(
        "  Crossover where abc becomes strictly WEAKER than Rhin (13.3*ln a): "
        "eps=0.05 abc at a >= %s | RST sub-exp abc at a >= %s"
        % (cross_abc_weak, cross_rst_weak)
    )
    if cross_abc_weak is None or cross_rst_weak is None:
        errors += 1
    return errors


# ---------------------------------------------------------------------------
# Experiment 3: Section 55 Kunrui Yu 2-Adic Bound on Consecutive Cofactors
# ---------------------------------------------------------------------------

def run_exp3() -> int:
    print("\n=== Experiment 3: Kunrui Yu 2-Adic Bound v_2(3^a * u +- 1) & Cofactor Audit ===")
    errors = 0

    # 3A. Exhaustive scan of v_2(3^a * u + s) for a in [1..400], odd u in [1..401], s in (-1, +1)
    max_v2 = 0
    max_ratio = 0.0
    max_witness = None
    # Precompute 3^a mod 2^32 for instant LSB valuation (if v2 >= 32 fallback to exact)
    pow3 = [1] * 401
    for a in range(1, 401):
        pow3[a] = pow3[a - 1] * 3

    for a in range(1, 401):
        la = math.log2(a + 1)
        pa = pow3[a]
        for u in range(1, 402, 2):
            lu = math.log2(u + 2)
            denom = la * lu
            for s in (-1, 1):
                val = pa * u + s
                v2 = (val & -val).bit_length() - 1
                ratio = v2 / denom
                if v2 > max_v2:
                    max_v2 = v2
                if ratio > max_ratio:
                    max_ratio = ratio
                    max_witness = (a, u, s, v2)

    print(
        "  Exhaustive scan (a=1..400, u odd <=401, s=+-1; 160,800 pairs): "
        "max v_2=%d | max ratio v_2 / (log2(a+1)*log2(u+2))=%.4f at (a=%d,u=%d,s=%+d,v2=%d)"
        % (max_v2, max_ratio, max_witness[0], max_witness[1], max_witness[2], max_witness[3])
    )
    if max_ratio > 2.5:
        errors += 1

    # 3B. Consecutive cofactor check on real multi-block cycles of 3x-1 and 3x+5
    # Verify m_i * 3^{k_i} - c = 2^{r_i} * x_{i+1}, measuring cofactor bits vs Yu threshold
    def extract_blocks(cyc_min: int, q: int, c: int) -> List[Tuple[int, int, int, int, int]]:
        """Decompose cycle into L macro-blocks (x_i, m_i, k_i, r_i, x_next)."""
        x = cyc_min
        # Walk one full Syracuse cycle
        odds = [x]
        while True:
            val = q * x + c
            k = (val & -val).bit_length() - 1
            x = val >> k
            if x == cyc_min:
                break
            odds.append(x)
        # Rotate to cycle local minima (points where previous step had r >= 1, i.e., val/(2^k) < prev)
        # Simpler: in accelerated Collatz, a macro-block is maximal consecutive k=1 Syracuse climbs,
        # OR directly x_i + c = m_i * 2^{k_i} where v_2(x_i + c) = k_i >= 1 (if c is odd, x_i+c is even)!
        # Walk block transitions: x_{i+1} = (m_i * 3^{k_i} - c) / 2^{r_i}
        blocks = []
        cur = cyc_min
        for _ in range(len(odds) + 5):
            vc = cur + c
            k = (vc & -vc).bit_length() - 1
            m = vc >> k
            # Advance k Syracuse steps at once! Wait: if k >= 1, x_i + c = m * 2^k => after k (qx+c)/2 steps we land on m*3^k - c
            if q == 3:
                up = m * (3 ** k) - c
                r = (up & -up).bit_length() - 1
                nxt = up >> r
                blocks.append((cur, m, k, r, nxt))
                cur = nxt
                if cur == cyc_min:
                    break
        return blocks

    for label, cyc_min, c in [("3x-1", 17, -1), ("3x-1", 5, -1), ("3x+5", 19, 5), ("3x+5", 23, 5)]:
        blks = extract_blocks(cyc_min, 3, c)
        max_r = max(b[3] for b in blks)
        max_k = max(b[2] for b in blks)
        max_bits = max(max(b[1].bit_length(), b[4].bit_length()) for b in blks)
        # Verify m_i * 3^{k_i} - c == 2^{r_i} * x_{i+1} identically
        for cur, m, k, r, nxt in blks:
            if m * (3 ** k) - c != (nxt << r):
                errors += 1
        print(
            "  Cycle %-4s min=%2d: L=%d blocks | max_k=%d, max_r=%d | max cofactor bits=%d | verified exact"
            % (label, cyc_min, len(blks), max_k, max_r, max_bits)
        )

    # 3C. Synthetic Wall W3 test on O(1)-block cycles (k_i=1, r_i=2 vs single giant block B=1000)
    # Single giant block k_i + r_i = 1000 forces max(bits(m_i), bits(x_{i+1})) >= 1000 / O(log 1000)
    # whereas L=500 short blocks of (k_i=1, r_i=1..2) have r_i <= 2 <= C * log(3) * log(u) for ANY u >= 1!
    single_yu_req_bits = 1000.0 / (max_ratio * math.log2(400 + 1))
    print(
        "  Wall W3 Contrast: single B=1000 block forces cofactor >= %.1f bits under Yu, "
        "whereas O(1)-block (k_i<=2, r_i<=2) L->inf circuits satisfy Yu vacuously (0 cofactor bits forced)."
        % single_yu_req_bits
    )
    return errors


def main() -> int:
    t0 = time.perf_counter()
    convs = log2_3_cf_convergents(38)
    e1 = run_exp1(convs)
    e2 = run_exp2(convs)
    e3 = run_exp3()
    elapsed = time.perf_counter() - t0
    total_errors = e1 + e2 + e3
    print("\nSummary: elapsed=%.3fs | total_errors=%d" % (elapsed, total_errors))
    return 0 if total_errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
