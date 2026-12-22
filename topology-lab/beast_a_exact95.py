import math, sys
from decimal import Decimal, getcontext
from fractions import Fraction
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import beast_a_2adic_cert as M
M.compile_g2_binary()
getcontext().prec = 200
bits, L = 68, 95
convs = M.cf_convergents_full(10**30)
m, a_lo, p_m, _, d_min = next(c for c in convs if c[0] == 43)
inv_X0 = Decimal(1) / Decimal(1 << bits)
print("L=95, m=43: a_lo =", a_lo, " d_min = %.6e" % d_min, " L/X0 = %.6e" % (Decimal(L) * inv_X0))

# replay the shipped float logic to find which candidate makes the kill
depth, winner = 4, None
c_l = (M.DELTA_HI ** L - 1.0) / (M.DELTA_HI - 1.0)
print("naive ratio: %.4f" % (c_l * math.log2(float(Decimal(L) / d_min) + 1.0) / a_lo))
for p in range(L):
    rem = d_min - Decimal(p) * inv_X0
    if rem <= 0: break
    u_pin = math.log2(1.0 + float(Decimal(L - p) / rem)); b_pin = math.ceil(u_pin)
    if b_pin <= 115:
        S = M.build_arc_table(b_pin, L, depth); val = M.max_sum_parts_dp(S, L, p + 1, (b_pin, L, depth))
    else:
        val = (float(p) + (M.DELTA_HI ** (L - p) - 1.0) / (M.DELTA_HI - 1.0)) * u_pin
    print(f"  pin p={p}: u_pin={u_pin:.4f} b_pin={b_pin} ratio={val / a_lo:.9f}")
    if val < a_lo:
        winner = ("pin", p, b_pin); break
print("winner:", winner)

DELTA_UP = Fraction(15849625007211563, 10**16)
assert Decimal(DELTA_UP.numerator) / Decimal(DELTA_UP.denominator) > Decimal(3).ln() / Decimal(2).ln()
def arc_table_exact(B0, max_d, g2_iters):
    S = [Fraction(0)] * (max_d + 1)
    B_cur, u_cur, a_acc, j = B0, Fraction(B0), Fraction(0), 0
    for _ in range(g2_iters):
        if j + 2 > max_d: break
        u2, a2, _w = M.exact_G2_certified(B_cur)
        S[j + 1] = a_acc + u_cur
        a_acc += a2
        S[j + 2] = a_acc
        u_cur = Fraction(u2) + Fraction(1, 10**6)      # exact value of the float, padded upward
        B_cur = math.ceil(u_cur)
        j += 2
    while j < max_d:
        a_acc += u_cur; j += 1; S[j] = a_acc
        u_cur = DELTA_UP * u_cur - 1 + Fraction(1, 10**12)
    return S
def dp_exact(S, L, parts):
    dp = {0: Fraction(0)}
    for _ in range(parts):
        nd = {}
        for s, v in dp.items():
            for d in range(1, L - s + 1):
                w = v + S[d]
                if nd.get(s + d, -1) < w: nd[s + d] = w
        dp = nd
    return dp[L]

def pin_exact(p, inv, depth):
    rem = d_min - Decimal(p) * inv
    T = Decimal(1) + Decimal(L - p) / rem
    b_pin = math.ceil(T.ln() / Decimal(2).ln())
    return b_pin, dp_exact(arc_table_exact(b_pin, L, depth), L, p + 1)

print("cut candidates at depth 4 (float replay):")
for u_cut in range(bits, bits + 19):
    S_cut = M.build_arc_table(u_cut, L, 4); val_a = S_cut[L]
    inv_cut = Decimal(1) / Decimal((1 << u_cut) - 1)
    if d_min >= Decimal(L) * inv_cut:
        val_b, bp = 0.0, None
    else:
        val_b, bp = float("inf"), None
        for p in range(L):
            rem = d_min - Decimal(p) * inv_cut
            if rem <= 0: break
            u_pin = math.log2(1.0 + float(Decimal(L - p) / rem)); b_pin = math.ceil(u_pin)
            if b_pin <= 115:
                cand = M.max_sum_parts_dp(M.build_arc_table(b_pin, L, 4), L, p + 1, (b_pin, L, 4))
            else:
                cand = (float(p) + (M.DELTA_HI ** (L - p) - 1.0) / (M.DELTA_HI - 1.0)) * u_pin
            if cand < val_b: val_b, bp = cand, (p, b_pin)
    print(f"  u_cut={u_cut}: val_a/a_lo={val_a / a_lo:.9f}  val_b/a_lo={val_b / a_lo:.9f}  best pin (p, B_pin)={bp}")
    if max(val_a, val_b) < a_lo:
        winner = ("cut", u_cut, bp); break
print("winner:", winner)
_, u_cut, (p, b_pin_f) = winner
val_a = arc_table_exact(u_cut, L, 4)[L]
inv_cut = Decimal(1) / Decimal((1 << u_cut) - 1)
b_pin, val_b = pin_exact(p, inv_cut, 4)
assert b_pin == b_pin_f
val = max(val_a, val_b)
print("EXACT: val_a/a_lo = %.12f   val_b/a_lo = %.12f" % (float(val_a / a_lo), float(val_b / a_lo)))
print("EXACT a_max < a_lo ?", val < a_lo, "  a_lo - a_max = %.4e" % float(a_lo - val))
for dd in (6, 10, 14):
    va = arc_table_exact(u_cut, L, dd)[L]; _, vb = pin_exact(p, inv_cut, dd)
    print(f"  same candidate at G2 depth {dd:>2}: val_a/a_lo = {float(va / a_lo):.9f}  val_b/a_lo = {float(vb / a_lo):.9f}")
