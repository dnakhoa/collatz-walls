#!/usr/bin/env python3
"""
Stage 22 -- second, independent implementation of the two-block lemma G_2(B),
used to cross-check every width the L-circuit certificate relies on.

Independence.  Nothing here calls the original G_2 code paths:
  * Type C (the O(B^2) part) is `g2_second.c`, written from the definition
    with a different technique (exact limb windows + exact borrow comparison).
  * Case 1, Type A and Type B are computed below straight from the definition
    of a circuit block with Python big integers (no congruence shortcuts).
The only shared ingredient is the mathematics of the case split, which
`check_against_bruteforce` validates against all odd x_0 < 2^B for small B.

  S1  this implementation vs brute force from the definition, B = 4..18
  S2  this implementation vs the certificate's cached G_2 values, all widths

Run:  python3 beast_a_second_impl.py          (about 2 minutes; --quick runs S1 only)
"""
from __future__ import annotations

import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

HERE = Path(__file__).resolve().parent
DM1 = 0.5849625007211563  # strictly above log2(3) - 1


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def log2_up(m: int) -> float:
    """Upper bound on log2(m) for a positive integer of any size."""
    bl = m.bit_length()
    if bl <= 52:
        return math.log2(m)
    shift = bl - 52
    return shift + math.log2((m >> shift) + 1)


def build(workdir: Path) -> Path:
    exe = workdir / "g2_second"
    res = subprocess.run(["cc", "-O3", "-Wall", "-Wextra", "-o", str(exe), str(HERE / "g2_second.c"), "-lm"],
                         capture_output=True, text=True)
    if res.returncode != 0 or res.stderr.strip():
        raise RuntimeError(f"compile failed or warned:\n{res.stderr}")
    return exe


def type_c(exe: Path, widths: List[int]) -> Dict[int, Tuple[int, float]]:
    """Run g2_second on the widths; settle any H == 0 pairs exactly in Python."""
    out = subprocess.run([str(exe)] + [str(b) for b in widths], capture_output=True, text=True, check=True).stdout
    res: Dict[int, Tuple[int, float]] = {}
    pending: Dict[int, List[Tuple[int, int]]] = {}
    for line in out.splitlines():
        f = line.split()
        if f[0] == "UNRESOLVED":
            pending.setdefault(int(f[1]), []).append((int(f[2]), int(f[3])))
        elif f[0] == "C2":
            res[int(f[1])] = (int(f[2]), float(f[6]))
    for B, pairs in pending.items():
        a2, u2 = res[B]
        for k0, r0 in pairs:
            w = B - k0
            m0 = (-((1 << r0) - 1) * pow(3, -k0, 1 << w)) % (1 << w)
            y0 = m0 * 3 ** k0 - 1
            if m0 % 2 == 0 or v2(y0) != r0:
                continue
            k1 = v2((y0 >> r0) + 1)
            a2 = max(a2, k0 + k1)
            u2 = max(u2, k0 + log2_up(m0) + DM1 * (k0 + k1) - r0 - 1.0)
        res[B] = (a2, u2)
    return res


def types_a_b_case1(B: int) -> Tuple[int, float]:
    """Case 1 bound, Type A (x_0 = 2^B - 1) and Type B (r_0 >= B - k_0), from the definition."""
    a2 = B - 2
    u2 = B + DM1 * (B - 2) - 2.0
    # Type A: one explicit integer
    y0 = 3 ** B - 1
    r0 = v2(y0)
    k1 = v2((y0 >> r0) + 1)
    a2 = max(a2, B + k1)
    u2 = max(u2, B + DM1 * (B + k1) - r0 - 1.0)
    # Type B: for each k_0 the unique m_0 < 2^w with 2^w | m_0 3^{k_0} - 1.
    # 3^{-k_0} mod 2^B is carried along by one multiplication per step (a fresh
    # modular inverse per k_0 costs hours at B ~ 33,000); the assert below
    # re-establishes the defining property of m_0 from scratch every time.
    p3 = 1
    mask_b = (1 << B) - 1
    inv3 = pow(3, -1, 1 << B)
    inv = 1
    for k0 in range(1, B):
        p3 *= 3
        inv = (inv * inv3) & mask_b
        w = B - k0
        m0 = inv & ((1 << w) - 1)
        y0 = m0 * p3 - 1
        r0 = v2(y0)
        assert r0 >= w and m0 % 2 == 1
        k1 = v2((y0 >> r0) + 1)
        a2 = max(a2, k0 + k1)
        u2 = max(u2, k0 + log2_up(m0) + DM1 * (k0 + k1) - r0 - 1.0)
    return a2, u2


def g2_second(exe: Path, widths: List[int]) -> Dict[int, Tuple[int, float]]:
    c = type_c(exe, widths)
    out = {}
    for B in widths:
        a_ab, u_ab = types_a_b_case1(B)
        out[B] = (max(a_ab, c[B][0]), max(u_ab, c[B][1]))
    return out


# --------------------------------------------------------------------------
# S1: against brute force from the definition
# --------------------------------------------------------------------------
def check_against_bruteforce(exe: Path, b_max: int = 18) -> None:
    print("=" * 78)
    print("S1: second implementation vs exhaustive enumeration (all odd x_0 < 2^B)")
    print("=" * 78)
    widths = list(range(4, b_max + 1))
    mine = g2_second(exe, widths)
    print(f"{'B':>3} {'A_2 brute':>10} {'A_2 second':>11} {'u_2 brute':>12} {'u_2 second':>12}")
    for B in widths:
        best_a, best_u = B - 2, B + DM1 * (B - 2) - 2.0
        for x0 in range(1, 1 << B, 2):
            k0 = v2(x0 + 1)
            m0 = (x0 + 1) >> k0
            y0 = m0 * 3 ** k0 - 1
            r0 = v2(y0)
            k1 = v2((y0 >> r0) + 1)
            if k0 + k1 > best_a:
                best_a = k0 + k1
            if k0 + r0 + k1 >= B:  # outside Case 1: the lemma's height formula
                u = k0 + math.log2(m0) + DM1 * (k0 + k1) - r0 - 1.0
                if u > best_u:
                    best_u = u
        a2, u2 = mine[B]
        print(f"{B:>3d} {best_a:>10d} {a2:>11d} {best_u:>12.6f} {u2:>12.6f}")
        assert a2 == best_a and abs(u2 - best_u) < 1e-9, (B, a2, best_a, u2, best_u)
    print("\nIdentical at every width: the case split and both code paths reproduce the definition.")


# --------------------------------------------------------------------------
# S2: against the values the certificate actually used
# --------------------------------------------------------------------------
def check_against_certificate(exe: Path) -> None:
    import beast_a_2adic_cert as M
    import beast_a_audit as A

    print("\n" + "=" * 78)
    print("S2: second implementation vs the certificate's G_2 values, every width used")
    print("=" * 78)
    M.compile_g2_binary()
    M.G2_CACHE.clear()
    for bits in (68, 71):  # replays the full certificate, filling the G_2 cache
        last, surv, _, _ = A.frontier(bits, A.a_lmn_corrected, True)
        print(f"certificate replay at 2^{bits}: no L-circuit for L <= {last}; first survivor L = {surv[0]}")
    widths = sorted(M.G2_CACHE)
    print(f"widths used: {len(widths)}, from {widths[0]} to {widths[-1]:,d}")
    t0 = time.time()
    mine = g2_second(exe, widths)
    print(f"second implementation finished in {time.time() - t0:.0f}s")

    worst_u, big = 0.0, 0
    for B in widths:
        cert_u2, cert_a2, _ = M.G2_CACHE[B]
        a2, u2 = mine[B]
        # the certificate pads its height bound by 1e-8 * B; ours is unpadded
        diff = cert_u2 - 1e-8 * B - u2
        assert a2 == cert_a2, f"A_2 mismatch at B={B}: second {a2} vs certificate {cert_a2}"
        assert abs(diff) < 1e-7, f"u_2 mismatch at B={B}: second {u2} vs certificate {cert_u2}"
        worst_u = max(worst_u, abs(diff))
        big += B > 5500
    print(f"A_2 identical on all {len(widths)} widths; max |u_2 difference| = {worst_u:.2e}")
    print(f"this includes the {big} widths above 5,500 that previously rested on g2_exact.c alone.")
    print("\nPrinted table for the 28-block ladder from B = 74:")
    print(f"{'B':>7} {'A_2':>7} {'A_2 - B':>8} {'u_2 (unpadded)':>16}")
    B = 74
    for _ in range(14):
        if B not in mine:
            mine.update(g2_second(exe, [B]))
        a2, u2 = mine[B]
        print(f"{B:>7,d} {a2:>7,d} {a2 - B:>8d} {u2:>16.6f}")
        B = math.ceil(u2 + 1e-8 * B)


def main() -> None:
    t0 = time.time()
    with tempfile.TemporaryDirectory(prefix="g2_second_") as tmp:
        exe = build(Path(tmp))
        check_against_bruteforce(exe)
        if "--quick" not in sys.argv:
            check_against_certificate(exe)
    print(f"\nAll checks passed in {time.time() - t0:.0f}s.")


if __name__ == "__main__":
    main()
