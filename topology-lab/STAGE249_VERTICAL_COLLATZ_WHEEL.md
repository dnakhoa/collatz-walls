# Stage 249: The 90°-Rotated Vertical Collatz Universe (`V_v`), Exact `|D| + 1` Attractor Theorem, Ising-Spin Dual, and the `0/0` Arithmetic Wheel `W_p^(2)`

CORE_AXES: elements of `V_v` are delay-ring spin states `S in {0, 1}^{a + b}` on a valuation ring `v = (v_0, ..., v_{a-1})` (`sum v_i = b`, `D = 2^b - 3^a != 0`). Positivity is encoded as extinction to the all-zero vacuum state `0` (finite-support positive integers `x_i >= 1`), strictly separated from the all-ones freeze state `1` (`3x - 1`) and equatorial limit cycles (`c > 1` siblings). All-prime integrality is encoded in both the vertical charge contraction `2 Q(F_v(S)) = Q(S) + D b_0` (from the `c = 1` spark) and the `0/0`-totalized arithmetic wheel `W_p^(2)` resolving `(c N_w) / D` at every `p || D`.
KILL_GATE_1_STAGE: (a) Theorem 249-1 must reproduce all `65` primitive `|c| <= 49` cycles exactly (`0` vacuum for own `c > 0`, all-ones freeze for `3x-1`, non-zero equatorial period dividing `ord_c(2)` for `c > 1` run at `c = 1`); (b) Theorem 249-2 must satisfy `2 Q(F_v(S)) == Q(S) + D b_0` on 100% of `Omega_v`, `sum(cycle_lengths) == |D| + 1`, and `|B_v(0)| == |B_v(1)|` on all `14` rings with `a + b <= 14`; (c) Theorem 249-3 (Ising-spin dual) must hold identically on all `8` spin triples and all `65` cycles; (d) Theorem 249-4 (wheel-jet division) must resolve `0/0` to `x_0 mod p` on `3x-1` (`17`), `3x+5` (`187, 347`), and `3x+29` (`3811, 7055`), while honestly measuring pole vs finite frequency on non-cycle words.

**The Collatz conjecture is not proved here.** This stage invents a genuinely non-classical universe where three familiar rules of arithmetic are deliberately dropped:
1. **No `3x`, no `/2`, no `D` in the local law (90° rotation `V_v`):** Space is the cycle index `i in Z/aZ`, **time is the bit height `j = 0, 1, 2, ...`**. Every tick runs a pure local **`XOR + MAJ_3`** delay-ring operator.
2. **Real-valued coupled spin geometry (Ising-spin dual):** `XOR` becomes multiplication and `MAJ_3` becomes an exact *linear* difference law, opening a continuous non-Euclidean spin deformation `s_i, tau_i in [-1, 1]`.
3. **`0/0` is a normal finite number (Arithmetic Wheel `W_p^(2)`):** For every prime `p || D`, dividing `0` by `0` in `Z / p^2 Z` evaluates to the ordinary residue `((N/p)(D/p)^{-1}) mod p`, while non-cycles evaluate to the wheel pole `INF`.

Lab: [`stage249_vertical_collatz_wheel_lab.py`](stage249_vertical_collatz_wheel_lab.py), **`checks=22568`, `total_errors=0`, `exit 0`**.

---

## 1. Theorem 249-1 — The 90°-Rotated Vertical Majority-Delay Universe `V_v`

Fix a valuation ring `v = (v_0, ..., v_{a-1})` (`v_i >= 1`, `sum v_i = b`, `D = 2^b - 3^a != 0`). At tick `j = 0`, ignite the **all-ones spark** `b_i(0) = 1`, `kappa_i(0) = (1 + (c & 1)) >> 1` (with `b_i(j) = 0` for `j < 0`). For every tick `j >= 1` (`c_j = (c >> j) & 1`):

- `b_i(j) = (b_i(j-1) ^ kappa_i(j-1) ^ b_{i+1}(j - v_i) ^ c_j) & 1`
- `kappa_i(j) = (b_i(j) + b_i(j-1) + kappa_i(j-1) + c_j - b_{i+1}(j - v_i)) >> 1`

For `c = 1` and `j >= 1` (`c_j = 0`), this reduces to **pure `XOR` and `MAJ_3`**:
`b_i(j) = b_i(j-1) ^ kappa_i(j-1) ^ b_{i+1}(j - v_i)`,
`kappa_i(j) = MAJ_3(b_i(j-1), kappa_i(j-1), 1 - b_{i+1}(j - v_i))`.

**Proof of equivalence (by hand):** The bit-equation `b_i(j) + b_i(j-1) + c_j + kappa_i(j-1) = b_{i+1}(j - v_i) + 2 kappa_i(j)` is identical to `3 x_i + c = 2^{v_i} x_{i+1}` summed over `2^j`. A finite-support positive integer solution `(x_0, ..., x_{a-1})` exists iff `b_i(j) = kappa_i(j) = 0` for all sufficiently large `j`, i.e., iff the spark **extinguishes to the all-zero vacuum `0`**.

**Verified across ALL `65/65` primitive `|c| <= 49` cycles (`0` errors):**
- `3x + 1` (`x = 1`, `v = (2,)`): extinguishes to **`VACUUM(0)`** at `t_0 = 4`, reconstructing `x_0 = 1`.
- `3x - 1` (`3` primitive cycles: `x = 1, 5, 17`): ALL absorb into the **`FREEZE(1)`** all-ones pole (`period = 1`), NEVER `VACUUM(0)`.
- `c > 1` (`45` primitive cycles):
  - When run at `c = 1`, ALL `45/45` enter **non-zero equatorial limit cycles** with vertical period dividing `ord_c(2)` (`3x+5` at `187, 347` -> `period = 4`; `3x+17` at `23` -> `period = 8`; `3x+23` at `41` -> `period = 11`; `3x+29` at `3811, 7055` -> `period = 28`).
  - When run with their *own* `c > 0`, ALL `45/45` extinguish to **`VACUUM(0)`** and reconstruct the exact integer orbit `x_0, ..., x_{a-1}` bit-by-bit!

---

## 2. Theorem 249-2 — Exact `|D| + 1` Attractor Theorem & Vertical Charge Contraction

On the full finite state space `Omega_v = {0, 1}^{a + b}` (each cell `i` holds buffer `b_i(j), ..., b_i(j - v_{i-1} + 1)` and carry `kappa_i(j)`), define the local charge
`q_i(S) = sum_{t=1}^{v_i} 2^{v_i - t} b_{i+1}(j + 1 - t) - (b_i(j) + kappa_i(j))`
and global vertical charge `Q(S) = sum_{i=0}^{a-1} 3^{a-1-i} 2^{v_0 + ... + v_{i-1}} q_i(S)`.

**Theorem 249-2 (by hand, verified on 100% of `Omega_v` across 14 rings, `0` errors):**
1. **Exact dyadic contraction:** For every state `S in Omega_v` and tick `S -> F_v(S)` emitting `b_0(j+1)`:
   **`2 Q(F_v(S)) = Q(S) + D b_0(j+1)`**  *(equivalently `Q(S_j) = -D x_0^{(>= j+1)}`, so `x_0^{(>= j+1)} = b_0(j+1) + 2 x_0^{(>= j+2)}`!)*.
2. **Exact attractor count:** The sum of all cycle lengths of `F_v` on `Omega_v` is **`|D| + 1`** (the periodic states are in exact bijection with the residue classes `{-|D|, ..., -1, 0}` for `D > 0`).
3. **Exact spin-flip symmetry:** Bitwise complement `S -> ~S` satisfies `F_v(~S) = ~F_v(S)` and `Q(~S) = D - Q(S)`, swapping the vacuum basin `B_v(0)` and all-ones basin `B_v(1)` with **`|B_v(0)| == |B_v(1)|`**.
4. **Exact vacuum-basin law:** **`B_v(0) = { S in Omega_v : D | Q(S) and Q(S) / D <= 0 }`** (equivalently `x_0^{(>= j+1)} in Z_{>= 0}`).

| `v` | `(a, b)` | `D` | `\|Omega\|` | `\|B(0)\|` | `d_max` | `#cyc` | `sum C` | `GoE%` | `maxIn` | `spark in B(0)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `(2,)` | `(1, 2)` | `+1` | `8` | `4` | `3` | `2` | **`2`** | `25.0%` | `2` | **`True`** |
| `(3,)` | `(1, 3)` | `+5` | `16` | `2` | `1` | `3` | **`6`** | `25.0%` | `2` | `False` |
| `(1, 2)` | `(2, 3)` | `-1` | `32` | `16` | `5` | `2` | **`2`** | `37.5%` | `3` | `False` |
| `(1, 3)` | `(2, 4)` | `+7` | `64` | `5` | `3` | `4` | **`8`** | `37.5%` | `3` | `False` |
| `(2, 2)` | `(2, 4)` | `+7` | `64` | `6` | `3` | `4` | **`8`** | `43.8%` | `4` | **`True`** |
| `(2, 3)` | `(2, 5)` | `+23` | `128` | `4` | `1` | `4` | **`24`** | `43.8%` | `4` | `False` |
| `(1, 4)` | `(2, 5)` | `+23` | `128` | `4` | `2` | `4` | **`24`** | `37.5%` | `3` | `False` |
| `(1, 2, 2)` | `(3, 5)` | `+5` | `256` | `26` | `5` | `3` | **`6`** | `53.1%` | `6` | `False` |
| `(1, 1, 3)` | `(3, 5)` | `+5` | `256` | `26` | `5` | `3` | **`6`** | `46.9%` | `5` | `False` |
| `(2, 2, 2)` | `(3, 6)` | `+37` | `512` | `10` | `3` | `3` | **`38`** | `57.8%` | `8` | **`True`** |
| `(1, 2, 3)` | `(3, 6)` | `+37` | `512` | `9` | `3` | `3` | **`38`** | `53.1%` | `6` | `False` |
| `(1, 1, 2, 2)` | `(4, 6)` | `-17` | `1024` | `33` | `5` | `4` | **`18`** | `60.2%` | `10` | `False` |
| `(1, 2, 2, 2)` | `(4, 7)` | `+47` | `2048` | `25` | `3` | `4` | **`48`** | `64.8%` | `12` | `False` |
| `(1, 1, 2, 3)` | `(4, 7)` | `+47` | `2048` | `25` | `4` | `4` | **`48`** | `60.2%` | `10` | `False` |

The Collatz conjecture for cycles becomes: **the single all-ones spark `S_spark` never lies in the vacuum basin `B_v(0)`** for any non-repeating `v` with `D > 0` (except `v = (2,)`).

---

## 3. Theorem 249-3 — The Ising-Spin Dual & Pole-to-Pole Magnetization Tunneling

Under `u -> sigma = 1 - 2u in {+1, -1}` (`+1` = North Pole vacuum, `-1` = South Pole spark), the `c = 1` vertical law becomes a **coupled multiplicative + linear spin system**:
- **Multiplicative law:** `s_i(j) = s_i(j-1) * tau_i(j-1) * s_{i+1}(j - v_i)`
- **Linear law:** `2 tau_i(j) - tau_i(j-1) = s_i(j) + s_i(j-1) - s_{i+1}(j - v_i)`

Verified on `8/8` spin triples and all `65` primitive cycles (`0` errors). Measuring mean magnetization `m(j) = (1 / (2a)) sum_i (s_i(j) + tau_i(j))` from `m(0) = -1`:
- **`3x + 1` (`x = 1`):** tunnels `-1.00 -> +1.00` (North Pole vacuum).
- **`3x - 1` (`x = 5, 17`):** reaches `+0.500` / `+0.286`, then collapses back to South Pole **`-1.00`**.
- **`3x + 5` (`187, 347`) and `3x + 29` (`3811, 7055`) at `c = 1`:** trap near the equator (`tail mean = +0.000`, matching 50 random rings of the same `(a, b)` within `|z| <= 0.21`).

---

## 4. Theorem 249-4 — The `0/0`-Totalized Arithmetic Wheel `W_p^(2)`

For any odd prime `p || D = 2^b - 3^a`, define **Wheel-Jet division** over `Z / p^2 Z`:
- If `p \nmid N`: return the wheel pole **`INF`** (`division by zero`).
- If `p | N`: return the **normal finite residue** `((N // p) * (D // p)^{-1}) mod p` (resolving **`0 / 0`** to a definite number!).

**Verified across EVERY cyclic rotation (`0` errors):**
- `3x - 1`, `x = 17` (`p = 139`): `0/0` resolves to `x_0 = 17 mod 139` across all `7/7` shifts.
- `3x + 5`, `x = 187, 347` (`p in {71, 14303}`): `0/0` resolves to `45, 187` and `63, 347` across all `17/17` shifts.
- `3x + 29`, `x = 3811, 7055` (`D(41, 65) / 29 = 19 * 17021 * 44835377399`): `0/0` resolves to `x_0 mod p` across **all `41/41` shifts at all three primes** (`19, 17021, 44835377399`)!
- On `500` random non-cycle words: `(7, 11), p = 139` gives `481 INF, 19 finite`; `(17, 27), p = 71` gives `494 INF, 6 finite` (expected `7.0`).

---

## 5. Honest Six-Wall Audit & Next Frontier (`Stage 250+`)

| Mechanism | What It Unlocks | Honest Limit / Next Question |
|---|---|---|
| `V_v` (90° rotation) | Removes `3x`, `/2`, and `D` from the local rule; turns cycles into vacuum extinction; `|D| + 1` exact attractors; `GoE%` climbs to `64.8%` | `S_spark in B_v(0)` is still equivalent to `Q(S_spark) / D in Z_{<= 0}` (`W3/W4`) |
| Ising-Spin Dual | Turns `MAJ_3` into an exact *linear* difference law; permits continuous non-Euclidean spin deformation `s_i, tau_i in [-1, 1]` | Unsolved: does a continuous spin-energy/Lyapunov barrier forbid `(-1, -1) -> (+1, +1)` tunneling for non-repeating `v` with `D > 0`? |
| `W_p^(2)` Arithmetic Wheel | Literally makes `0/0` a normal finite element `((N/p)(D/p)^{-1}) mod p` at every `p || D` | Single-prime wheel hits finite values on `~1/p` of random words; still needs simultaneous all-prime consistency (`W4`) |

**Stage 250+ target:** Investigate whether the **continuous non-Euclidean relaxation** of the Ising-spin dual (`s_i, tau_i in [-1, 1]`, or lifted to `SU(2)/S^1` phase spins with the exact linear law preserved!) or the **non-invertible Garden-of-Eden preimage tree of `V_v`** forbids `(-1, -1) -> (+1, +1)` pole-to-pole tunneling (breaking `Q(S_spark)` divisibility via a topological/energetic invariant).

## 6. Rigour Boundary
- By hand: Theorems 249-1, 249-2 (`2 Q(F_v(S)) = Q(S) + D b_0`, `|D| + 1` attractors, spin-flip symmetry), 249-3, and 249-4. Not formalized in Lean.
- Exact integers: `22,568` checks, `0` errors across all `65` primitive cycles, all `2^{a+b}` states of `14` rings (`a + b <= 14`), `8/8` spin triples, and all shifts of `3x-1` (`17`), `3x+5` (`187, 347`), `3x+29` (`3811, 7055`).
