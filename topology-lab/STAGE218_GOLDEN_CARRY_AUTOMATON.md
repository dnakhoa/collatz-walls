# Stage 218: The Golden-Ratio Carry-Drain Law in $\mathbb{Z}[\phi]$, the `101`-Forbidden Carry Automaton, & Carry-Jet Tower

**The Collatz conjecture is not proved here.** Extending Stage 217's Carry-Complex Ring inside [`stage218_golden_carry_lab.py`](stage218_golden_carry_lab.py) (`1.768s`, `exit 0`, zero errors) and machine-checking the algebra in standalone Lean 4 via [`GoldenCarry.lean`](lean/CollatzCore/CollatzCore/GoldenCarry.lean) (`exit 0`, `[propext, Quot.sound]` only):

---

## 1. Theorem CC-1 — Forced `(1 + t)` Prefix & `101`-Forbidden Carry Automaton

For any odd integer $x > 0$ under `3x + 1 = (2x) + x + 1`, the binary carry sequence $(\kappa_0, \kappa_1, \dots)$ of $C_x(t)$ obeys a 2-state deterministic automaton:
1. $\kappa_j \in \{0, 1\}$ at every bit position (`0 / 55,000` violations),
2. **Forced `(1 + t)` prefix:** $\kappa_0 = \kappa_1 = 1$ identically (`0 / 55,000` violations), giving $C_x(t) = 1 + t + t^2 \widehat{C}_x(t)$,
3. **`101`-Forbidden Law:** Whenever incoming carry `1` drops to `0`, both adjacent bits `(prevBit, curBit)` must be `(0, 0)`, forcing the next carry to stay `0` — zero runs always have length $\ge 2$ (**`0 / 55,000`** occurrences of `(1, 0, 1)` across `50,000` odd integers `[1, 100001]` and `5,000` random 64-bit odd integers).

| Sibling (`[1..9999]`, `N = 5,000`) | Base-`0` Prefix $C_0(0)$ | Carry Coeff Range | `101` Occurrences |
| --- | --- | --- | ---: |
| `3x+1` | `[1]` | `[0, 1]` | **`0 / 5,000`** |
| `3x-1` | `[0]` | `[0, 1]` | `0 / 5,000` |
| `3x+5` | `[3]` | `[0, 3]` | `0 / 5,000` |
| `5x+1` | `[1]` | `[0, 1]` | **`2,134 / 5,000` (`42.7%`)** |

*(Multiplying by $q = 3$ forces `101`-avoidance universally; the `(1 + t)` prefix separates `3x+1` cleanly from `3x-1` and `3x+5`.)*

---

## 2. Theorem CC-2 — Exact Golden-Ratio Carry-Drain Identity in $\mathbb{Z}[\phi]$

Specializing the Carry-Complex lift at the golden ratio $t = \phi$ ($\phi^2 = \phi + 1$):
- `t + 1 = phi^2`,
- `1 + (t - 2)(1 + t) = t^2 - t - 1 = 0` (**the `+1` bias vanishes identically!**),
- `t^2 (t - 2) = -1` (**the carry prefactor becomes the exact unit `-1`!**).

Hence at **both** $\phi$ and its conjugate $\bar{\phi} = 1 - \phi = -1/\phi$:
$$\phi^{k_i} P_{T(x)}(\phi) = \phi^2 P_x(\phi) - \widehat{C}_x(\phi) \in \mathbb{Z}[\phi].$$

- **Exact $\mathbb{Z}[\phi]$ Verification (`[1, 20001]`, `10,000` odd ints):**
  - `phi` step mismatches: **`0`**; conjugate `1 - phi` step mismatches: **`0`**; `20`-step `64`-bit orbit telescoping errors: **`0 / 50`**.
  - **Exact `k >= 2` Golden-Ratio Monotonicity (`0` violations):** $P_{T(x)}(\phi) \le P_x(\phi)$ holds unconditionally for all $k \ge 2$ (`strictly <` whenever $k \ge 3$ or $\widehat{C}_x \ne 0$, with exact equality e.g. at `x = 17 -> 13` where $\widehat{C}_{17} = 0$ and `k = 2`).
  - **Golden Carry-Drain Ratio $\rho_\phi(x) := \widehat{C}_x(\phi) / (\phi^2 P_x(\phi))$:**
    - `[3, 20001]`: `k=1`: `mean = 0.1632` `[0.0003, 0.3812]`; `k >= 2`: `mean = 0.1617` `[0.0000, 0.3812]`.
    - `64-bit` (`N = 5,000`): `k=1`: `mean = 0.1893` `[0.0000, 0.3810]`; `k >= 2`: `mean = 0.1898` `[0.0000, 0.3815]` — tightly bounded below $\phi^{-2} = 0.381966\dots$ (`x = 2^m - 1` saturates $\phi^{-2}$, capping $\phi$-expansion growth on `k=1` steps cleanly).
- **Exact $\mathbb{Z}[\phi]$ Cycle Identity:** Along any $a$-step closed cycle with $b = \sum k_i$ halvings:
  $$\bigl(\phi^{2a} - \phi^b\bigr) P_{x_0}(\phi) = \widehat{\mathcal{K}}_{\mathbf{v}}(\phi) = \sum_{i=0}^{a-1} \phi^{2(a-1-i) + t_i} \widehat{C}_i(\phi).$$

---

## 3. Theorem CC-3 — Carry-Jet Derivative & `101`-Forbidden Compression at $\tau_-$

1. **Carry-Jet First Derivative at $t = 2$:** Across all `13` real sibling cycles (`3x+1`, `3x-1`, `3x+5`, `5x+1`), differentiating the polynomial lift at $t = 2$ exposes $\mathcal{K}_{\mathbf{v}}(2)$ directly via
   $$(b 2^{b-1} - a P_q(2)^{a-1} P_q'(2)) x_0 + (2^b - q^a) P'_{x_0}(2) = c W'_{\mathbf{v}}(2) + \mathcal{K}_{\mathbf{v}}(2)$$
   with **`0` integer mismatches**.
2. **`101`-Forbidden Compression at Negative Lens Root $\tau_- \in (-1, -1/2)$:** Because `101010...` is forbidden by Theorem CC-1, evaluating $\widehat{C}_x(\tau_-)$ cuts the worst-case `{0, 1}` ceiling $1/(1 - \tau_-^2)$ down to $1/(1 - \tau_-^4)$:

| `(b, a)` | Negative Root $\tau_-$ | Target $T(\tau_-)$ | Unrestricted `{0,1}` Ceiling | No-`101` Ceiling | Empirical 64-Bit $\widehat{C}_x(\tau_-)$ (`N=5,000`) |
| ---: | ---: | ---: | ---: | ---: | --- |
| `(2, 1)` | `-0.618034` | `0.0000` | `1.6180` | `1.1708` | `[-0.1885, 1.1134]` (`mean = 0.5027`) |
| `(8, 5)` | `-0.580790` | `-0.0941` | `1.5090` | `1.1284` | `[-0.1530, 1.0870]` (`mean = 0.5127`) |
| `(16, 10)` | `-0.580790` | `-0.0941` | `1.5090` | `1.1284` | `[-0.1530, 1.0870]` (`mean = 0.5127`) |
| `(20, 12)` | `-0.587680` | `-0.0749` | `1.5276` | `1.1354` | `[-0.1590, 1.0915]` (`mean = 0.5108`) |

**Honest Remaining Frontier:** While Theorem CC-2 transforms any putative cycle into a clean exact $\mathbb{Z}[\phi]$ equation $(\phi^{2a} - \phi^b) P_{x_0}(\phi) = \widehat{\mathcal{K}}_{\mathbf{v}}(\phi)$ with the `+1` bias completely eliminated, and Theorem CC-1 eliminates `101` carries (halving negative-root lens range), real 64-bit $\widehat{C}_x(\tau_-)$ values (`[-0.16, +1.09]`) still reach the lower negative targets `T(\tau_-) \approx -0.075` and signed cancellation in $W_{\mathbf{v}}(\tau_-)$ remains open.

---

## 4. Machine-Checked Pure Lean 4 Formalization (`GoldenCarry.lean`)

Verified directly with `lean topology-lab/lean/CollatzCore/CollatzCore/GoldenCarry.lean` (`Lean v4.36.0`, zero `Mathlib`, zero `sorry`, `[propext, Quot.sound]` only):
- **Automaton:** `carryStep_le_one`, `carry_forced_c1`, `carry_no_101`.
- **$\mathbb{Z}[\phi]$ Ring & Carry-Drain:** `GoldInt.golden_poly_zero`, `GoldInt.golden_carry_unit`, `golden_step_drain`, `golden_drain_telescope`, `golden_cycle_identity`.
