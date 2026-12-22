# Stage 221: The Janus Horizon-Splice & Cooper-Pair Carry Calculus

**The Collatz conjecture is not proved here.** Companion technical verification report to [`FIVE_WALL_LOCK_MANIFESTO.md`](FIVE_WALL_LOCK_MANIFESTO.md), implemented in [`stage221_janus_holonomy_lab.py`](stage221_janus_holonomy_lab.py) (`3.640s`, `exit 0`, `total_errors=0`) and machine-checked in standalone pure Lean 4 [`JanusHolonomy.lean`](lean/CollatzCore/CollatzCore/JanusHolonomy.lean) (`exit 0`, zero `Mathlib`, zero `Classical.choice`, zero `sorryAx`).

---

## 1. Experiment 1 — Fermionic Cooper-Pair Carry Quantization vs Bosonic Sibling Pile-Up

Computing exact binary multi-addend carries across `55,000` `3x+1` odd integers (`50,000` in `[1, 100001]` + `5,000` 64-bit odd ints) and `5,000` 64-bit siblings:

- **`3x + 1` (`55,000` odd ints):**
  - Cross-check vs `carry_poly_exact`: `0 / 2,000` errors.
  - Pauli exclusion (`kappa_j in {0, 1}`): `pauli_fail = 0`.
  - Bottom anchor (`kappa_0 = kappa_1 = 1`): `anchor_fail = 0`.
  - `hit_101 = 0`, `hit_010 = 0` (including implicit trailing-zero upper MSB boundary).
  - Maximal `1`-packets (`L_m >= 2`): `pkt<2 = 0`; internal `0`-gaps (`G_m >= 2`): `gap<2 = 0`; packet bound `1 <= N_pkt <= (B + 4) // 4`: `N_pkt_bound_fail = 0` (across `5,000` 64-bit ints: `max N_pkt = 11` under cap `16`, `mean = 5.93`).
- **Sibling Contrast (`5,000` 64-bit odd ints + `187, 347` monster cycles):**
  - **`3x - 1`**: `kappa_0 == 1` on `0 / 5,000` 64-bit and `0 / 500` small odd ints (**100% bottom-anchor failure**).
  - **`3x + 3` & `3x + 7`**: **`2,390 / 5,000` (`47.80%`)** bosonic carry pile-up (`max kappa = 2`).
  - **`3x + 5`**: **`1,181 / 5,000` (`23.62%`)** bosonic pile-up (`max kappa = 2`); both `17`-step monster cycles `x0 = 187` and `x0 = 347` suffer **`4 / 17`** bosonic carry pile-up / Cooper-breaking steps (`max_kappa = 2`).
  - **`5x + 1`**: **`4,479 / 5,000` (`89.58%`)** `(1,0,1)` hits and **`4,865 / 5,000` (`97.30%`)** Cooper-pair breaks.

---

## 2. Experiment 2 — Illegal Janus Bit-Reversal Mirror Arithmetic & Non-Canceling `D_Janus`

With $n^{\mathrm{rev}} := 2^{B(n)} P_n(1/2)$, $C_x^{\mathrm{rev}} := 2^{B + \alpha - 1} C_x(1/2)$, $\alpha = B(qx+c) - B(x)$, and $\sigma = \alpha - d_q$:

- **Single-step across `12,000` odd ints (`10k` small + `2k` 64-bit) $\times$ all `4` siblings (`3x+1`, `3x-1`, `3x+5`, `5x+1`):**
  `(q*x + c)^rev == T(x)^rev`, integer $C_x^{\mathrm{rev}} \in \mathbb{Z}$, and $T(x)^{\mathrm{rev}} = q^{\mathrm{rev}} 2^{\sigma} x^{\mathrm{rev}} + c \cdot 2^{B + \alpha} - 3\,C_x^{\mathrm{rev}}$ hold with **`step_errs = 0`**.
- **All `13` Real Cycles & All `62` Primitive `|c| <= 49` (`3 \nmid c`) Positive Cycles (`0` errors):**

| Map & `x_0` | `(a, b)` | Forward `D_fwd = 2^b - q^a` | Janus `D_Janus = (q^rev)^a 2^(b - d_q a) - 1` | Splice `(W_Janus // D_Janus)^rev == x_0` |
| --- | --- | ---: | ---: | --- |
| `3x+1`, `x0=1` | `(1, 2)` | `1` | `5` | Exact (`OK`) |
| `3x-1`, `x0=1` | `(1, 1)` | `-1` | `2` | Exact (`OK`) |
| `3x-1`, `x0=5` | `(2, 3)` | `-1` | `17` | Exact (`OK`) |
| `3x-1`, `x0=17` | `(7, 11)` | `-139` | `34,991` | Exact (`OK`) |
| `3x+5`, `x0=1` | `(1, 3)` | `5` | `11` | Exact (`OK`) |
| `3x+5`, `x0=5` | `(1, 2)` | `1` | `5` | Exact (`OK`) |
| `3x+5`, `x0=19, 23` | `(3, 5)` | `5` | `107` | Exact (`OK`) |
| `3x+5`, `x0=187, 347` | `(17, 27)` | `5,077,565` | `132,239,526,911` | Exact (`OK`) |
| `5x+1`, `x0=1` | `(2, 5)` | `7` | `49` | Exact (`OK`) |
| `5x+1`, `x0=13, 17` | `(3, 7)` | `3` | `249` | Exact (`OK`) |

- Scanning all **`62`** primitive positive `|c| <= 49` (`3 \nmid c`) cycles matching Stage 216 (`x_min < 4000, gcd(x_min, |c|) = 1`): **`62 / 62`** satisfy pure-integer `sigma_i >= 0` Janus Mirror Cycle telescoping and `(W_Janus // D_Janus)^rev == x_0` with **`errors = 0`**.

---

## 3. Experiment 3 — Closed-Horizon Seam Conservation & `a = 41` 64-Bit Stress Test

Across `200` random 64-bit `3x+1` trajectories of convergent length `a = 41`:
- Exact horizon conservation $W_{41} - W_0 = \sum \alpha_i - \sum k_i$ and open-orbit Janus telescoping `mult * r_0 - r_{41} == W_Janus`: **`seam_errs = 0`**.
- Alternating growth prohibition (`sigma_i = 0 => sigma_{i+1} = 1`): **`consec_(0,0)_sigma_errs = 0`**.
- Splice hits `D_Janus | W_Janus` with matching `x_0^rev`: **`0 / 200`**.
- Relative mirror discrepancy `|x_41^rev - x_0^rev| / 2^{B_0}`: `min = 0.8218`, `median = 1.4669` (`11` near-critical orbits with `|b - 65| <= 4` also have `min = 0.8218`).

---

## 4. Machine-Checked Pure Lean 4 Formalization ([`JanusHolonomy.lean`](lean/CollatzCore/CollatzCore/JanusHolonomy.lean))

Compiled cleanly with `lean topology-lab/lean/CollatzCore/CollatzCore/JanusHolonomy.lean` (`exit 0`, zero warnings/errors, zero `Mathlib`, zero `Classical.choice`, zero `sorryAx`):
- **Depend on `[propext]`:** `janusMult_eq`.
- **Depend strictly on `[propext, Quot.sound]`:** `carry_no_101`, `carry_no_010`, `horizon_width_telescope`, `horizon_cycle_conservation`, `janus_mirror_telescope`, `janus_mirror_cycle_law`, `janus_denom_pos`.
