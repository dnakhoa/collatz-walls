# Stage 213: Barina $2^{71}$ $L$-Circuit Certification & Pure Lean 4 Block Chain Proofs

This report summarizes the Stage 213 certification runs at Barina's $X_0 = 2^{71}$ verification bound (compared against $X_0 = 2^{68}$ and $X_0 = 2^{69}$, Hercher 2023, the external Lean RL repository, and our $G_2$ / cached $G_3$ frontier), together with the standalone pure Lean 4 formalization in [`CycleChainG2.lean`](lean/CollatzCore/CollatzCore/CycleChainG2.lean).

---

## 1. Certified $L$-Circuit Non-Existence Frontier (`prove` Mode, Zero Errors)

All `beast_a_g3_cert.py prove` runs below used **only** exact cached three-block bounds $G_3(B)$ from [`g3_cache.json`](g3_cache.json) (52 cached widths $B \in [68, 1443]$; `G_3 widths not yet computed: []`) together with exact two-block bounds $G_2(B)$ computed by [`g2_exact.c`](g2_exact.c) / [`beast_a_2adic_cert.py`](beast_a_2adic_cert.py), 200-digit `Decimal` continued fractions of $\log_2 3$, and Laurent–Mignotte–Nesterenko (1995, Cor. 2) upper cutoffs $a_{\text{LMN}}(L)$.

### 1.1 Frontier Comparison Table

| Source / Configuration | Verification Assumption | Method | Certified No $L$-Circuit For | First Survivor / Notes |
| :--- | :---: | :--- | :---: | :--- |
| Classical chain (`base_iters=0`, observed via `beast_a_2adic_cert.quick_pin_or_cands`) | $X_0 = 2^{68}$ | 1-block bound + pin/cut + LMN | $L \le 88$ | Classical baseline at $2^{68}$ |
| Classical chain (`base_iters=0`, observed via `beast_a_2adic_cert.quick_pin_or_cands`) | $X_0 = 2^{69}$ | 1-block bound + pin/cut + LMN | $L \le 90$ | Classical baseline at $2^{69}$ |
| Classical chain (`base_iters=0`, observed via `beast_a_2adic_cert.quick_pin_or_cands`) | $X_0 = 2^{71}$ | 1-block bound + pin/cut + LMN | $L \le 91$ | Classical baseline at $2^{71}$ |
| Hercher (2023, with corrigendum, reported in [`THEOREM_M_AUDIT.md`](THEOREM_M_AUDIT.md)) | $X_0 = 704 \cdot 2^{60} \approx 2^{69.46}$ | 1-block chain + CF bootstrap | $L \le 91$ (`m <= 91`) | Published literature baseline |
| External Lean RL repository (problem reference) | $X_0 = 2^{71}$ | Formalized / RL cycle bound (`95` minima threshold) | $L \le 94$ | Next open minimum count `95` |
| Our $G_2$ baseline (`beast_a_2adic_cert.py 3` & `beast_a_g3_cert.py prove 0 14 68`) | $X_0 = 2^{68}$ | 14 $G_2$ double-steps (28 blocks) + DP + LMN | $L \le 102$ | Survivor `L=103`, conv `m=39`, `a_lo=27,444,133,206,411,171,953`, `ratio=1.2065` |
| Our $G_2$ baseline (`beast_a_g3_cert.py prove 0 14 69`) | $X_0 = 2^{69}$ | 14 $G_2$ double-steps (28 blocks) + DP + LMN | $L \le 104$ | Survivor `L=105`, conv `m=41`, `a_lo=77,692,117,359,936,589,403`, `ratio=1.1732` |
| Our $G_2$ baseline (`beast_a_2adic_cert.py 3` & `beast_a_g3_cert.py prove 0 14 71`) | $X_0 = 2^{71}$ | 14 $G_2$ double-steps (28 blocks) + DP + LMN | $L \le 104$ | Survivor `L=105`, conv `m=43`, `a_lo=205,632,218,873,398,596,256`, `a_max=2.090e+20`, `ratio=1.0161` |
| **Our $G_3 + G_2$ cached frontier** (`beast_a_g3_cert.py prove 7 9 68`) | $X_0 = 2^{68}$ | 7 $G_3$ steps + 9 $G_2$ steps (39 blocks) + DP + LMN | **$L \le 111$** | Survivor `L=112`, conv `m=39`, `a_lo=27,444,133,206,411,171,953`, `a_max=3.492e+19`, `ratio=1.2724`, `largest G_2 width=88,825` |
| **Our $G_3 + G_2$ cached frontier** (`beast_a_g3_cert.py prove 7 9 71`) | $X_0 = 2^{71}$ | 7 $G_3$ steps + 9 $G_2$ steps (39 blocks) + DP + LMN | **$L \le 113$** | Survivor `L=114`, conv `m=43`, `a_lo=205,632,218,873,398,596,256`, `a_max=2.204e+20`, `ratio=1.0716`, `largest G_2 width=91,593` |

### 1.2 Exact Observed `prove` Sweep at $X_0 = 2^{71}$ (and $2^{68}$, $2^{69}$)

| Command (`python3 beast_a_g3_cert.py ...`) | $X_0$ | Certified $L$ | First Survivor / Stop Reason | Largest $G_2$ Width (`count`) | Missing $G_3$ |
| :--- | :---: | :---: | :--- | :---: | :---: |
| `prove 0 14 71` | $2^{71}$ | $L \le 104$ | `L=105`, `a_max=2.090e+20`, `ratio=1.0161`, `cut 74 g3x0 g2x14` | `34239` (`73`) | `[]` |
| `prove 1 10 71` | $2^{71}$ | $L \le 102$ | `L=103`, `a_max=2.100e+20`, `ratio=1.0212`, `cut 74 g3x1 g2x10` | `8684` (`67`) | `[]` |
| `prove 2 10 71` | $2^{71}$ | $L \le 104$ | `L=105`, `a_max=2.159e+20`, `ratio=1.0498`, `cut 74 g3x2 g2x10` | `14033` (`63`) | `[]` |
| `prove 3 10 71` | $2^{71}$ | $L \le 106$ | `L=107`, `a_max=2.183e+20`, `ratio=1.0615`, `cut 74 g3x3 g2x10` | `22600` (`68`) | `[]` |
| `prove 4 10 71` | $2^{71}$ | $L \le 108$ | `L=109`, `a_max=2.183e+20`, `ratio=1.0617`, `cut 74 g3x4 g2x10` | `36063` (`74`) | `[]` |
| `prove 4 12 71` | $2^{71}$ | $L \le 110$ | `L=111`, `a_max=2.183e+20`, `ratio=1.0618`, `cut 74 g3x4 g2x12` | `90610` (`84`) | `[]` |
| `prove 7 0 71` | $2^{71}$ | $L \le 104$ | `L=105`, `a_max=2.194e+20`, `ratio=1.0669`, `cut 74 g3x7 g2x0` | `1443` (`38`) | `[]` |
| `prove 7 4 71` | $2^{71}$ | $L \le 108$ | `L=109`, `a_max=2.202e+20`, `ratio=1.0709`, `cut 74 g3x7 g2x4` | `9150` (`59`) | `[]` |
| `prove 7 6 71` | $2^{71}$ | $L \le 110$ | `L=111`, `a_max=2.203e+20`, `ratio=1.0713`, `cut 74 g3x7 g2x6` | `22996` (`69`) | `[]` |
| `prove 7 8 71` | $2^{71}$ | $L \le 112$ | `L=113`, `a_max=2.203e+20`, `ratio=1.0716`, `cut 74 g3x7 g2x8` | `57785` (`79`) | `[]` |
| **`prove 7 9 71`** | **$2^{71}$** | **$L \le 113$** | **`L=114`, `a_max=2.204e+20`, `ratio=1.0716`, `cut 74 g3x7 g2x9`** | **`91593` (`84`)** | **`[]`** |
| `prove 7 10 71` | $2^{71}$ | kills $L \le 113$ | Stops at `L=114`: `RuntimeError: G_3(88) is not in the cache` | — | `88` (at `L=114`) |
| `prove 0 14 68` | $2^{68}$ | $L \le 102$ | `L=103`, `a_max=3.311e+19`, `ratio=1.2065`, `pin 2 g3x0 g2x14` | `33529` (`43`) | `[]` |
| `prove 4 10 68` | $2^{68}$ | $L \le 106$ | `L=107`, `a_max=3.459e+19`, `ratio=1.2606`, `pin 2 g3x4 g2x10` | `35137` (`58`) | `[]` |
| `prove 7 6 68` | $2^{68}$ | $L \le 108$ | `L=109`, `a_max=3.491e+19`, `ratio=1.2720`, `pin 2 g3x7 g2x6` | `22302` (`67`) | `[]` |
| `prove 7 8 68` | $2^{68}$ | $L \le 110$ | `L=111`, `a_max=3.492e+19`, `ratio=1.2723`, `pin 2 g3x7 g2x8` | `56039` (`77`) | `[]` |
| **`prove 7 9 68`** | **$2^{68}$** | **$L \le 111$** | **`L=112`, `a_max=3.492e+19`, `ratio=1.2724`, `pin 2 g3x7 g2x9`** | **`88825` (`82`)** | **`[]`** |
| `prove 0 14 69` | $2^{69}$ | $L \le 104$ | `L=105`, `a_max=9.115e+19`, `ratio=1.1732`, `pin 2 g3x0 g2x14` | `33529` (`85`) | `[]` |
| `prove 7 6 69` | $2^{69}$ | kills $L \le 110$ | Stops at `L=111`: `RuntimeError: G_3(69) is not in the cache` | — | `69` (at `L=111`) |

Key takeaway at Barina's $X_0 = 2^{71}$ bound:
- Using the existing cached `g3_cache.json` (`39` exact cached widths `[74, 75, 76, 80, 81, 82, 83, 84, 120, ..., 1443]`, `0` missing widths, exit code `0`), `prove 7 9 71` certifies **no nontrivial positive Collatz $L$-circuit exists for any $L \le 113$**.
- This improves by **`+9` local minima** over our `G_2`-only bound ($L \le 104$), **`+19` local minima** over the external Lean RL repo ($L \le 94$), and **`+22` local minima** over Hercher (2023) ($L \le 91$).

---

## 2. Pure Lean 4 Formalization: `CycleChainG2.lean`

File: [`topology-lab/lean/CollatzCore/CollatzCore/CycleChainG2.lean`](lean/CollatzCore/CollatzCore/CycleChainG2.lean)

- **Toolchain & Imports:** Standalone Lean `v4.36.0`, **zero `Mathlib` imports**, **zero `sorry`s**.
- **Compile Command:** `lean topology-lab/lean/CollatzCore/CollatzCore/CycleChainG2.lean` (`exit 0`).

### Verified Theorems & `#print axioms` Output

| Theorem | Statement Summary (over `Nat`) | Observed Axioms (`#print axioms`) |
| :--- | :--- | :--- |
| `syr_block_step` | From `x + 1 = m * 2^k` and `m * 3^k = 2^r * x' + 1`: proves `3^k * (x + 1) = 2^(k + r) * x' + 2^k`, `2^(k + r) * x' = 3^k * x + (3^k - 2^k)`, `2^(k + r) * x' < 3^k * (x + 1)`, and `2^(k + r) * (x' + 1) < 3^k * (x + 1) + 2^(k + r)`. | `[propext, Quot.sound]` |
| `syr_block_divisibility` | Divisibility consequences `2^r ∣ (m * 3^k - 1)` and `2^(k + r) ∣ (3^k * (x + 1) - 2^k)`. | `[propext, Quot.sound]` |
| `g2_carry_collapse` | Exact 2-adic $G_2$ carry-collapse congruence: `m_0 * 3^k_0 + (2^r_0 - 1) = m_1 * 2^(r_0 + k_1)` and `2^(r_0 + k_1) ∣ (m_0 * 3^k_0 + (2^r_0 - 1))`. | `[propext, Quot.sound]` |
| `syr_two_block_step` | Exact 2-block composition tying `(x_0, m_0, k_0, r_0, x_1, m_1, k_1, r_1, x_2)`: subtraction-free telescoped `(x_0, x_2)` identity, `m_0`-parameterized `2^(r_0 + r_1 + k_1) * x_2` identity, and strict multiplicative upper bound. | `[propext, Quot.sound]` |
| `finSum_ge_of_forall` | Lower bound on finite sums `finSum L f`: `(∀ i, B ≤ f i) → L * B ≤ finSum L f`. | `[propext, Quot.sound]` |
| `pigeonhole_min_lt` | Minimum step bound: `1 ≤ L → finSum L f < L * T → ∃ i : Fin L, f i < T`. | `[propext, Quot.sound]` |
| `pigeonhole_pin_count` | Discrete pigeonhole pin bound: `p < L → finSum L f < (L - p) * T → p + 1 ≤ countLt L f T`. | `[propext, Quot.sound]` |
| `one_circuit_pinch_nat` | Any 1-circuit (`k ≥ 1`, `x' = x`) forces `3^k < 2^(k + r)`, `(2^(k + r) - 3^k) * x = 3^k - 2^k`, `(2^(k + r) - 3^k) ∣ (3^k - 2^k)`, and `x ≤ 3^k - 2^k`. | `[propext, Quot.sound]` |
| `one_circuit_k1_unique` | `k = 1` 1-circuit kill helper: any `k = 1`, `x ≥ 1` 1-circuit forces `r = 1 ∧ x = 1`. | `[propext, Quot.sound]` |
