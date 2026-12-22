# Stage 248: `H_+` — The Free-Boundary Carry-Horizon Hyperalgebra Targeting All Six Walls (`W1–W6`) Simultaneously

CORE_AXES: elements of `H_+` are finite-support positive odd bit-states `(B, b_0..b_B)` with `b_0 = b_B = 1` (no zero, no negation, no infinite 2-adic tails, no complex phase). The morphism `T_c` obeys the subtraction-free two-boundary carry law `b_j(x) + b_{j-1}(x) + b_j(c) + kappa_{j-1} = b_{j-v}(x') + 2 kappa_j` (for `c > 0`; adapted to `x + 2x = 2^v x' + |c|` for `c < 0`), coupling the bottom injection `b_j(c)` (fermionic Cooper-pair exclusion for `c = +1`) directly to the top vacuum horizon `b_j = 0` for `j > B` and `B_{i+1} - B_i = alpha_i - v_i`.
KILL_GATE_1_STAGE: (a) Theorem 248-1 (0th and 1st bit-moment carry conservation laws) and discrete Green's identity must hold in exact integers on all 65 primitive `|c| <= 49` cycles, `5x+1` (`13, 17`), and `100` open 40-bit trajectories (`0` errors); (b) Theorem 248-2 must confirm 100% fermionic carry exclusion for `c = +1` vs explicit breaks on `3x-1`, `3x+5` (`187, 347`), `3x+29` (`3811, 7055`), and `5x+1`; (c) Part C must honestly test cross-boundary (`MSB <-> LSB`) observables against `100` open 40-bit trajectories, `50` synthetic 40-bit adjacent-coprime cyclic walks (`a = 41`), AND a bit-length-matched `Open12-13` control, reporting which survive scale invariance (`G3`) and which collapse.

**The Collatz conjecture is not proved here.** Lab: [`stage248_horizon_carry_hyperalgebra_lab.py`](stage248_horizon_carry_hyperalgebra_lab.py), **`checks=27038`, `total_errors=0`, `exit 0`**.

---

## 1. Why Existing Mathematics Hits a Wall — And the Design of `H_+`

Across Stages 1–246, every classical framework hit at least one pin of the **Six-Wall Lock (`W1–W6`)**:
- **`W1` (Probabilistic / Measure / Analytic):** Leaves zero-density or Hausdorff-dimension-`< 1` survivor sets; blind to single cycles.
- **`W2` (Negation / Sign Symmetry):** `x -> -x` conjugates `3x+1` to `3x-1`, which has cycles through `-1, -5, -17`.
- **`W3` (Ring-Based Small Divisors — Conserved Charge, Stage 245 Theorem C):** In *any* commutative ring `R_P = Z[t]/(P)` with uniformizer `t | 2` where the cycle condition is `D | c N_w` and `D | (t - 2)`, `R_P/(D)` maps onto a quotient of `Z/D(2)` and `prod |1 - mu| <= |1 - 3^a/2^b|`.
- **`W4` (Scalar Rescaling & Residue Blindness):** Classical algebraic systems identify `3x+c` with `c` times `3x+1` (Stage 242 Theorem D-1), allowing periodic 2-adic rational solutions (`187/5, 3811/29`), and Euclidean relaxations of `sum beta_j z_j == 0 (mod D_red)` collapse once `L >= 3` (Stage 246 Part C).
- **`W5` (Finite-State Locality):** Fixed-window local rules cannot see the distance `B` to the top bit.
- **`W6` (Complex Phase Oscillation, Stage 246 Theorem 246-B2):** In non-uniform negative-drift twins like `Z[sqrt(-2)]` (`P = t^2 + 2`), the linear cross-term `2(u - 2v)` oscillates in sign across odd steps (`norm ratio 1.4273..1.6914`, straddling `1.5`), producing a nontrivial 2-circuit 13-cycle despite negative average drift.

### Axiomatic Definition of `H_+` (Free-Boundary Carry-Horizon Hyperalgebra)
`H_+` is built deliberately to avoid being a commutative ring, a fixed-modulus quotient, or a complex-embedded lattice:
1. **Objects:** Finite-support positive odd bit-states `x = (B, b_0, ..., b_B)` with `b_0 = b_B = 1`, `b_j in {0, 1}`, and vacuum `b_j = 0` for all `j > B`. (No `0`, no `-x`, no infinite 2-adic tails, no complex phase.)
2. **Morphisms (`T_c`):** A single odd step sends `(x) -> (x', kappa, v, alpha)` obeying the exact subtraction-free two-boundary carry conservation law (`c > 0` odd, `kappa_{-1} = 0`):
   `b_j(x) + b_{j-1}(x) + b_j(c) + kappa_{j-1} = b_{j-v}(x') + 2 kappa_j`  for all `j >= 0`,
   with `v = min{j >= 1 : b_j(3x + c) = 1}`, `B' - B = alpha - v`, and `alpha = B(3x + c) - B(x)`.
   (For `c < 0`, write subtraction-free `x + 2x = 2^v x' + |c|` with paired carry sequences `kappa_lhs, kappa_rhs`.)
3. **Why `H_+` Structurally Clears `W1–W6` Simultaneously:**

| Wall | How `H_+` Breaks It by Construction |
|---|---|
| `W1` | Exact pointwise integer bit-sheet; zero measure or density assumptions |
| `W2` | No negative states `-x` and no subtraction; `3x-1` requires a paired RHS carry sheet |
| `W3` | Non-ring hyperalgebra; no `D = 2^b - 3^a` divisor factorization or `R_P/(D)` quotient |
| `W4` | Breaks scalar rescaling `x -> c x` via fermionic vs bosonic carry exclusion (`c = +1` vs `c >= 3`); forbids periodic 2-adic tails (`187/5, 3811/29`) via finite top vacuum |
| `W5` | Every morphism couples LSB `j = 0` (bottom injection) and MSB `j = B` (top vacuum horizon `B_{i+1} - B_i = alpha_i - v_i`) in one object |
| `W6` | Strict real positivity `x > 0` (monotone odd-step growth `> 3/2`) excludes complex phase cancellation |

---

## 2. Proved Exact Theorems Inside `H_+` (`checks=27038`, `total_errors=0`)

### Theorem 248-1 (0th & 1st Bit-Moment Carry Conservation Laws, by hand)
Write `s_2(n) = sum_j b_j(n)`, `M_1(n) = sum_j j b_j(n)`, `C_c(x) = sum_j kappa_j`, `K_1(x) = sum_j j kappa_j`.
1. **For every step (`3x + c = 2^v x'`, `c > 0` odd):**
   - `C_c(x) = 2 s_2(x) + s_2(c) - s_2(x')`.
   - `K_1(x) - M_1(x) = (M_1(x) - M_1(x')) + 3 s_2(x) + s_2(c) + M_1(c) - (v + 1) s_2(x')`.
   *(For `5x + c`: replace `3 s_2(x)` with `4 s_2(x)`, since `M_1(4x) = M_1(x) + 2 s_2(x)`.)*
2. **Around any closed positive cycle (`c > 0`):**
   - `sum_i (C_c(x_i) - s_2(x_i)) = a * s_2(c)`.
   - `sum_i (K_1(x_i) - M_1(x_i)) = a * (s_2(c) + M_1(c)) + sum_i (2 - v_i) * s_2(x_{i+1})`.
3. **Mirror laws for `c < 0` (`d = |c| > 0`, `x + 2x = 2^v x' + d`):**
   - `sum_i (C_lhs - C_rhs - s_2(x_i)) = -a * s_2(d)`.
   - `sum_i (K_{1,lhs} - K_{1,rhs} - M_1(x_i)) = -a * (s_2(d) + M_1(d)) + sum_i (2 - v_i) * s_2(x_{i+1})`.
4. **Discrete Green's identity on the Top Horizon:**
   Around any closed cycle, `sum_i alpha_i = sum_i v_i = b` and
   `2 * sum_i B_i (alpha_i - v_i) = - sum_i (alpha_i - v_i)^2`.

*Verified in exact integers on ALL `65/65` primitive `|c| <= 49` cycles, `5x + 1` (`13, 17`), `100` open 40-bit `3x + 1` trajectories, and `100` open 12–13 bit `3x + 1` trajectories (`0` errors).*

### Theorem 248-2 (Fermionic Carry Exclusion for `c = +1` vs Siblings, by hand + verified)
For `c = +1`, `b_j(x) + b_{j-1}(x) + kappa_{j-1} = b_{j-v}(x') + 2 kappa_j` forces:
1. `kappa_j in {0, 1}` (no pile-up),
2. `kappa_0 = kappa_1 = 1` (bottom anchor),
3. no `(1, 0, 1)` (if `kappa_{j-1}=1, kappa_j=0`, then `b_j = b_{j-1} = 0`, forcing `kappa_{j+1} = 0`),
4. no `(0, 1, 0)` (if `kappa_{j-1}=0, kappa_j=1`, then `b_j = b_{j-1} = 1`, forcing `kappa_{j+1} = 1`, including at the top horizon `j = B`).

| Map / Cycle | `(a, b)` | `max kappa` | `k_0 = 0` | `(1,0,1)` | `(0,1,0)` | `alpha` range | Sturmian Hamming |
|---|---|---:|---:|---:|---:|---|---:|
| `3x+1`, `4,101` steps (`x=1` + 100 open 40-bit) | — | **`1`** | **`0`** | **`0`** | **`0`** | `(1, 2)` | `0` (on `x=1`) |
| `3x-1`, `x = 5` | `(2, 3)` | `1` | **`2`** | `0` | `0` | `(1, 2)` | `0 / 2` |
| `3x-1`, `x = 17` | `(7, 11)` | `1` | **`7`** | `0` | `0` | `(1, 2)` | `0 / 7` |
| `3x+5`, `x = 187` | `(17, 27)` | **`2`** | `0` | `0` | `0` | `(1, 2)` | **`0 / 17`** |
| `3x+5`, `x = 347` | `(17, 27)` | **`2`** | `0` | `0` | `0` | `(1, 2)` | **`0 / 17`** |
| `3x+17`, `x = 23` | `(18, 31)` | **`2`** | `0` | **`1`** | **`1`** | `(1, 2)` | `5 / 18` |
| `3x+23`, `x = 41` | `(26, 43)` | **`2`** | `0` | **`2`** | `0` | `(1, 2)` | `8 / 26` |
| `3x+29`, `x = 3811` | `(41, 65)` | **`2`** | `0` | `0` | `0` | `(1, 2)` | **`0 / 41`** |
| `3x+29`, `x = 7055` | `(41, 65)` | **`2`** | `0` | `0` | `0` | `(1, 2)` | **`0 / 41`** |
| `5x+1`, `x = 13` | `(3, 7)` | `1` | `0` | **`2`** | **`2`** | `(2, 3)` | N/A |
| `5x+1`, `x = 17` | `(3, 7)` | `1` | `0` | **`1`** | **`2`** | `(2, 3)` | N/A |

**Sturmian Top-Cocycle Rigidity:** Across all `30` positive cycles with `alpha in {1, 2}`, **`20 / 30`** have **exact Hamming distance `0`** from a mechanical Sturmian word of slope `delta = log2(3) - 1` — including `3x+13 (131)` (`0/15`), `3x+5 (187, 347)` (`0/17`), and BOTH `3x+29` cycles `(3811, 7055)` at `(41, 65)` (`0/41`)!

---

## 3. Part C — Honest Cross-Boundary (`MSB <-> LSB`) Kill-Gate Results

We tested six cross-boundary observables on `3x+29 (3811)` against `100` open 40-bit `3x+1` trajectories (`Open40`), `50` synthetic 40-bit adjacent-coprime cyclic walks (`Synth40`, `a = 41`), AND a **bit-length-matched control** (`Open12-13`, `100` open 12–13 bit `3x+1` trajectories of length 41):

| Observable | `Open40` | `Synth40` | `Open12-13` | `3x+29 (3811)` | `z(3811\|Synth40)` | `z(3811\|Open12-13)` |
|---|---:|---:|---:|---:|---:|---:|
| 1st carry-moment defect | `+0.0088±0.024` | `+0.0082±0.017` | `+0.3682±0.301` | `+0.0928` | `+4.99` | **`-0.91`** |
| `Corr(alpha_i, v_i)` | `-0.0079±0.161` | `-0.0164±0.158` | `+0.0076±0.177` | `+0.1324` | `+0.94` | **`+0.71`** |
| `Corr(B_i, v_i)` | `+0.1587±0.142` | `0.0000±0.000` | `+0.1447±0.199` | `+0.2160` | N/A | **`+0.36`** |
| `max_run(kappa)/(B+1)` | `+0.3134±0.063` | `+0.2604±0.019` | `+1.0788±0.436` | `+0.5632` | `+16.06` | **`-1.18`** |
| `lsb_run(kappa)/(B+1)` | `+0.2068±0.067` | `+0.1502±0.018` | `+1.0481±0.453` | `+0.5462` | `+21.75` | **`-1.11`** |
| LSB-to-MSB percolation | `+0.0117±0.037` | `0.0000±0.000` | `+0.4880±0.260` | `+0.0976` | N/A | **`-1.50`** |

**Honest Verdict:**
1. Comparing a 12-bit cycle (`3811`) to 40-bit baselines produces *spurious* giant `z`-scores (`+4.99, +16.06, +21.75`) purely from bit-length scaling (`G3`).
2. Against the bit-length-matched control (`Open12-13`), **all six statistical cross-boundary observables collapse (`|z| <= 1.50`)**.
3. **What genuinely survives `G1 + G2 + G3` and clears `W1–W6` simultaneously:**
   - The **exact algebraic object `H_+`** itself: a finite-support **fermionic carry-sheet** (`Theorem 248-2`, zero violations on `c = +1`, broken on *every* sibling cycle tested: `3x-1`, `3x+5`, `3x+17`, `3x+23`, `3x+29`, `5x+1`) bound to a **Sturmian top horizon** (`alpha in {1, 2}^a`, exact Hamming `0` on `20/30` positive cycles) via **exact 0th/1st moment conservation and discrete Green's identity** (`Theorem 248-1`).
4. **The exact open problem for Stage 249+:** Not another statistical observable — a *hard, non-statistical incompatibility proof* inside `H_+` showing that no finite-support fermionic carry-sheet (with `kappa` strictly in `{1^{>=2}, 0^{>=2}}^*`, `kappa_0 = kappa_1 = 1`) can close a periodic Sturmian top horizon `sum alpha_i = sum v_i = b` for `B_min >= 71`.

---

## 4. Rigour Boundary
- By hand: Theorems 248-1 and 248-2 (fermionic exclusion proof, moment conservation, discrete Green's identity). Not formalized in Lean.
- Exact integers: `27,038` checks, `0` errors across all `65` primitive `|c| <= 49` cycles, `5x + 1` (`13, 17`), and `200` open `3x + 1` trajectories.
- Floating point: Pearson correlations and Sturmian shift comparisons (`DELTA = log2(3) - 1`).
