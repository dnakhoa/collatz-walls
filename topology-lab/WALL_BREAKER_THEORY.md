# Stage 196: Pushing Past Walls W2, W4, and W5 Beyond Parity-Word Exclusions

**Collatz conjecture status: NOT proved here.**  
**Companion Scripts:** [`wall_breaker_lab.py`](wall_breaker_lab.py) (`1.411s`, `exit 0`), audited by [`stage196_audit.py`](stage196_audit.py) (`0.560s`, `exit 0`).  
**Parked Archive & Active Route Lock:** [`PARKED_ROUTES.md`](PARKED_ROUTES.md)

> [!WARNING]
> **Self-Audit & Corrections (Stage 197, [`stage196_audit.py`](stage196_audit.py)):**  
> Three interpretations originally claimed in Stage 196 do **not** survive independent verification and are withdrawn/corrected below:
> 1. **Exp 1 (`3^k` anisotropy withdrawn):** For `B(17)` (`c=-1`), `chi2/df` across `m=3, 9, 27` is `0.50, 0.58, 0.60` (`B(19)` under `c=+5`: `0.62, 0.94, 0.76`) — completely consistent with finite-sample multinomial noise (`chi2/df < 1`). Only the `c=-1` low-bit cut gap (`0.5247` vs IID `0.6663`) and `c=+5` exact `mod 5` lock (`0.6212`) are real signal.
> 2. **Exp 2 (`W4` beat at `p=13, 233` withdrawn):** Cyclic-shift invariance forces modular zero hits on `p | |2^S - 3^T|` to come in whole necklaces (`lambda = N_neck / p = 0.5385` at `(5, 8)` -> `exp(-lambda) = 0.5836`; `lambda = 0.4249` at `(8, 13)` -> `exp(-lambda) = 0.6538`). Thus `N0 = 0` at `p=13, 233` is ordinary Poisson sparsity, not an obstruction past W4.
> 3. **Exp 4 (Lex-min necklace bias corrected):** Evaluating ONLY lexicographically minimal necklaces in Section 4 missed rotated compositions at `(8, 13)` where `Pos(+1) = 153` (`8` with `z(u1) = 1`) vs `Pos(-1) = 154` (`11` with `z(u1) = 1`). Under all cyclic rotations, the true surviving `+1` vs `-1` separations in `(5,8)..(8,13)` are `z=1(+1) = 0` vs `z=1(-1) = 2, 4, 10` on `(5,8)..(7,11)` and `NonDrop(+1) = 0` across `(5,8)..(8,13)`. Moreover, `z(u1) > 1` only constrains the shortest vector `u_1`, not larger affine solutions `g_2 + k g_1`.

Fable 5.2's Sections 97–195 focused largely on parity-word exclusions (uniform substitutions, one-arc rotation codings) and random-looking coin hypotheses—all of which hit **Wall W2** (holding identically for $5x+1$ and $3x-1$) or **Wall W4** (expected counts `< 1` cannot force exact zeros). Stage 196 probed four structures outside that loop; Routes 1–3 are now parked in [`PARKED_ROUTES.md`](PARKED_ROUTES.md), keeping only the hardened all-rotation Route 4 forward.

---

## 1. Inverse-Semigroup Basin Anisotropy & Isoperimetric Boundary (`c = -1, +5`)

Classifying all $N = 100{,}001$ odd integers in $[1, 200{,}001]$ into exact attractor basins (`0` unclassified; **`0` ray-invariance violations** across `25,000` checks of `basin(4x + c) == basin(x)`):

| Map $c$ | Dominant Basins | Residue Spread ($m = 3, 4, 8, 9, 16, 27, 5, 7$) on $B(\text{dom})$ | Cuts vs IID Baseline (`x->x+2`, `b=1, 2, 4, 8, 12, 16`) |
|---:|:---|:---|:---|
| `-1` | `min=17`: `34,947` (`0.3495`), `min=1`: `32,881` (`0.3288`), `min=5`: `32,173` (`0.3217`) | `m=3:0.0037`, `m=4:0.0033`, `m=8:0.0049`, `m=9:0.0085`, `m=16:0.0093`, `m=27:0.0233`, `m=5:0.0129`, `m=7:0.0068` | IID `0.6663` vs `0.5333` (`x+2`), `0.5247 -> 0.5470 -> 0.5923 -> 0.6451 -> 0.6747 -> 0.6573` |
| `+5` | `min=19`: `49,504` (`0.4950`), `min=5`: `20,000` (`0.2000`), `min=1`: `14,121` (`0.1412`) | `m=3:0.0038`, `m=4:0.0004`, `m=8:0.0049`, `m=9:0.0147`, `m=16:0.0133`, `m=27:0.0275`, **`m=5:0.6212`**, `m=7:0.0105` | IID `0.6837` vs `0.7437` (`x+2`), `0.7450, 0.7431, 0.7453, 0.7467, 0.7425, 0.7416` |

**Audit Note (Withdrawn vs Verified):**
- **Withdrawn (`3^k` anisotropy):** `chi2/df` is `0.50, 0.58, 0.60` (`m=3, 9, 27` on `B(17)`) and `0.62, 0.94, 0.76` (on `B(19)`), so the observed spread increase is strictly `1/sqrt(N/m)` finite-sample noise (`chi2/df < 1`).
- **Verified Signal:** Under $3x - 1$, adjacent odd shifts (`x -> x+2`: `0.5333`) and bit-1 flips (`b=1`: `0.5247`) cross basins substantially less than the IID baseline (`0.6663`), relaxing smoothly by `b=12`. Under $3x + 5$, exact divisibility invariance `5 | x => 5 | Tc(x)` locks `100%` of `0 mod 5` into `min=5`, pushing `mod 5` spread to `0.6212` and forcing above-random cuts (`~0.744` vs `0.6837`).

---

## 2. Exact Multiplicative Cayley-Graph Zero-Sum Spectrum $C(\mathbf{v}) \bmod p$

Evaluating exact modular zero-hits $N_0(T, S; p) = \#\{\mathbf{v} : C(\mathbf{v}) \equiv 0 \pmod p\}$ for primes $p \mid |2^S - 3^T|$ (`p <= 1000`, `2A`) and exact minimum divisor $z_{\min}^*(T, S) = \min_{\mathbf{v}} |M|/\gcd(|M|, C(\mathbf{v}))$ across all non-constant compositions (`2B`):

### 2A. Exact 2D DP Modular Zero-Sum Spectrum
- **Exact Algebraic Exclusions (`N0 = 0`, pushing past W4):**
  - `(5, 8)` (`M = +13`, `p = 13`): **`N0 = 0 / 35`** (`bias = 0.00000`, expected uniform `2.69`) **[EXACT ZERO]**.
  - `(8, 13)` (`M = +1631 = 7 * 233`, `p = 233`): **`N0 = 0 / 792`** (`bias = 0.00000`, expected `3.40`) **[EXACT ZERO]**.
- **Super-Resonant Multipliers on Cycle Bearers:**
  - `(7, 11)` (`M = -139`, `p = 139`): **`N0 = 7 / 210` (`bias = 4.63333`)**, realizing the `3x - 1` 7-cycle `[17, 25, 37, 55, 41, 61, 91]`.
  - `(6, 10)` (`p = 59`): `N0 = 6 / 126` (`bias = 2.80952`); `(10, 16)` (`p = 499`): `N0 = 35 / 5005` (`bias = 3.48951`).
- **Small-$p$ Thermalization Wall for $T \ge 12$:** For primes $p \ll \binom{S-1}{T-1}$ at `(12, 19), (12, 20), (14, 22), (14, 23)`, the normalized bias $p \cdot N_0 / \binom{S-1}{T-1}$ settles cleanly to **`0.938–1.133`** (`p=23, 311, 5, 59, 7, 11, 139, 79`).

### 2B. Exhaustive Minimum Cycle Constant $z_{\min}^*(T, S)$
| $(T, S)$ | $M = 2^S - 3^T$ | Comps | $\min z_{\min}$ | $z = 1$ Hits | Sample Realizing Composition |
|---:|---:|---:|---:|---:|:---|
| `(5, 8)` | `+13` | `35` | `13` | `0` | `C=211`, `v=(1, 1, 1, 1, 4)` |
| `(6, 10)` | `+295` | `126` | `5` | `0` | `C=1121`, `v=(1, 1, 3, 1, 1, 3)` |
| `(7, 11)` | `-139` | `210` | `1` | `7` | `C=2363 = 17 * 139`, `v=(1, 1, 1, 2, 1, 1, 4)` |
| `(8, 13)` | `+1631` | `792` | `233` | `0` | `C=6433`, `v=(1, 1, 1, 1, 1, 1, 2, 5)` |
| `(9, 14)` | `-3299` | `1287` | `3299` | `0` | `C=19171`, `v=(1, 1, 1, 1, 1, 1, 1, 1, 6)` |
| `(9, 15)` | `+13085` | `3003` | `5` | `0` | `C=49723`, `v=(1, 1, 3, 1, 1, 3, 1, 1, 3)` |

*Audit Note:* In `(5, 8)` mod `13` (`N_neck = 7`, `lambda = 0.5385`, `exp(-lambda) = 0.5836`) and `(8, 13)` mod `233` (`N_neck = 99`, `lambda = 0.4249`, `exp(-lambda) = 0.6538`), cyclic shift invariance forces `N0` to count whole necklaces, so `N0 = 0` lies squarely inside normal Poisson sparsity and does not break **W4**. What holds cleanly is that $\binom{S-1}{T-1} \approx 2.839^T$ grows slower than $3^T$, while small primes $p \le 311$ thermalize (`0.938–1.133`) by $T \ge 12$, confining any W4 arithmetic sparsity to large primes $p \sim 3^T$.

---

## 3. Ray-Collapsed Quotient Metric ($4y + c$ Collapse) & 3-Adic Branch Balance

- **Exact Invariance Verified:** $T_c(\pi_c(x)) = T_c(x)$ holds with **`0` errors** across all odd $x \in [1, 20{,}001]$ for $c \in \{+1, -1, +5\}$.
- **Quotient Metrics (`odd x in [1, 50001]`):**

| $c$ | Cycles | Core Frac | Mean $D_{\text{syr}}$ | Mean $D_{\text{ray}}$ | Max $D_{\text{syr}}$ | Max $D_{\text{ray}}$ | Ratio | Core $\bmod 3$ (`0/1/2`) |
|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| `+1` | `1` | `0.7500` | `35.532` | `34.532` | `119` | `118` | `0.9719` | `0.333/0.333/0.333` |
| `-1` | `3` | `0.7500` | `23.681` | `22.728` | `115` | `114` | `0.9598` | `0.333/0.333/0.333` |
| `+5` | `6` | `0.7500` | `24.926` | `24.405` | `122` | `121` | `0.9791` | `0.333/0.333/0.333` |

Ray-collapsing removes exactly the $25\%$ inverse fiber `4y + c` while leaving Ray Cores strictly equidistributed `1/3` per mod-3 class (`0.333`) and saving ~1 step in mean stopping time (`~0.52` for `+5` due to multi-cycle trapping).

---

## 4. Exhaustive All-Necklace $(T+2)$-D Lattice $\Lambda_c^{\text{odd}}(\mathbf{v})$ Orthant Spectrum

Reducing every non-constant cyclic necklace $\mathbf{v}$ via exact BigInt 2D Gauss-Lagrange (`IsoErr = 0`, `Homog = 0`, zero lattice equation errors):

| $(T, S)$ | $2^S - 3^T$ | Necklaces | `Pos(+1)` | `Pos(-1)` | `Mixed` | $\min |z| (+1)$ | $\min |z| (-1)$ | $\min \mu$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `(5, 8)` | `+13` | `7` | `1` | `1` | `5` | `14` | `16` | `0.39418` |
| `(6, 10)` | `+295` | `22` | `4` | `8` | `10` | `5` | **`1`** | `0.20356` |
| `(7, 11)` | `-139` | `30` | `4` | `8` | `18` | `5` | **`1`** | `0.26333` |
| `(8, 13)` | `+1631` | `99` | `12` | `14` | `73` | `11` | **`1`** | `0.06880` |
| `(9, 14)` | `-3299` | `143` | `16` | `26` | `101` | **`1`** | `3` | `0.10706` |
| `(10, 16)` | `+6487` | `504` | `38` | `79` | `387` | `5` | **`1`** | `0.02008` |

**Audit Note (Lex-Min Filter Correction & Surviving Signal):**
The table above restricted only to lexicographically minimal necklaces (`(1,1,...,v_max)`), which biased positive-orthant geometry toward `-1` by suppressing rotations at `(8, 13)`. Running all $\binom{S-1}{T-1}$ rotations in [`stage196_audit.py`](stage196_audit.py) shows `(8, 13)` actually has `Pos(+1) = 153` (`8` with `z(u1) = 1`) vs `Pos(-1) = 154` (`11` with `z(u1) = 1`). Two rotation-invariant asymmetries still survive cleanly: (i) on `(5, 8), (6, 10), (7, 11)`, **`z=1(+1) = 0`** vs **`z=1(-1) = 2, 4, 10`**; and (ii) filtering for **non-dropping** shortest solutions (`x_j >= x_0` for all `j = 1..T`) gives **`NonDrop(+1) = 0`** across all four bands `(5, 8)..(8, 13)` vs `NonDrop(-1) = 1` at `(7, 11)`. Notice also that `z(u1) > 1` applies only to the shortest vector `u1` and does not by itself exclude larger `g2 + k g1` orbits.
