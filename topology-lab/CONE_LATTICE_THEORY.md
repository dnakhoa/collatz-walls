# Stage 198 (Hardened Route 4): Exact Affine $z = 1$ Polyhedral-Cone Collapse & First-Dip Survival Ceilings

**Collatz conjecture status: NOT proved here.**  
**Companion Script:** [`cone_lattice_lab.py`](cone_lattice_lab.py) (Runtime: `0.401s`, `exit 0`, zero assertion errors)

Continuing solely on **Route 4** from [`PARKED_ROUTES.md`](PARKED_ROUTES.md), Stage 198 replaces shortest-vector-only inspection (`u1` alone) with the **exact affine $z = 1$ feasibility problem** along the 1D sublattice $\mathbf{g}_2 + k \mathbf{g}_1 \subset \Lambda_c^{\text{odd}}(\mathbf{v})$, where $x_0(k) = x_0^{(0)}(\mathbf{v}) + k \cdot 2^{S_T + 1}$ and $x_j(k) = (3^j x_0(k) + c W_j(\mathbf{v})) / 2^{S_j}$.

---

## 1. The First-Dip Affine Collapse Law (`c = +1` vs `c = -1`)

Imposing the rotation-invariant **non-dropping cone** $x_j(k) \ge x_0(k) \ge 1$ ($j = 1, \dots, T$) gives the linear inequality:
$$(3^j - 2^{S_j}) x_0 + c W_j(\mathbf{v}) \ge 0.$$

At any **dipping step** ($2^{S_j} > 3^j$):
- For **`c = -1`**, $(3^j - 2^{S_j}) x_0 - W_j(\mathbf{v}) < 0$ for all $x_0 \ge 1$: **strictly empty** (no dipping sequence can stay non-dropping under $3x - 1$).
- For **`c = +1`**, $(2^{S_j} - 3^j) x_0 \le W_j(\mathbf{v})$ forces the exact upper bound $x_0 \le U_j(\mathbf{v}) := \lfloor W_j(\mathbf{v}) / (2^{S_j} - 3^j) \rfloor$. At the **first dip** $j^*$ ($2^{S_i} \le 3^i$ for all $i < j^*$):
  1. $W_{j^*}(\mathbf{v}) = \sum_{i=1}^{j^*} 3^{j^*-i} 2^{S_{i-1}} \le j^* \cdot 3^{j^*-1}$ (independent of the final step valuation $v_{j^*}$).
  2. By Stage 17's unconditional Theorem A1 ($2^{S_{j^*}} - 3^{j^*} \ge j^*$),
     $$x_0 \le U_{j^*}(\mathbf{v}) \le 3^{j^*-1} < \frac{1}{3} 2^{S_{j^*}}.$$
  3. Because $x_0(k) = x_0^{(0)}(\mathbf{v}) + k \cdot 2^{S_{j^*} + 1}$, every $k \ge 1$ violates this bound unconditionally, forcing **$k = 0$ uniquely** across the entire infinite affine line $\mathbf{g}_2 + \mathbb{Z}\mathbf{g}_1$, with survival occurring iff $x_0^{(0)}(\mathbf{v}) \le U_{j^*}(\mathbf{v})$.

Moreover, because $W_{j^*}(\mathbf{v})$ is independent of $v_{j^*}$ and $2^{S_{j^*}} - 3^{j^*} \ge 2^{\lceil j^* \log_2 3 \rceil} - 3^{j^*}$, the tight-dip worst-case ceiling $B(j^*) := j^* \cdot 3^{j^*-1} / (2^{\lceil j^* \log_2 3 \rceil} - 3^{j^*})$ bounds **every** odd integer whose first coefficient dip occurs at $j^*$, even when $S_{j^*} > \lceil j^* \log_2 3 \rceil$.

---

## 2. Verified Experimental Results

### 2.1 Experiment 1 — Exhaustive Tight First-Dip Ballot Words (`j* = 1..11`)
| $j^*$ | $S$ | $D = 2^S - 3^{j^*}$ | Words | $\max U_{j^*}$ | $\text{mean}(U)/2^{S+1}$ | Exact Survivors ($x_0^{(0)} \le U_{j^*}$) |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `2` | `1` | `1` | `1` | `0.125000` | **`1`** (`x0=1 -> x1=1`) |
| `2` | `4` | `7` | `1` | `0` | `0.000000` | `0` |
| `3` | `5` | `5` | `2` | `4` | `0.054688` | `0` |
| `4` | `7` | `47` | `3` | `1` | `0.003906` | `0` |
| `5` | `8` | `13` | `7` | `24` | `0.038504` | `0` |
| `6` | `10` | `295` | `12` | `3` | `0.001180` | `0` |
| `7` | `12` | `1909` | `30` | `1` | `0.000122` | `0` |
| `8` | `13` | `1631` | `85` | `8` | `0.000325` | `0` |
| `9` | `15` | `13085` | `173` | `3` | `0.000027` | `0` |
| `10` | `16` | `6487` | `476` | `22` | `0.000110` | `0` |
| `11` | `18` | `84997` | `961` | `5` | `0.000006` | `0` |

Across all `1,768` tight first-dip ballot words (`j* = 1..11`), zero assertions failed (`W_{j*} <= j* * 3^{j*-1}`, `U_{j*} <= 3^{j*-1}`, `3 * U_{j*} < 2^S`), and **`0` survivors exist for `j* = 2..11`**.

### 2.2 Experiment 2 — Exact Affine $z = 1$ Feasibility Across ALL Rotations (`(5,8)..(9,14)`)
| $(T, S)$ | Comps | Dipping | `Dip(+1)` | `Dip(-1)` | `AllNonDip` | `ND(+1)` | `ND(-1 k=0)` | $\min x_0(-1)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `(5, 8)` | `35` | `35` | `0` | `0` | `0` | `0` | `0` | `-` |
| `(6, 10)` | `126` | `126` | `0` | `0` | `0` | `0` | `0` | `-` |
| `(7, 11)` | `210` | `180` | `0` | `0` | `30` | `30` | `30` | `17` |
| `(8, 13)` | `792` | `792` | `0` | `0` | `0` | `0` | `0` | `-` |
| `(9, 14)` | `1287` | `1114` | `0` | `0` | `173` | `173` | `173` | `97` |

Under exact affine $z = 1$ feasibility across all `2,450` compositions of `(5,8)..(9,14)`, dipping patterns vanish identically (`Dip(+1) = Dip(-1) = 0`), whereas `AllNonDip` patterns (`(7, 11)`, `(9, 14)`) isolate `c = +1` open ascents from `c = -1` lower-bounded cycles (`min x0(-1) = 17, 97`).

### 2.3 Experiment 3 — Empirical First-Dip Survival Census (`c = +1` vs `c = +5`)
- **`c = +1` across all `250,000` odd integers in `[3, 500,001]`:** **`Survivors = 0 (0.0000%)`**, **`FormulaErr = 0`**, **`Max j* = 109`**. Every single odd integer tested drops strictly below `x_0` at its first coefficient dip `j*` (e.g., `x_0 = 27` hits first dip at `j* = 37, S = 59` with `x_{37} = 23 < 27`, where `U = 8`).
- **`c = +5` across `50,000` odd integers in `[3, 100,001]`:** **`Survivors = 13 (0.0260%)`**, **`FormulaErr = 0`**, **`Max j* = 306`**:
  - `x0 = 3` reaches `x_{22} = 19` (`j* = 22, S = 35, U = 187`, `x_{22}/x_0 = 6.3333`).
  - `x0 = 171` reaches **`x_{306} = 347`** (`j* = 306, S = 485, U = 172,430`, **`U/x0 = 1008.3626`**), trapping on the `347` cycle past the `(306, 485)` convergent.

### 2.4 Experiment 4 — Upper-Convergent Cone-Ceiling Profile $B(j^*)$ (`1 <= j* <= 1000`)
Record upper convergents/semiconvergents where `3^{j*-1} / (2^S - 3^{j*})` peaks:
- `j* = 1, S = 2`: `log10(B) = 0.0000`, `log10(2^{S+1}) = 0.9031`, `log10(B/2^{S+1}) = -0.9031`
- `j* = 5, S = 8`: `log10(B) = 1.4935`, `log10(2^{S+1}) = 2.7093`, `log10(B/2^{S+1}) = -1.2158`
- `j* = 17, S = 27`: `log10(B) = 2.1587`, `log10(2^{S+1}) = 8.4288`, `log10(B/2^{S+1}) = -6.2701`
- `j* = 41, S = 65`: `log10(B) = 3.0739`, `log10(2^{S+1}) = 19.8680`, `log10(B/2^{S+1}) = -16.7941`
- `j* = 306, S = 485`: `log10(B) = 4.9988`, `log10(2^{S+1}) = 146.3006`, `log10(B/2^{S+1}) = -141.3018`
- `j* = 971, S = 1539`: `log10(B) = 5.5193`, `log10(2^{S+1}) = 463.5862`, `log10(B/2^{S+1}) = -458.0669`

---

## 3. What Is Proved vs. What Remains Open (No Overclaiming)

- **Proved Unconditionally Here:**
  1. Under $3x + 1$, no odd integer $x_0 > 1$ can drop below $x_0$ before its first coefficient dip $j^*$, and surviving $x_{j^*} \ge x_0$ forces **`k = 0` uniquely** (`x_0 = x_0^{(0)}(\mathbf{v}) \le U_{j^*}(\mathbf{v}) \le 3^{j^*-1} < 2^{S_{j^*}}/3`) across $\mathbf{g}_2 + \mathbb{Z}\mathbf{g}_1$.
  2. Exhaustively for tight dips $j^* = 2 \dots 11$, zero non-trivial odd integers survive (`j* = 1` gives only `1 -> 1`).
  3. Any odd integer with ANY finite first dip $j^* \le 1000$ and $x_{j^*} \ge x_0$ is strictly bounded by $x_0 \le B(j^*) \le 10^{5.5193}$ (verified `0` empirical survivors in `[3, 500,001]`).
- **What Remains Open:**
  1. Proving $x_0^{(0)}(\mathbf{v}) > U_{j^*}(\mathbf{v})$ analytically for arbitrary $j^* \ge 12$ without exhaustive search faces **W4** (showing `(-W_{j*} * 3^{-j*}) mod 2^{S+1}` avoids the tiny cone `[1, B(j*)]` despite its `10^{-458.07}` relative width at `j* = 971`).
  2. Ruling out infinite non-dipping trajectories ($2^{S_j} \le 3^j$ for all $j \ge 1$, i.e., $j^* = \infty$) remains open.
