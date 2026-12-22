# Stage 19: NAF Soliton Chirality, Global Carry Light Cones, Forman Discrete Morse Topology, and $(T+2)$-D Orbit-Lattice Geometry

**Companion Script:** [`soliton_topology_lab.py`](soliton_topology_lab.py) (Runtime: `4.239s`, `exit 0`, zero invariant errors)

Instead of revisiting well-trodden analytic/probabilistic literature tracks (Tao logarithmic density, finite-modulus Lyapunov functions, Baker/LMN linear forms, or Chamberland/Parikh extensions), Stage 19 attacks **"+1 directional symmetry breaking"** and **The Global Carry** through four independent algebraic-topological and geometric lenses across $T_c(x) = (3x + c)/2^{v_2(3x+c)}$ for $c \in \{+1, -1, +5, -5, +7, -7\}$.

---

## 1. Signed-Digit NAF ($\{-1, 0, +1\}$) Soliton Physics & $\chi_{-2}$ Chirality Breaking

### 1.1 Exact NAF Gap-Insulation Theorem
In standard unsigned binary $\{0, 1\}$, subtracting $1$ across an $s$-bit gap creates an $O(s)$ borrow wall:
$$W_2(2^s A - 1) = W_2(A) + s - 1.$$
In canonical **Non-Adjacent Form (NAF)** ($d_i \in \{-1, 0, +1\}$, $d_i d_{i+1} = 0$), every odd integer $A \ge 1$ separated by a gap $s \ge 2$ satisfies exact gap insulation:
$$W_{\text{NAF}}(2^s A \pm 1) = W_{\text{NAF}}(A) + 1, \qquad Q_{\text{NAF}}(2^s A \pm 1) = Q_{\text{NAF}}(A) \pm 1,$$
where $W_{\text{NAF}}(n) = \sum |d_i|$ is the NAF soliton count and $Q_{\text{NAF}}(n) = \sum d_i$ is the signed topological charge. Because $s \ge 2$, the LSB two bits determine $d_0 = \pm 1$ and force $d_1 = 0$, preventing any interaction with $A$'s NAF expansion.

- **Verified (`1A`):** Across all odd $A \in [1, 1001]$ and $s \in [2, 14]$ (`13,026` tests), **`Mismatches = 0`** and **`BinBorrowLawErr = 0`**.

### 1.2 The $\chi_{-2}$ Soliton-Collision Chirality Theorem
Define the $\mathbb{Z}_2^\times / \langle 3 \rangle$ chirality character $\chi_{-2}(u) = \left(\frac{-2}{u}\right) \in \{+1, -1\}$:
$$\chi_{-2}(u) = \begin{cases} +1 & u \bmod 8 \in \{1, 3\} \quad (u \in \langle 3 \rangle), \\ -1 & u \bmod 8 \in \{5, 7\}. \end{cases}$$

Consider the ground-state NAF dipole $x_0 = 2^k - c$ ($k \ge 3$). For $j = 0, \dots, k-2$, $x_j = 3^j 2^{k-j} - c$ walks strictly with $v_2(3x_j + c) = 1$ (`38/38` verified for $3 \le k \le 40$ across all six $c$), arriving at the collision state $3x_{k-1} + c = 2(3^k - c)$. Because $3^k \bmod 8 \in \{1, 3\}$ for all $k \ge 0$:
- **If $\chi_{-2}(c) = +1$ ($c \in \{+1, -5, -7\}$):** $c$ matches a parity branch of $3^k \pmod 8$, unlocking unbounded **Lifting-The-Exponent (LTE) 2-adic radiation bursts** ($v_2(2(3^k-c)) = 3 + v_2(k)$ or $3 + v_2(k-1)$).
- **If $\chi_{-2}(c) = -1$ ($c \in \{-1, +5, +7\}$):** $8 \nmid (3^k - c)$ for all $k \ge 0$, creating a strict **2-adic spin-lock** $v_2(3 x_{k-1} + c) \le 3$ (mean $2.5000$) that traps low dipoles into nontrivial cycles (`c = -1`, $k=2 \implies x_0 = 5$ gives `[5, 7]` with $S=3$; $k=4 \implies x_0 = 17$ gives `[17, 25, 37, 55, 41, 61, 91]` with $S=11$).

| $c$ | $c \bmod 8$ | $\chi_{-2}(c)$ | Pre-Collision $v_2=1$ OK | $\max_{3 \le k \le 40} v_2$ | Mean $v_2$ | Phase |
|---:|---:|---:|---:|---:|---:|:---|
| `+1` | `1` | `+1` | `38/38` | `8` | `3.4737` | LTE Unbounded Bursts |
| `-1` | `7` | `-1` | `38/38` | `3` | `2.5000` | Spin-Lock ($v_2 \le 3$) |
| `+5` | `5` | `-1` | `38/38` | `3` | `2.5000` | Spin-Lock ($v_2 \le 3$) |
| `-5` | `3` | `+1` | `38/38` | `11` | `3.5526` | LTE Unbounded Bursts |
| `+7` | `7` | `-1` | `38/38` | `3` | `2.5000` | Spin-Lock ($v_2 \le 3$) |
| `-7` | `1` | `+1` | `38/38` | `8` | `3.4474` | LTE Unbounded Bursts |

### 1.3 Cycle Census (from odd $x_0 \in [1, 20001]$) & 1-Step NAF Drift (`[3, 50001]`)
- `c = +1`: **`1`** cycle: `min=1 (L=1, S=2, chi+=1/1)`.
- `c = -1`: **`3`** positive cycles: `min=1 (1,1)`, `min=5 (2,3)`, `min=17 (7,11)`.
- `c = +5`: **`6`** positive cycles: `min=1 (1,3)`, `min=5 (1,2)`, `min=19 (3,5)`, `min=23 (3,5)`, `min=187 (17,27)`, `min=347 (17,27)`.
- `c = -5`: **`4`** attracted cycles (`3` positive + `1` crossing into `-1`): `min=-1 (1,3)`, `min=5 (1,1)`, `min=25 (2,3)`, `min=85 (7,11)`.
- `c = +7`: **`2`** positive cycles: `min=5 (2,4)`, `min=7 (1,2)`.
- `c = -7`: **`4`** attracted cycles (`3` positive + `1` crossing into `-11`): `min=-11 (2,4)`, `min=7 (1,1)`, `min=35 (2,3)`, `min=119 (7,11)`.
- Meanwhile, 1-step mean weight contraction over odd $x \in [3, 50001]$ is nearly invariant across $c \in \{+1, -1, +5\}$ ($\Delta W_2 \approx -0.222$, $\Delta W_{\text{NAF}} \approx -0.222$, $\Delta Q_{\text{NAF}} \approx +0.0354$), showing that local 1-step NAF weight cannot distinguish $3x+1$ from $3x-1$ or $3x+5$; the separation lives in multi-step $\chi_{-2}$ resonance and global cycle obstructions.

---

## 2. 1+1D Relativistic Damage Light Cone of The Global Carry

Perturbing bit $b = 64$ of $1{,}000$ 128-bit odd seeds (`500` pseudo-random + `500` structured long-1-run carry seeds) via $x_0' = x_0 \oplus 2^{64}$ tracks how the **leftward Global Carry shockwave** competes against **rightward $2$-adic LSB erasure** ($S_t = \sum_{j=1}^t v_j$).

### Exact Pre-Horizon Law & Verified Light-Cone Metrics
For every step $t < \tau^*$ before valuation desynchronization ($v_2(3x_t+c) \ne v_2(3x_t'+c)$ or $S_{t-1} + v_t \ge 64$), the difference magnitude obeys the **exact** algebraic cone:
$$|x_t' - x_t| = 3^t \cdot 2^{64 - S_t}.$$

| Map $c$ | Pre-Law Errors | Mean Horizon $\tau^*$ | Binary XOR Overshoot (mean / max) | NAF Diff Overshoot (mean / max) | Post-Horizon Coalesce@150 (all / $> 1000$) |
|---:|---:|---:|---:|---:|---:|
| `+1` | `0` | `40.32` | `1.268 / 16` | `1.324 / 16` | `35/1000` (`35`) |
| `-1` | `0` | `32.06` | `1.227 / 14` | `1.309 / 15` | `70/1000` (`70`) |
| `+5` | `0` | `30.31` | `1.218 / 14` | `1.304 / 15` | `0/1000` (`0`) |

**Key Structural Findings:**
1. **`+1` Carry-Chain Preservation (`MeanTau* = 40.32` vs `32.06` / `30.31`):** On structured seeds with 32-bit LSB `1`-runs, `3x+1` locks `v_2 = 1` bit-by-bit across the `1`-run (`3(2^{32} U + 2^{32} - 1) + 1 \equiv 2 \pmod 4`), delaying horizon arrival at bit 64 by ~8–10 steps relative to `-1` and `+5`.
2. **Post-Horizon Basin Mixing vs Trap Splitting:** Once bit-64 perturbations cross the LSB horizon ($\tau^*$), $3.5\%$ of `c = +1` pairs and $7.0\%$ of `c = -1` pairs asynchronously re-coalesce mid-flight at values $> 1000$ within 150 steps, whereas **`c = +5` exhibits `0/1000` coalescences**, reflecting its disconnected multi-cycle attractor basins.

---

## 3. Forman Discrete Morse Obstructions & Simplicial Carry-Quotient Topology

### 3.1 Modular Carry-Branch Quotient Digraph $\mathcal{G}_K(c)$
On $V = 2^{K-1}$ odd residues $\bmod 2^K$ with upper carry-bit choice $u \in \{0, 1\}$ ($2V$ directed transitions $r \to T_c(r + u 2^K) \bmod 2^K$):
- Across $K = 5, 7, 9, 10$, the undirected 1-skeleton has $\beta_0 = 1$, Euler characteristic $\chi_2 = V - E_u + F_2$ dropping from $-7$ ($K=5$) to $-505$ ($K=10$), Tarjan giant SCC spanning $511$–$512$ of $512$ nodes at $K=10$, and Eades–Lin–Smyth Forman feedback arc set bounds `EadesFAS = 198` (`c=+1`), `189` (`c=-1`), `184` (`c=+5`) at $K=10$.
- The Global Carry bit-window overflow fraction (`v_2 >= K`) decays strictly as $2^{-(K-1)}$ (`0.0625` at $K=5$ down to `0.0020` at $K=10$).

### 3.2 Exact Truncated Integer Orbit Complex $\mathcal{C}_{4095}(c)$ ($V = 2048$ odd nodes in $[1, 4095]$)
Restricting to closed edges $x \to T_c(x) \le 4095$ permits exact Kahn topological peeling and exact Betti / Morse chain computation:

| Map $c$ | $V$ | $\beta_0$ | $\beta_1$ | Exact Cycles | Max Forman Morse Chain | Escape Fraction ($> 4095$) |
|---:|---:|---:|---:|---:|---:|---:|
| `+1` | `2048` | `343` | `0` | `1` | `61` | `0.1670` |
| `-1` | `2048` | `344` | `1` | `3` | `34` | `0.1665` |
| `+5` | `2048` | `348` | `4` | `6` | `36` | `0.1670` |

Note that all three maps have virtually identical escape rates (`16.65%–16.70%`), yet **`c = +1` maintains a single cycle (`\beta_1 = 0`) with nearly double the acyclic Forman gradient chain depth (`61` vs `34`/`36`)**, whereas `-1` and `+5` tear the complex into higher first Betti homology (`\beta_1 = 1` and `4`).

---

## 4. $(T+2)$-Dimensional Homogeneous Orbit-Lattice $\Lambda_c^{\text{odd}}(\mathbf{v})$ & Gauss-Lagrange Geometry

### 4.1 Exact Homogeneous Embedding
Any $T$-step odd trajectory $x_0 \to x_1 \to \dots \to x_T$ with 2-adic valuations $\mathbf{v} = (v_1, \dots, v_T)$ and $S_j = \sum_{i=1}^j v_i$ embeds into the $z = 1$ affine slice of a 2D integer lattice in $\mathbb{Z}^{T+2}$ defined by the homogeneous system:
$$3 x_{j-1} - 2^{v_j} x_j + c z = 0 \qquad (j = 1, \dots, T),$$
generated by an odd-parity-preserving null vector $\mathbf{g}_1 = (2^{S_T + 1}, \dots, 2 \cdot 3^T, 0)$ and an odd base solution $\mathbf{g}_2 = (x_0^{(0)}, \dots, x_T^{(0)}, 1)$. Every vector $\mathbf{g}_2 + k \mathbf{g}_1$ ($k \in \mathbb{Z}$) automatically has odd coordinates $x_0, \dots, x_T$ and exact valuations $\mathbf{v}$.

### 4.2 Exact BigInt Gauss-Lagrange Results (`0` Lattice Errors)
Reducing $(\mathbf{g}_1, \mathbf{g}_2)$ via exact BigInt 2D Gauss-Lagrange yields reduced shortest basis $(\mathbf{u}_1, \mathbf{u}_2)$ with norms $\lambda_i = \|\mathbf{u}_i\|_2$, Gram determinant $\Delta = \|\mathbf{u}_1\|^2 \|\mathbf{u}_2\|^2 - \langle \mathbf{u}_1, \mathbf{u}_2 \rangle^2$, and **Minkowski Shortest-Vector Anomaly** $\mu(\mathbf{v}) = \lambda_1 / \Delta^{1/4}$:

1. **Physical Real Orbits & Cycles Collapse $\mu(\mathbf{v}) \to 0$ with $|z(\mathbf{u}_1)| = 1$:**
   - `c=+1` trivial `{1} x14`: $\log_{10}\lambda_1 = 0.6021$, $\log_{10}\lambda_2 = 8.7888$, $\mu = 0.00008$, `|z(u1)| = 1`, `PosOrth = True`.
   - `c=+1` orbit $x_0 = 27, T = 41, S = 70$: $\log_{10}\lambda_1 = 3.7313$, $\log_{10}\lambda_2 = 21.1078$, $\mu = 0.00000$, `|z(u1)| = 1`, `PosOrth = True`.
2. **Exact $+1 \leftrightarrow -1$ Isometry & Orthant Polarity Inversion on Sturmian $\log_2 3$ Resonances:**
   Under $c \mapsto -c$, the lattice $\Lambda_{-c}^{\text{odd}}(\mathbf{v})$ is **strictly isometric** to $\Lambda_{+c}^{\text{odd}}(\mathbf{v})$ via $(x_0, \dots, x_T, z) \mapsto (-x_0, \dots, -x_T, z)$, preserving $\lambda_1, \lambda_2, \mu$, and $|z(\mathbf{u}_1)|$ identically while **flipping the Positive Orthant polarity**:
   - At $(T, S) = (7, 11)$: `|z(u1)| = 4`, $\mu = 0.34320$, **`c = +1` is `PosOrth = False`** (all entries negative) while **`c = -1` is `PosOrth = True`**.
   - At $(T, S) = (12, 19)$ and $(17, 27)$: `|z(u1)| = 39` ($\mu = 0.94062$ and $0.05064$), **`c = +1` is `PosOrth = True`**, **`c = -1` is `PosOrth = False`**; at $(17, 27)$ **`c = +5` is also `PosOrth = True`** (`|z(u1)| = 39`, and `min=187`, `min=347` actually exist as $(17, 27)$-cycles of $3x+5$!).
   - At the celebrated convergent $(T, S) = (41, 65)$ ($2^{65}/3^{41} \approx 1.011$): $\lambda_1 \approx 10^{7.7578}$, $\lambda_2 \approx 10^{14.5063}$, $\mu = 0.00042$, **`|z(u1)| = 28,612`**, with `c = +1` locked in the negative orthant (`PosOrth = False`) and `c = -1` in the positive orthant (`PosOrth = True`). Unless $28{,}612 \mid c$, any positive $z = 1$ realization of the $(41, 65)$ Sturmian resonance is pushed out along $\mathbf{u}_2$ by the full Minkowski gap (`\sim 10^{14.5}`), preventing positive $c = +1$ closure.
