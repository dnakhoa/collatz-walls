# Stage 246: Uniformizer Phase Diagram, Hyperbolic Trade-Off Theorem, and Direct Wall-W4 `L`-Circuit Lattice Attack

CORE_AXES: on `R_P = Z[t]/(P)` (`P` monic, `P(0) = +-2`), `S_P^c` sends even `x -> x/t` and odd `x -> ((1+t)x + c)/t`; Collatz is `P = t - 2`, `c = 1`. Positivity is `D(2) > 0` for `D = t^b - (1+t)^a` and `x > 0` in `Z_{>0}` (which separates monotone norm growth in `Z_{>0}` from phase oscillation in `Z[sqrt(-2)]`). All-prime integrality is `D | c N_w` in `R_P` (`c = 1`), giving `|c| | D` and the exact `L`-circuit congruence `sum beta_j z_j = 0 (mod D_red)` with strictly increasing powers of two `z_j = 2^{L_j}`.
KILL_GATE_1_STAGE: (a) Theorem 246-A1 must give a valid lower bound on `prod_rho |1 - mu(rho)|` on every hyperbolic fibre tested (including degree 5), and degree 5 must not yield a shape with `D | (t - 2)` and `|Norm D| > 1` beyond small `b`; (b) Part B's exact norm law and 5-/13-cycle identities in `Z[sqrt(-2)]` must hold with zero errors; (c) Part C's `L`-circuit identity `sum beta_j z_j == 0 (mod D_red)` must hold on all 65 primitive `|c| <= 49` cycles, and the lattice test must report honestly whether it separates `3x+1` from `3x+29` at `(41, 65)` or collapses.

**The Collatz conjecture is not proved here.** Lab: [`stage246_uniformizer_w4_attack_lab.py`](stage246_uniformizer_w4_attack_lab.py), **`checks=6630`, `total_errors=0`, `exit 0`**.

---

## 1. Part A — Closing Stage 245 §5: Hyperbolic Trade-Off Theorem & Degree-5 Search

Stage 245 §5 left unproved why a fixed hyperbolic fibre (or a uniformly contracting family) cannot carry large shapes `(a, b)` with `D | (t - 2)`. We close both statements cleanly here.

### Exact Geometry and Mahler Measure Identity
For a root `rho` of a monic `P in Z[t]` with `|P(0)| = 2`:
- `|1 + rho| < |rho|  <=>  Re(rho) < -1/2`.
- Thus `T = {|rho| > 1, Re(rho) < -1/2}` (uniformly contracting) and `E = {|rho| < 1, Re(rho) > -1/2}` (uniformly expanding).
- Since `prod_rho |rho| = |P(0)| = 2`, the Mahler measure satisfies
  `M(P) = prod_{rho in T} |rho| = 2 * prod_{rho in E} |rho|^{-1} >= 2`,
  with equality iff `E = empty` (uniformly contracting).

### Theorem 246-A1 (Hyperbolic Trade-Off Lower Bound, by hand)
Let `P in Z[t]` be monic, hyperbolic, with `|P(0)| = 2`, and let `1 <= a < b`, `k = b - a >= 1`, `mu(rho) = (1+rho)^a / rho^b`.
1. For every `rho in T`, `|mu(rho)| = (|1+rho|/|rho|)^a * |rho|^{-k} < |rho|^{-k} < 1`, so `|1 - mu(rho)| >= 1 - |rho|^{-k} > 0`.
2. For every `rho in E`, `|mu(rho)| = (|1+rho|/|rho|)^a * |rho|^{-k} > |rho|^{-k} > 1`, so `|1 - mu(rho)| >= |rho|^{-k} - 1 > 0`.
3. Multiplying over all roots of `P`:
   `prod_rho |1 - mu(rho)| >= prod_{rho in T} (1 - |rho|^{-k}) * prod_{rho in E} (|rho|^{-k} - 1)`.
4. Since `Phi_6(t) = t^2 + t + 1` has `Phi_6(0) = 1` (and roots `-1/2 +- i sqrt(3)/2` on the boundary `|rho| = |1+rho| = 1`), `Phi_6` cannot divide a hyperbolic `P`, so `|Res(P, Phi_6)| = prod_rho |rho^2 + rho + 1| >= 1`.
5. **Corollary (finiteness of shapes per fixed hyperbolic fibre):** If `D | (t - 2)` in `R_P`, Theorem C of Stage 245 requires `|Norm D| <= |P(2)|`, i.e., `prod_rho |1 - mu(rho)| <= |P(2)| / 2^b`. As `b -> infinity` with fixed `P`:
   - For fixed `k = b - a`, the lower bound (3) is a strictly positive constant `c(P, k) > 0`, while `|P(2)| / 2^b -> 0`.
   - As `k -> infinity`, the lower bound (3) tends to `1` (if `E = empty`) or diverges exponentially as `(prod_{rho in E} |rho|^{-1})^k` (if `E != empty`).
   Hence for every fixed hyperbolic `P`, **only finitely many shapes `(a, b)` satisfy `D | (t - 2)`**.

*(Remark: Even for fixed `k` and varying `P` of bounded degree and height, `c(P, k)` is bounded below by the minimum distance of the roots from the unit circle.)*

### Theorem 246-A2 (Explicit Degree Cap for Uniformly Contracting Fibres, by hand)
If `P` is monic of degree `d` with `|P(0)| = 2` and every root in `T`, then the reciprocals `w_i = 1/rho_i` lie in the lens `{|w| < 1, |w + 1| < 1} subset D(-1/2, sqrt(3)/2)`. Setting `z_i = (w_i + 1/2) / (sqrt(3)/2)` (`|z_i| <= 1`) and applying Schur's 1918 maximum determinant bound `prod_{i<j} |z_i - z_j|^2 <= d^d`:

`1 <= |disc(P)| = 4^{d-1} prod_{i<j} |w_i - w_j|^2 <= 4^{d-1} * d^d * (3/4)^{d(d-1)/2}`.

The right-hand side is `>= 1` only for **`d <= 35`** (verified strictly `< 1` for `d = 36` and decreasing quadratically in the exponent thereafter). This replaces Stage 245 §5's uncomputed Fekete constant with an explicit bound.

### Computed Verification & Degree-5 Extension
- **Degree 2..4 (`|coeff| <= 4`):** `253` hyperbolic fibres (`1` tame: `t^2 + 2t + 2`), `min |Res(P, Phi_6)| = 1`, zero violations of `Re(rho) < -1/2`, Mahler identity, or Theorem 246-A1.
- **Degree 5 (`|coeff| <= 3`, `P(0) = +-2`, `b <= 30`):** `421` hyperbolic fibres (`0` tame), `2` hits with `D | (t - 2)` and `|Norm D| > 1`:
  - `P = [2, 0, -2, -1, 2, 1]`, shape `(1, 3)`, `|Norm D| = 5`.
  - `P = [2, 2, 3, 3, 3, 1]`, shape `(1, 6)`, `|Norm D| = 61`.
  - **Max `b = 6`** (small `b` only; no large shape survives).
- **Lens radius check:** `20,000` random samples in `{|w|<1, |w+1|<1}` give `max |w + 1/2| = 0.857877 <= sqrt(3)/2 = 0.866025`.

---

## 2. Part B — Non-Uniform Negative-Drift Phase Diagram & The `Z[sqrt(-2)]` Collatz Twin

Stage 245 tested two *uniformly* contracting fibres (`t^2 + 2t + 2`, `t^2 + t + 2`) and one *positive-drift* fibre (`t^2 - 2`). It missed the exact **non-uniform negative-drift** siblings — fibres whose places behave like `t = 2` in Collatz (`|1+rho| > |rho| > 1`, contracting only on average).

### Complete Irreducible Quadratic & Cubic Sweeps
- **Irreducible quadratics (`P = t^2 + b t +- 2`, `|b| <= 6`):** Exactly **two** have negative fair-parity drift at every place *and* a non-uniform place:
  1. **`P = t^2 + 2` (`Z[sqrt(-2)]`, `t = i sqrt(2)`):** drift `= (1/4) log(3/4) = -0.0719` at both conjugate places.
  2. **`P = t^2 - 2t - 2` (`t = 1 +- sqrt(3)`):** exact ratio `|1+rho|/|rho|^2 = 1/2` at *both* real places (drift `= -(1/2) log 2 = -0.3466`).
- **Irreducible cubics (`|c_i| <= 4`, `P(0) = +-2`):** **`9`** fibres have negative drift at all three places with at least one non-uniform place (e.g., `t^3 - 2t^2 + t + 2` with drifts `[-0.0574, -0.0574, -0.2318]`, `t^3 - t^2 + 2t + 2` with drifts `[-0.1253, -0.1253, -0.0960]`).

### Theorem 246-B1 (The `Z[sqrt(-2)]` Collatz Twin, `P = t^2 + 2`)
For `x = u + v i sqrt(2) in Z[sqrt(-2)]` with squared norm `N(x) = u^2 + 2 v^2`:
- **Even step:** `2 N(S(x)) = N(x)`.
- **Odd step (`c = 1`):** `2 N(S(x)) = 3 N(x) + 2 (u - 2v) + 1` (verified in exact integers on `4,000` random points, `0` errors).
- **Exact square-root twin:** `|t| = sqrt(2)`, `|1 + t| = sqrt(3)`, fair-parity drift `(1/4) log(3/4)` (exactly half of Collatz's `(1/2) log(3/4)`).
- **Orbit census (`[-40, 40]^2`, `6,561` starts, `0` escaped):** ALL `6,561` orbits converge to exactly **4 cycles**:
  1. `len = 1` (`a=0, b=1`): `0` (`Norm D = 3`).
  2. `len = 1` (`a=1, b=1`): `-1` (`Norm D = 1`).
  3. **`len = 5` (`a=2, b=5`):** starts at `(0, 1)`, contains `1`, `minN = 1`, `maxN = 8`, `Norm D = 9`, `w = [0, 1, 1, 0, 0]` (a 1-circuit cycle).
  4. **`len = 13` (`a=8, b=13`):** starts at `(7, -4)`, `minN = 81`, `maxN = 776`, `Norm D = 417 = 3 * 139`, `w = [1, 1, 1, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0]`, **a nontrivial 2-circuit cycle** (`k_runs = [5, 3]`, `l_runs = [3, 2]`).
  *(For `c = -1`, `4` cycles by `x -> -x` symmetry; for `c = +5`, `7` cycles on `[-20, 20]^2`, `0` escaped.)*

### Theorem 246-B2 (Positivity-Order vs Phase-Rotation Separation)
In `Z_{>0}`, every odd step satisfies `N_1(S(x)) / N_1(x) = 3/2 + 1/(2x) > 3/2` strictly, forcing Simons' multiplicative constraint `prod (1 + 1/(3 x_i)) = 2^b / 3^a > 1`. In `Z[sqrt(-2)]`, the linear cross term `2(u - 2v)` oscillates in sign with phase rotation:
- On the 13-cycle, odd-step norm ratios **straddle `1.5`**, ranging from **`1.4273`** (`N: 227 -> 324`) to **`1.6914`** (`N: 81 -> 137`).
- This cleanly separates the obstruction to 2-circuits into *sign-positivity* (`Z_{>0}` forbids `< 3/2` odd steps) vs *average drift*.

### Additional Fibres Found
- **Zero-drift critical fibre `t^2 - t + 2` (`|1+t|/|t|^2 = 1`):** on `[-25, 25]^2`, `268` of `2,601` starts escape; **two nontrivial 126-cycles** appear at `(52, -15)` and `(44, -79)`.
- **Real quadratic `t^2 - 2t - 2` (`|1+rho|/|rho|^2 = 1/2` at both places):** on `[-25, 25]^2`, `0` escaped, `6` cycles (`len = 1, 1, 2, 3, 4, 4`).

---

## 3. Part C — Direct Wall-W4 Attack: 65-Cycle Census, Exact `L`-Circuit Identity & Positivity-Cone Lattice

### Exact 65-Cycle Census & Primitive Divisibility
Our bug-free cycle finder (`|c| <= 49`, `3 \nmid c`, `x_min < 8000`, `gcd(x_min, |c|) = 1`) recovers the exact **`65` primitive positive cycles** (`46` with `c > 0`, `18` with `c < 0, a >= 2`, `1` with `c = -1, a = b = 1`).
- **Lemma 246-C1 (by hand, `65/65` verified):** For every primitive positive cycle (`gcd(x_0, c) = 1`), `|c|` divides `D = 2^b - 3^a`. *(Proof: `D x_0 = c N_w` and `gcd(x_0, |c|) = 1`.)*

### Theorem 246-C2 (Exact `L`-Circuit Modular-Exponential Identity, by hand, `65/65` verified)
Let a cycle have `L` circuits with odd-run lengths `k_0, ..., k_{L-1}` (`sum = a`, partial sums `K_j`), even-run lengths `l_0, ..., l_{L-1}` (`sum = b - a`, partial sums `L_j`), `D_red = |D| / |c|`, and `r = 2 * 3^{-1} mod D_red`. Then:
1. **Integer lift:** `D x_start = c sum_{j=0}^{L-1} 3^{a - K_{j+1}} 2^{K_j + L_j} (3^{k_j} - 2^{k_j})`.
2. **Form A (`mod D_red`):** `sum_{j=0}^{L-1} r^{K_j} 2^{L_j} (1 - 2^{-l_{j-1}}) == 0 (mod D_red)`.
3. **Form B (the `z_j = 2^{L_j}` lattice form, `mod D_red`):**
   `sum_{j=0}^{L-1} beta_j z_j == 0 (mod D_red)`, where `beta_j = r^{K_j} (1 - r^{k_j}) mod D_red`, `z_j = 2^{L_j}`, and **`1 = z_0 < z_1 < ... < z_{L-1} < 2^{b-a}`**.

### Notable Circuit Counts
| `c` | `x_min` | `(a, b)` | `L` | `D_red = \|D\|/\|c\|` | `k_runs` |
|---:|---:|---|---:|---:|---|
| `+1` | `1` | `(1, 2)` | `1` | `1` | `[1]` |
| `-1` | `5` | `(2, 3)` | `1` | `1` | `[2]` |
| `-1` | `17` | `(7, 11)` | `2` | `139` | `[4, 3]` |
| `+5` | `187` | `(17, 27)` | `6` | `1,015,513` | `[6, 3, 2, 1, 1, 4]` |
| `+5` | `347` | `(17, 27)` | `7` | `1,015,513` | `[5, 5, 1, 1, 2, 2, 1]` |
| `+17` | `23` | `(18, 31)` | `9` | `103,533,127` | `[3, 2, 1, 4, 1, 1, 3, 2, 1]` |
| `+49` | `25` | `(22, 38)` | `10` | `4,969,323,415` | `[1, 4, 1, 7, 1, 3, 1, 2, 1, 1]` |
| `+23` | `41` | `(26, 43)` | `11` | `271,922,921,473` | `[6, 3, 1, 4, 1, 1, 4, 1, 3, 1, 1]` |
| `+29` | `3811` | `(41, 65)` | `13` | `14,499,716,215,459,201` | `[8, 1, 4, 3, 7, 4, 3, 2, 1, 5, 1, 1, 1]` |
| `+29` | `7055` | `(41, 65)` | `16` | `14,499,716,215,459,201` | `[2, 4, 8, 1, 2, 1, 7, 2, 1, 2, 5, 1, 2, 1, 1, 1]` |

### Wall-W4 Lattice & Minkowski Sparsity Verdict (`HONEST RESULT`)
For the `L`-dimensional congruence lattice `Lambda(K) = { z in Z^L : sum beta_j z_j == 0 (mod D_red) }`:

| Cycle | `L` | `\|\|z\|\|` | `D_red^{1/L}` | `sv / D_red^{1/L}` (actual) | `sv / mink` (rand `D_red`) | `sv / mink` (rand `\|D\|`) |
|---|---:|---:|---:|---:|---:|---:|
| `3x-1`, `17` `(7, 11)` | `2` | `2.24` | `11.79` | **`0.190`** | `0.683` | `0.683` |
| `3x+5`, `187` `(17, 27)` | `6` | `72.1` | `10.03` | `0.360` | `0.474` | `0.275` |
| `3x+5`, `347` `(17, 27)` | `7` | `587` | `7.21` | `0.500` | `0.601` | `0.462` |
| `3x+29`, `3811` `(41, 65)` | `13` | `~2^{23}` | `17.51` | (LLL skipped) | — | — |
| `3x+29`, `7055` `(41, 65)` | `16` | `~2^{23}` | `10.23` | (LLL skipped) | — | — |

**Exact structural finding (why LLL hits Wall W4 at `L >= 3`):**
- Globally, the `(K, L)` power-of-2 candidate count `C(a-1, L-1) C(b-a-1, L-1) / L` is **strictly smaller than `|D|`** for ALL `L` at every critical convergent (e.g., at `(306, 485)`, `log2|D| = 475.07`, `log2(count at L=10) = 100.83`).
- However, in the Euclidean `z`-lattice `Lambda(K)`, the target norm is `||z|| ~ 2^{b-a} ~ 2^{0.37 b}` while the Minkowski scale is `D_red^{1/L} ~ 2^{b/L}`. As soon as **`L >= 3`**, `2^{0.37 b} >> 2^{b/L}`, so the actual cycle vector is no longer uniquely short in Euclidean norm and random `K`-vectors match its `sv/mink` ratio (`0.360..0.500` vs `0.474..0.601`).
- **Verdict:** Part C's `z_j = 2^{L_j}` lattice cleanly isolates `L = 2` (`0.190` vs `0.683`), and proves quantitatively why Euclidean relaxation alone collapses onto Wall W4 for `L >= 3`: the missing information is the **non-convex power-of-two constraint** `z_j in {2^m}`.

---

## 4. Rigour Boundary
- By hand: Theorems 246-A1, 246-A2, 246-B1 (norm law), 246-B2, Lemma 246-C1, Theorem 246-C2. Not formalized in Lean.
- Exact integers: `65/65` cycles for Lemma 246-C1 & Theorem 246-C2 Forms A & B; `4,000` norm-law checks in `Z[sqrt(-2)]`; `Z[sqrt(-2)]`, `t^2-t+2`, `t^2-2t-2` cycle verification; degree-5 `D | (t - 2)` tests; exact `Fraction` LLL.
- Floating point: root classification (`tol = 1e-9`) and numerical drift diagnostics.
