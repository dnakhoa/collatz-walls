# Stage 197: Route Selection & Archived Parked Routes

**Collatz conjecture status: NOT proved here.**  
**Audit Script:** [`stage196_audit.py`](stage196_audit.py) (`0.560s`, `exit 0`)

Following the Stage 196 self-audit, three routes are **archived/parked** with only their verified facts kept on record, and **one single route** is locked in to continue forward.

---

## Parked Routes (Saved & Closed for Now)

### Parked Route 1: Inverse-Semigroup Basin Anisotropy & Boundary Cuts
- **Verified Facts Kept:** Over $N = 100{,}001$ odd integers in `[1, 200001]`, `basin(4x + c) == basin(x)` holds with `0` violations (`25,000` checks each for `c = -1, +5`). Under `3x - 1` (`min=17: 0.3495`, `min=1: 0.3288`, `min=5: 0.3217`), neighbor cuts (`x -> x+2`: `0.5333`, bit-1 flip: `0.5247`) mix significantly less than the IID baseline (`0.6663`). Under `3x + 5`, `5 | x` invariance pins `mod 5` spread at `0.6212` and produces above-random cuts (`~0.744` vs `0.6837`).
- **Overclaim Withdrawn:** The apparent growth in `mod 3^k` spread (`m=3, 9, 27`) has `chi2/df = 0.50, 0.58, 0.60` (`c = -1`) and `0.62, 0.94, 0.76` (`c = +5`) — pure finite-sample multinomial noise (`chi2/df < 1`).
- **Why Parked:** Basin partitions exist only for multi-cycle siblings (`3x-1`, `3x+5`) and do not directly constrain single-basin `3x + 1`.

### Parked Route 2: Exact Cayley-Graph Zero-Sum DP (`C(v) mod p`)
- **Verified Facts Kept:** Exact 2D DP (`0` count mismatches) computed $N_0(T, S; p)$ across primes $p \le 1000$ dividing $|2^S - 3^T|$ for `T = 5..14` and exhaustive $z_{\min}^*(T, S)$ for `(5,8)..(9,15)`. Confirmed small-$p$ thermalization (`p*N0/Tot in 0.938–1.133`) for $T \ge 12$, plus exact all-composition misses at `(5, 8)` (`min_z = 13`), `(8, 13)` (`min_z = 233`), and `(9, 14)` (`min_z = 3299`).
- **Overclaim Withdrawn:** The `N0 = 0` counts at `(5, 8)` mod `13` (`N_neck = 7`, `lambda = 0.5385`, `exp(-lambda) = 0.5836`) and `(8, 13)` mod `233` (`N_neck = 99`, `lambda = 0.4249`, `exp(-lambda) = 0.6538`) are explained by cyclic-shift necklace grouping + Poisson sparsity, not a structural barrier breaking W4.
- **Why Parked:** Modular DP thermalizes on small primes ($p \ll 2.839^T$) and scales exponentially too slowly to reach large prime factors $p \sim 3^T$.

### Parked Route 3: Ray-Collapsed Quotient Metric ($\pi_c$: `4y + c -> y`)
- **Verified Facts Kept:** Exact identity $T_c(\pi_c(x)) = T_c(x)$ holds with `0` errors across all odd $x \in [1, 20001]$ for `c in {+1, -1, +5}`. Exactly `75.00%` of odd integers are Ray Cores, equidistributed `0.333/0.333/0.333 mod 3`, reducing mean Syracuse stopping time over `[1, 50001]` from `35.532 -> 34.532` (`c=+1`), `23.681 -> 22.728` (`c=-1`), and `24.926 -> 24.405` (`c=+5`).
- **Why Parked:** Strictly a constant-factor normalization (drops the 25% `4y+c` fiber, saving `~0.5–1.0` step) rather than a new obstruction mechanism.

---

## Selected Route Forward (Active Track): Route 4 — Hardened $(T+2)$-D Orbit-Lattice Geometry on Non-Dropping & Closed Cones

### What Survived the Stage 197 Audit
1. Stage 196's lex-min necklace table missed open `z(u1) = 1(+1)` solutions on rotated tuples at `(8, 13)` (`153` `Pos(+1)` total, `8` with `z=1` vs `154` `Pos(-1)`, `11` with `z=1`).
2. **Rotation-invariant asymmetries that held unconditionally across all compositions of `(5,8)..(8,13)`:**
   - `z=1(+1) = 0` at `(5, 8)`, `(6, 10)`, `(7, 11)` vs `z=1(-1) = 2, 4, 10`.
   - Filtering for strictly **non-dropping** `z=1` shortest vectors (`x_j >= x_0` for all `j = 1..T`) leaves **`NonDrop(+1) = 0`** across all four bands `(5, 8)..(8, 13)`, versus `NonDrop(-1) = 1` at `(7, 11)` (the `[17..91]` cycle).

### Exact Plan Going Forward (No Overclaiming)
Instead of inspecting only the Gauss-Lagrange shortest vector `u_1` or only lex-min necklaces, Route 4 moves directly to the **exact affine slice condition** along the 1D sublattice `g_2 + k * g_1` (`z = 1`):
1. Any non-trivial cycle (`x_T = x_0`) or non-dropping minimal counterexample (`x_j >= x_0` for all `j = 1..T`) lies in a rotation-invariant polyhedral cone intersected with the lattice `Lambda_c^{odd}(v)`.
2. Rather than stopping at `u_1` (which fails when `|z(u_1)| > 1`), compute the **exact affine `z = 1` feasibility interval** `[k_min, k_max]` enforcing `x_j(k) >= x_0(k) >= 1` for every `j`, testing whether the **cone width `(x_j >= x_0)` alone** forces an explicit exponential minimum height bound on `x_0` for `c = +1` (vs permitting tiny cycles for `c = -1`) and how `c = +1` vs `c = -1` splits the exact `x_0 >= 1` feasible region across all rotations up to `T <= 14`.
