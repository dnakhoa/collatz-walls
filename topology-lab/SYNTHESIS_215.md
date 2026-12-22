# Collatz `topology-lab` Synthesis (Stages 1–215)

**The Collatz conjecture is not proved here.** Across 215 experimental and formal stages inside `topology-lab/`, every tested proof strategy has been mapped either to a **verified partial theorem / quantitative record** or to an explicit **barrier (`Walls W1–W5`)** confirmed against the sibling suite (`3x+1`, `3x-1`, `3x+5`, `5x+1`).

---

## 1. Verified Quantitative Records & Certified Lower Bounds

| Result | Exact Certified Scope | Comparison Baseline | Key Artifact / Verification |
| --- | --- | --- | --- |
| **Non-trivial $L$-circuit exclusion ($2^{71}$)** | **No nontrivial cycle with $L \le 113$** ($\ge 114$ distinct local minima; `0` missing widths) | Hercher (2023): `L <= 91`; External Lean RL: `L <= 94`; `G_2`-only: `L <= 104` | [`STAGE213_BARINA_CYCLE_BOUND.md`](STAGE213_BARINA_CYCLE_BOUND.md) (`beast_a_g3_cert.py prove 7 9 71`) |
| **Non-trivial $L$-circuit exclusion ($2^{68}$)** | **No nontrivial cycle with $L \le 111$** | Classical: `L <= 88`; `G_2`-only: `L <= 102` | `beast_a_g3_cert.py prove 7 9 68` |
| **3-block `G_3` roadmap ($2^{71}$)** | Dual-verified `31` cached widths `B <= 250` (`0` mismatches); `L <= 116` requires `10` widths `[370..2482]` | `g3_second_check.py 250 6` (`0` errors) | [`STAGE215_G3_RECORD_PUSH.md`](STAGE215_G3_RECORD_PUSH.md) (`plan 8 10 71`) |
| **Backward predecessor exponent** | **$\gamma_{19} \ge 0.909437$** (`387,420,489` exact 128-bit inequalities, `0` violations) | Krasikov–Lagarias (2003): $\gamma \approx 0.84$ | [`OPEN_BARRIER.md`](OPEN_BARRIER.md#L368) (`kl_exact_cert.c`) |
| **2-adic survivor dimension & Cramér–Lundberg root** | Exact survivor dimension $H_2(\log_3 2) \approx 0.949956$; exact MGF root $\theta^* = 1$ ($2^{\theta+1} - 3^\theta = 1$, empirical `0.9440`) | Exact integer solution unique to $q = 3$ | [`STAGE210_TAG_MANE_COHOMOLOGY.md`](STAGE210_TAG_MANE_COHOMOLOGY.md) |
| **Pure `abc` vs Baker/Rhin crossover** | Verified $abc_{\varepsilon=0.05}$ (`a >= 15,601`) and RST sub-exp $abc$ (`a >= 10,781,274`) weaker than Rhin (`a^{-13.3}`) | 120-digit `Decimal` CF convergents of $\log_2 3$ | [`STAGE212_YU_ABC_CYCLES.md`](STAGE212_YU_ABC_CYCLES.md) |

---

## 2. Standalone Pure Lean 4 Verification Core (`Lean v4.36.0`, Zero `Mathlib`, Zero `sorry`)

Every file below compiles directly via `lean <file>` with `#print axioms` restricted strictly to `[propext, Quot.sound]`:

1. [`SolitonSurplus.lean`](lean/CollatzCore/CollatzCore/SolitonSurplus.lean) — NAF/soliton surplus conservation (`7` theorems, exact periodic/decoupling sector identities).
2. [`CrashResonance.lean`](lean/CollatzCore/CollatzCore/CrashResonance.lean) — Infinite-$k$ 2-adic LTE resonance classification across `3x-1` crash states and Mersenne-3 dips (`8` theorems).
3. [`CapacitorPotential.lean`](lean/CollatzCore/CollatzCore/CapacitorPotential.lean) — Exact algebraic capacitor potential `Psi` proving **Theorem C1** (`256 * Psi(syr x) = 243 * Psi x`) and **Theorem C2** (`capacitor_no_two_ups`).
4. [`CircuitPinch.lean`](lean/CollatzCore/CollatzCore/CircuitPinch.lean) — Exact 1-circuit divisibility pinch `one_circuit_divisibility_pinch` and gap inequality `one_circuit_gap_upper`.
5. [`CycleChainG2.lean`](lean/CollatzCore/CollatzCore/CycleChainG2.lean) — 2-block `G_2` carry-collapse, `syr_two_block_step`, discrete pigeonhole pin bounds, and 1-circuit kill helpers (`9` theorems).
6. [`CycleChainG3.lean`](lean/CollatzCore/CollatzCore/CycleChainG3.lean) — 3-block `G_3` carry-collapse, `syr_three_block_step`, height/sum bounds, and 3-block cycle pinch (`8` theorems).

*(Additional Lean 4 + Mathlib formalizations of the classical Terras bijection, `periodic`, `descends`, and the `-1` sign wall theorem also reside in `topology-lab/lean/CollatzCore/CollatzCore/`.)*

---

## 3. Complete Map of Audited Dead-End Walls (`W1–W5`) Through Stage 215

| Wall | Core Obstruction | Strategies Shown Blocked (Stages 1–215) |
| --- | --- | --- |
| **W1 — Measure Zero Is Not Empty** | Density-1 contraction and Fourier bounds leave an uncountable $\mathbb{Z}_2$ survivor Cantor set ($\dim_H \approx 0.95$) that cannot forbid sparse integer trajectories. | Terras stopping density, Chernoff `(3125/3456)^m` bounds, Tao 3-adic measure & Walsh–Fourier $\ell^2$ majorants, Mahler `3/2`, sum-product / Poincaré anti-clustering (`206`). |
| **W2 — Sign Blindness** | Exact conjugacy $J: x \mapsto -x$ makes `3x+1`, `3x-1`, and `3x+q` identical in 2-adic cylinders, drift, coalescence, and finite transfer spectra. | 2-adic topology, unitaries on $\ell^2$, high-altitude `(x, x+2)` coalescence (`209`, `526 == 526` $J$-twin bijection), backward-tree branching $\mu_3(\alpha)$ (`211`), 2-adic Ruelle zeta operators (`214`, `0.00e+00` $J$-error). |
| **W3 — Diophantine Precision** | Excluding general $L$-circuits as $L \to \infty$ requires exponential improvements beyond Baker, Rhin ($a^{-13.3}$), sub-exponential $abc$, and Yu 2-adic bounds. | `1`-circuit & `m`-circuit elimination (`L <= 113` at $2^{71}$), $abc$ / sub-exponential RST $abc$ (`212`), Kunrui Yu 2-adic cofactor bounds (`212`), global finiteness of Mañé–Aubry $M_{3,+1}(x)$ (`210`). |
| **W4 — Expectation $< 1 \not\implies 0$** | Any statistical equidistribution, random walk, or subcritical spectral radius leaves hidden finite cycles or disconnected components unexcluded. | Unitary character sums on $\mathbb{Z}/(2^b-3^a)$, Mañé–Aubry Cramér–Lundberg tail $\theta^* = 1$ (`210`), finite-graph resistance & Martin multiplicity (`211`), positivity-cut Fredholm radius $\rho_1 < 1$ (`214`). |
| **W5 — Finite-State & Computational No-Go** | Finite-modulus / finite-depth / low-degree certificates either pass `-1` and `3x+5` cycles, lose exponentially per level, or encode full Turing universality. | Finite-depth 3-adic operators ($\gamma_k < 1$, Theorem S), Boolean Fourier juntas (`207`), matrix/rewriting termination (`60`), De Mol 2-tag systems (`210`, `('bc', 'aaa')` at 3-symbol universal boundary). |
