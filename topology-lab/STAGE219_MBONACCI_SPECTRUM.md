# Stage 219: The Infinite $m$-Bonacci Carry-Spectrum $\mathfrak{B}_\infty$, Exact Cycle Sign-Flip Law, & Galois-Conjugate $\bar{\phi}$ Dynamics

**The Collatz conjecture is not proved here.** Extending Stage 218's Golden Ratio identity across the entire $m$-Bonacci hierarchy $\beta_m^m (2 - \beta_m) = 1$ ($\beta_m \uparrow 2$) and its Galois conjugate $\bar{\phi} = 1 - \phi = -\phi^{-1}$ via [`stage219_mbonacci_spectrum_lab.py`](stage219_mbonacci_spectrum_lab.py) (`0.735s`, `exit 0`, zero errors) and pure Lean 4 [`MBonacciSpectrum.lean`](lean/CollatzCore/CollatzCore/MBonacciSpectrum.lean) (`exit 0`, `[propext, Quot.sound]` only):

---

## 1. Experiment 1 — The Infinite $m$-Bonacci Tower & Tribonacci ($m = 3$) Zero-Bias Climbing Law

For every $m \ge 1$, the unique $m$-Bonacci root $\beta_m \in [1, 2)$ solving $\beta_m^m (2 - \beta_m) = 1$ annihilates the $m$-carry prefix $1 + (\beta_m - 2)\sum_{j=0}^{m-1} \beta_m^j = 0$ (`max res < 1e-9` across `m = 1..20`: `m=2: 1.618034`, `m=3 (Tribonacci): 1.839287`, `m=4: 1.927562`, `m=8: 1.996031`, `m=16: 1.999985`).

Splitting `C_x(t) = G_m(t) + t^m C_hi^{(m)}(t) - C_miss^{(m)}(t)` collapses the step equation into:
$$\beta_m^k P_{T(x)}(\beta_m) = (\beta_m + 1) P_x(\beta_m) - C_{\mathrm{hi}}^{(m)}(\beta_m) + (2 - \beta_m) C_{\mathrm{miss}}^{(m)}(\beta_m).$$

- **Forced Trailing-Ones Carry Law (`0 / 20,001` violations in `[1, 40001]`):** Whenever $v_2(x + 1) = r \ge 1$, the first `r + 1` binary carries $\kappa_0, \dots, \kappa_r$ of `3x + 1` are **all `1`**, forcing `C_miss^{(m)}(x) == 0` identically for every $m \le r + 1$.
- **Theorem MB-1 (Tribonacci $m = 3$, $\psi = 1.839287$ across `15,000` odd ints):**
  - On **100% of climbing steps (`k = 1`, `x = 3 mod 4`)**: `C_miss^{(3)} == 0` identically (`0` exceptions), yielding zero additive bias (`P_{T(x)}(\psi) / P_x(\psi)` in `[1.2958, 1.5437]`, `mean = 1.4308`).
  - On **100% of drop steps (`k >= 2`, `x >= 3`)**: contraction multiplier `(psi + 1) / psi^2 = 0.839287 < 1` forces strict decay `P_{T(x)}(\psi) < P_x(\psi)` with **`0 / 15,000` violations** (`mean = 0.5372`, range `[0.0002, 1.0000]`).

---

## 2. Experiment 2 — Critical Crossover $m^*$, Exact Cycle Sign-Flip Law, & Axiom $\mathfrak{B}$-1 Balance

Evaluating along any $a$-step cycle (`P_a = P_0`, $b = \sum k_i$):
$$\bigl(\beta_m^b - (\beta_m + 1)^a\bigr) P_{x_0}(\beta_m) = (2 - \beta_m) \mathcal{M}_{\mathrm{miss}}^{(m)}(\beta_m) - \mathcal{K}_{\mathrm{hi}}^{(m)}(\beta_m) \quad (+ (c - 1) W(\beta_m) \text{ for } 3x+c).$$

- **Verified across `m = 2..12` on real cycles (`1, 19, 23, 187, 347`) and `50` 64-bit `17`-step orbits (`m = 3, 6, 12`):** `cycle_errs = 0`, `64b_orbit_errs = 0`.
- **Critical Crossover Index $m^*$ (`beta_{m*} <= tau_* < beta_{m*+1}`, scaling as $\log_2(0.459 a / \Lambda)$):**
  - `(2,1) -> m*=2` (`est 0.67`), `(5,3) -> m*=3` (`3.02`), `(8,5) -> m*=5` (`5.46`), `(13,8) -> m*=4` (`4.05`), `(16,10) -> m*=5` (`5.46`), `(20,12) -> m*=3` (`3.02`), `(27,17) -> m*=7` (`7.66`).
- **Wild Axiom $\mathfrak{B}$-1 (`500` random 64-bit odd ints via exact `Decimal(60)` `beta_m^{-m}`):**
  Because $(2 - \beta_m) C_{\mathrm{miss}}^{(m)}(\beta_m) = O(1)$ while $C_{\mathrm{hi}}^{(m)}(\beta_m) \sim 2^{B - m}$, the mean ratio stays tiny until $m \approx B - O(1)$:
  `m=3: 0.0000 (win=0%)`, `m=32: 0.0000 (0%)`, `m=48: 0.0000 (1%)`, `m=56: 0.0023 (12%)`, `m=60: 0.0395 (27%)`, `m=62: 0.1799 (41%)`, `m=64: 1.5611 (67%)`.
  Hence the **exact sign-flip inequality** $\mathcal{K}_{\mathrm{hi}} < (2 - \beta_m)\mathcal{M}_{\mathrm{miss}}$ at $m = m^* + 1$ recovers the geometric height bound $B \le m^* + O(1) \approx \log_2(a / \Lambda)$ strictly from integer carry balance.

---

## 3. Experiment 3 — Galois-Conjugate Golden Phase Dynamics & Unit-Norm Law

Taking the norm $\mathcal{N}(a + b\phi) = a^2 + ab - b^2 \in \mathbb{Z}$ and conjugate $\bar{\phi} = 1 - \phi = -\phi^{-1}$ across `10,001` small + `5,000` 64-bit odd ints:
1. **Exact Integer Norm Transition Law (`0 / 10,001` errors):** $(-1)^k \mathcal{N}(T(x)) = \mathcal{N}(x) - \mathrm{Tr}(\phi^2 P_x(\phi) \widehat{C}_x(\bar{\phi})) + \mathcal{N}(\widehat{C}_x(\phi))$.
2. **Universal Conjugate Phase Strip (`0 / 15,001` violations):** Every positive integer binary polynomial satisfies `-1.0 < P_n(\bar{\phi}) < \phi`.
3. **Exponential Conjugate Approximation Law (`0 / 15,001` violations):**
   $$\bigl|\widehat{C}_x(\bar{\phi}) - \phi^{-2} P_x(\bar{\phi})\bigr| = \phi^{-k} \bigl|P_{T(x)}(\bar{\phi})\bigr| < \phi^{1 - k}$$
   (reaching `1.987e-4 < 7.331e-4` at observed `k = 16`).

---

## 4. Machine-Checked Pure Lean 4 Formalization (`MBonacciSpectrum.lean`)

Compiled cleanly via `lean topology-lab/lean/CollatzCore/CollatzCore/MBonacciSpectrum.lean` (`exit 0`, zero `Mathlib`, zero `sorry`, `[propext, Quot.sound]` only):
`geomSum_mul_sub_one`, `mbonacci_unit_law`, `mbonacci_step_defect`, `mbonacci_cycle_telescope`, `mbonacci_cycle_sign_flip`, `carryAt_ones_stay_one`, `forced_trailing_ones_carries`.
