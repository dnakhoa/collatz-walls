# Stage 220: Universal Collatz Imaginary Unit ($\omega = e^{2\pi i/3}$ in $\mathbb{Z}[\omega]$), Carry-Complex Resultant Norm Law, $\mathbb{F}_2[t]/\mathbb{F}_3[u]$ Cohomology, & Deterministic Two-Step High-Bit Carry Floor

**The Collatz conjecture is not proved here.** Lifting Stage 217's Carry-Complex Ring $\mathfrak{C}_{a,b}$ into an explicit imaginary-unit carry ring $\mathbb{Z}[\omega]$ ($\omega^2 + \omega + 1 = 0$), exact Bareiss Sylvester resultants, characteristic-2/3 polynomial cohomology, and an exact two-step high-bit carry lower bound via [`stage220_eisenstein_resultant_lab.py`](stage220_eisenstein_resultant_lab.py) (`4.022s`, `exit 0`, `total_errors=0`) and standalone pure Lean 4 [`EisensteinCarry.lean`](lean/CollatzCore/CollatzCore/EisensteinCarry.lean) (`exit 0`, zero warnings/errors):

---

## 1. Experiment 1 — The Universal Collatz Imaginary Unit $\omega = e^{2\pi i/3}$ in $\mathbb{Z}[\omega]$

Evaluating binary polynomials at the primitive cube root of unity $\omega$ ($P_3(\omega) = 1 + \omega = \zeta_6$, $\zeta_6^2 = \omega$, $P_5(\omega) = 1 + \omega^2 = -\omega$, and $\pi_7 := \omega - 2$ with Eisenstein norm $\mathcal{N}(\pi_7) = 7$) turns arbitrary-size integers into mod-3 bit-popcount vectors $(n_0 - n_2,\, n_1 - n_2)$:

- **12,000 odd integers (`10,000` in `[1, 20001]` + `2,000` 64-bit) across all 4 siblings (`3x+1`, `3x-1`, `3x+5`, `5x+1`):**
  - `0` mismatches on the mod-3 popcount evaluation `P_x(\omega)` and `C_x(\omega)` (`0..1999`), and `0` mismatches on the exact rotation-carry law $\omega^k P_{T(x)}(\omega) = P_q(\omega) P_x(\omega) + c + (\omega - 2) C_x(\omega)$.
  - Bit-length logarithmic compression: `0` norm bound violations; across the `2,000` 64-bit ints, max `|P_x(\omega)| / (B+1) = 0.1775` and max `|C_x(\omega)| / (B+2) = 0.0857`.
- **13 Real Cycles + Exact `2b \equiv a \pmod 6` Splitting Law:**
  - `cyc_errs = 0` across all `13` real cycles for $(\omega^b - P_q(\omega)^a) P_{x_0}(\omega) = c W_{\mathbf{v}}(\omega) + (\omega - 2) K_{\mathbf{v}}(\omega)$.
  - Across all `10` `3x+c` real cycles folded to minimal $m$-fold periods where `2mb \equiv ma \pmod 6`, **and** `10` naturally occurring primitive $|c| \le 49$ (`3 \nmid c`) cycles in `[1, 400]` hitting `2b \equiv a \pmod 6`: $\omega^b = \zeta_6^a$, $\pi_7 \mid c W_{\mathbf{v}}(\omega)$ in $\mathbb{Z}[\omega]$ with exact quotient $-K_{\mathbf{v}}(\omega)$ (`cyc_errs = 0`), and $7 \mid \mathcal{N}(c W_{\mathbf{v}}(\omega))$.
- **64-bit Eisenstein Phase Bias Audit (`5,000` samples; Walls `W2` vs `W4`):**
  - `mean C_x(\omega)` breaks `Wall W2` cleanly at fixed $x$: `3x+1: (+0.811, +0.597)` (`rms=2.088`), `3x-1: (-0.046, +0.323)` (`rms=2.008`), `3x+5: (+2.532, +1.170)` (`rms=2.952`), `5x+1: (+0.677, -0.081)` (`rms=2.173`).
  - However, residue histograms modulo $\pi_7$ (`\mathbb{Z}[\omega]/(\pi_7) \cong \mathbb{Z}/7\mathbb{Z}`) remain near-uniform across all 4 siblings (`chi2/6`: `0.453`, `1.839`, `0.691`, `1.035`), confirming `Wall W4` survives quotienting by $\pi_7$.

---

## 2. Experiment 2 — Exact Carry-Complex Resultant Norm Law & Carry-Defect Remainder

Computing exact integer Bareiss Sylvester resultants $\mathrm{Res}_t(G_{a,b}, f) = \prod_{G_{a,b}(\tau)=0} f(\tau)$ on monic $G_{a,b}(t) = t^b - (t+1)^a$ (`Res(G, 2-t) == D = 2^b - 3^a`) across all `9` nontrivial (`b > a`) real `3x+c` cycles (up to `a=17, b=27` for `3x+5` `x_0=187, 347`, where `Res(G, W)` reaches `18` and `16` digits):

1. **Exact Carry-Complex Resultant Norm Law (`0` mismatches):**
   $$c^b\,\mathrm{Res}_t\bigl(G_{a,b}, W_{\mathbf{v}}\bigr) = (2^b - 3^a)\,\mathrm{Res}_t\bigl(G_{a,b}, K_{\mathbf{v}}\bigr).$$
2. **Exact Carry-Defect Remainder Identity in $\mathbb{Z}[t]$ (`0` mismatches):**
   Defining $\Delta_{x_0}(t) = \sum_{k=0}^{B-1} \lfloor x_0 / 2^{k+1}\rfloor t^k = (P_{x_0}(t) - x_0)/(t - 2)$, $Q_{a,b}(t) = (G_{a,b}(t) - D)/(t - 2)$, and $U_{\mathbf{v}}(t) = (c W_{\mathbf{v}}(t) - c W_{\mathbf{v}}(2))/(t - 2)$:
   $$K_{\mathbf{v}}(t) - G_{a,b}(t)\,\Delta_{x_0}(t) = x_0\,Q_{a,b}(t) - U_{\mathbf{v}}(t).$$
3. **Composition-Spectrum Divisibility Audit:**
   `gcd(D, W_{\mathbf{v}}(2)) | Res(G_{a,b}, W_{\mathbf{v}})` holds with `0` exceptions across all `(5,3)` (`N=6`), `(8,5)` (`N=35`), and `(10,6)` (`N=126`, `D=295`) compositions; at `(10,6)`, `0` compositions satisfy `D | W(2)` yet `6` satisfy `D | Res(G, W)` (`spurious = 6`), demonstrating Galois-conjugate divisibility noise (`Wall W4`).

---

## 3. Experiment 3 — Exact $\mathbb{F}_2[t]$ & $\mathbb{F}_3[u]$ (`u = t + 1`) Carry Cohomology

- **$\mathbb{F}_2[t]$ Cohomology (`0` errors across `10` `3x+c` cycles):**
  Since $t \nmid (t^b + (t+1)^a) \pmod 2$, $t$ is invertible mod $(2, t^b + (t+1)^a)$ and recovers $K_{\mathbf{v}}(t) \equiv t^{-1} W_{\mathbf{v}}(t) \pmod{(2,\, t^b + (t+1)^a)}$ identically. Exact distinct-degree factor spectra of $t^b + (t+1)^a$ in $\mathbb{F}_2[t]$:
  `(2,1): 1xdeg2`; `(5,3): 1xdeg5`; `(8,5): 1xdeg3, 1xdeg5`; `(13,8): 1xdeg2, 1xdeg11`; Frobenius squares/4th-powers `(16,10): 2xdeg3, 2xdeg5` and `(20,12): 4xdeg5`; `(27,17): 1xdeg5, 1xdeg22`.
- **$\mathbb{F}_3[u]$ ($u = t + 1 \equiv t - 2 \pmod 3$) $u$-Adic Cohomology (`0` errors):**
  - Across `3,000` sibling step checks (`1,000` odd ints $\times$ `{+1, -1, +5}`): `(u-1)^k P_{T(x)}(u-1) - c \equiv u(P_x(u-1) + C_x(u-1)) \pmod 3`.
  - Across all `10` `3x+c` cycles: $u$-adic inversion $P_{x_0}(u-1) \equiv (u-1)^{-b}(c W_{\mathbf{v}}(u-1) + u K_{\mathbf{v}}(u-1)) \pmod{(3, u^a)}$ holds identically.

---

## 4. Experiment 4 — Deterministic Two-Step High-Bit Carry Floor & Weighted Average at $\tau_*$

For any odd $x \in [2^B, 2^{B+1})$ under `3x + 1`:
- **High branch** ($3x + 1 \ge 4\cdot 2^B$): `kappa_{B+1}(x) == 1`.
- **Low branch** ($3x + 1 < 4\cdot 2^B$): writing $3x + 1 = 2^k T(x)$ unconditionally satisfies $k \le B$, bit-length $B' = B + 1 - k$, and $3 T(x) + 1 \ge 4\cdot 2^{B'}$, placing $T(x)$ into the high branch with `kappa_{B'+1}(T(x)) == 1`.
- **Verification across `55,000` `3x+1` odd ints (`50,000` `[1, 100001]` + `5,000` 64-bit):**
  `high_branch=31,463 (fail=0)`, `low_branch=23,537 (next-high fail=0)`, and $\max(C_x(t), C_{T(x)}(t)) \ge t^{\min(B(x), B(T(x))) + 1}$ at both $t = \phi$ and $t = 1.9$ (`fail = 0`).
- **Sibling Contrast (`10,000` odd ints each):** `3x-1` fails `1` low-branch case (fixed point `x=1`: `3*1 - 1 = 2 < 4*1`), and `3x+5` fails `1` high-branch equality (`x=1`: `3*1 + 5 = 8` gives carry coefficient `2 != 1`).
- **Weighted Carry-Average Law at $\tau_*$:** Across all `9` nontrivial (`b > a`) real `3x+c` cycles (bracketing $\tau_* \in (1, 2)$ for $D > 0$ and $\tau_* > 2$ for $3x-1$ with $D < 0$), $\sum_{i=0}^{a-1} \mu_i C_{x_i}(\tau_*) = c / (2 - \tau_*)$ holds to `max_rel_err = 1.79e-14`. Because real-root positivity bounds only $\min B_i \le \log_2(a / \Lambda) + O(1)$, this recovers `Wall W3` without breaking it.

---

## 5. Pure Lean 4 Verification ([`EisensteinCarry.lean`](lean/CollatzCore/CollatzCore/EisensteinCarry.lean))

Compiled directly via `lean topology-lab/lean/CollatzCore/CollatzCore/EisensteinCarry.lean` (`exit 0`, zero `Mathlib`, zero `sorryAx`, zero `Classical.choice`):
- **Depend strictly on `[]` or `[propext]`:** `Eis.eis_omega_sq`, `Eis.eis_zeta6_sq`, `Eis.eis_zeta6_six`, `Eis.eis_pi7_norm`.
- **Depend strictly on `[propext, Quot.sound]`:** `Eis.eis_norm_mul`, `Eis.eis_omega_eq_zeta6_of_mod6`, `Eis.eis_cycle_telescope`, `Eis.eis_six_period_div7`, `carryAt_eq_div`, `msb_carry_high_branch`, `msb_carry_low_branch_next`.
