# Adelic Product Duality, Exact Beast A↔B Flight Horizon, Syracuse Word-Entropy Phase Transition, & Higher-Moment Collision Diagnostics

> **Script:** [`adelic_entropy_lab.py`](adelic_entropy_lab.py) — runtime `0.624s`, all assertions passed (`exit 0`).  
> **Scope:** Pushing **Beast B** (global divergence) and **Beast A** ($L \to \infty$ cycles) simultaneously via the exact first-crossing bridge, 3-place adelic product duality, the Syracuse word-entropy phase transition $h(K)$ / $h(\rho)$ plus $\{1,2,3\}$-DP witnesses, and $E_2$ / $L^4$ collision diagnostics.

---

## 1. Exact Beast A $\leftrightarrow$ Beast B Bridge: First Sub-Critical Crossing & Minimum Flight Horizon (Exp 1)

For any odd integer $x_0 \ge 3$, let $\sigma_{\text{coeff}}(x_0)$ be the **first** accelerated step $t \ge 1$ where $2^t > 3^{a_t}$ (with $a_t = \sum_{j=0}^{t-1} p_j$). Every prior prefix $(p_0,\dots,p_{j-1})$ ($1 \le j < t$) is strictly super-critical ($3^{a_j} > 2^j$), yielding two exact deterministic identities:

1. **First-Crossing Inequality (`t = sigma_coeff(x0)`):**
   $$x_t - x_0 = \frac{(3^{a_t} - 2^t) x_0 + N_t}{2^t}, \qquad S_t(\vec{p}) := \frac{N_t}{3^{a_t}} = \sum_{j=0}^{t-1} \frac{p_j\, 2^j}{3^{a_j+1}} \le \frac{a_t}{3}$$
   (with equality $S_t = a_t / 3$ **only** when $a_t = 1$, i.e. $x_0 \equiv 1 \pmod 4$, and strict inequality $S_t < a_t / 3$ for all $a_t \ge 2$). Consequently, $x_t < x_0$ holds if and only if $x_0 > q_t^{\text{cyc}}(\vec{p}) := \frac{S_t(\vec{p})}{2^t / 3^{a_t} - 1}$, and any counterexample to $\sigma(x_0) = \sigma_{\text{coeff}}(x_0)$ must obey:
   $$0 < \frac{t}{a_t} - \log_2 3 < \frac{1}{3\ln(2)\,x_0}.$$

### Verified Crossing & Sweep Results

Reference seeds checked to exact `Fraction` identity ($x_t - x_0 = ((3^{a_t} - 2^t)x_0 + N_t)/2^t$):

| $x_0$ | $\sigma(x_0)$ | $\sigma_{\text{coeff}}(x_0)$ | $a_t$ | $S_t = N_t/3^{a_t}$ | $S_t / (a_t/3)$ | $q_t^{\text{cyc}}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `3` | `4` | `4` | `2` | `0.55555556` | `0.833333` | `0.714286` |
| `27` | `59` | `59` | `37` | `2.44497267` | `0.198241` | `8.725308` |
| `703` | `81` | `81` | `51` | `2.02627368` | `0.119193` | `16.520335` |
| `35655` | `135` | `135` | `85` | `3.57199823` | `0.126071` | `16.795938` |
| `77031` | `89` | `89` | `56` | `3.82487576` | `0.204904` | `20.933797` |
| `837799` | `105` | `105` | `66` | `2.16303298` | `0.098320` | `6.918533` |

- **Odd sweep `3 <= x0 <= 200001` (`100,000` integers):** `sigma == sigma_coeff` mismatches = **`0`**, `max(S_t / (a_t/3)) = 1.000000` (and for $a_t \ge 2$, strict `max = 0.851852` at `x0 = 11`), `max(q_t^cyc / x0) = 0.713371` (at `x0 = 47`).
- **All `2,114` cylinders of $\mathcal{S}_{16}$:** `max(S_16 / (a_16/3)) = 0.737765 < 1.0`.

### Unconditional Deterministic Minimum Divergent Flight Horizon $H_{\min}^{\text{div}}$

Because any divergent orbit with minimum $x_0 \ge x_{\min}$ that ever enters $2^t > 3^{a_t}$ without dropping below $x_0$ must violate $x_0 > q_t^{\text{cyc}}$, semiconvergent-exact continued-fraction analysis locks the **minimum uninterrupted super-critical flight horizon**:

| Verification $x_{\min} >$ | $a_{\min}$ | $H_{\min}$ (accel) | Total standard steps ($a_{\min} + H_{\min}$) | $\log_2(\text{Haar}(\mathcal{S}_{H_{\min}}))$ | Convergent / Semiconvergent Source |
| :--- | ---: | ---: | ---: | ---: | :--- |
| `2^60` | `397,573,379` | `630,138,897` | `1,027,712,276` | `-3.153e+07` | `convergent m=19` |
| `2^68` | `72,057,431,991` | `114,208,327,604` | `186,265,759,595` | `-5.715e+09` | `semiconvergent m=21->23 (t=1/2)` |
| `2^71` | `72,057,431,991` | `114,208,327,604` | `186,265,759,595` | `-5.715e+09` | `semiconvergent m=21->23 (t=1/2)` |
| `2^80` | `2,396,860,564,955` | `3,798,934,114,911` | `6,195,794,679,866` | `-1.901e+11` | `semiconvergent m=23->25 (t=3/7)` |

*(Any divergent orbit must sustain a super-critical 2-adic path inside a Ballot Cantor set of Haar measure $< 2^{-5.715 \times 10^9}$ before its first sub-critical crossing can fail to contract.)*

---

## 2. Exact 3-Place Adelic Product Identity & $\mathbb{Z}_2 \times \mathbb{R}$ Decoupling on $\mathcal{S}_{16}$ (Exp 2)

Writing $x_H = \frac{3^{a_H} x_0 + N_H}{2^H}$, for every positive odd integer $x_0$ and every step $1 \le H \le \sigma(x_0)$, $3 \nmid x_H$ holds identically, giving $v_3(S_H + x_0) = -a_H$ and the exact **3-place adelic product law**:

$$(S_H + x_0) \cdot |S_H + x_0|_2 \cdot |S_H + x_0|_3 = \mathrm{odd}_2(x_H),$$

verified to `MaxAbsErr = 0.00e+00` and `All v3=-a_H? = True` across every step of five reference climbers:

| $x_0$ | Steps ($\sigma$) | `MaxAbsErr` | `All v3=-a_H?` | Min $\|S_H + x_0\|_3^{-1}$ | Max $\|S_H + x_0\|_3^{-1}$ |
| ---: | ---: | ---: | :---: | ---: | ---: |
| `27` | `59` | `0.00e+00` | `True` | `3.000e+00` | `4.503e+17` |
| `703` | `81` | `0.00e+00` | `True` | `3.000e+00` | `2.154e+24` |
| `35655` | `135` | `0.00e+00` | `True` | `3.000e+00` | `3.592e+40` |
| `77031` | `89` | `0.00e+00` | `True` | `3.000e+00` | `5.233e+26` |
| `837799` | `105` | `0.00e+00` | `True` | `3.000e+00` | `3.090e+31` |

### Bernstein–Lagarias $\mathbb{Z}_2 \times \mathbb{R}$ Decoupling Across $\mathcal{S}_{16}$ (`2,114` cylinders)

Across all `2,114` surviving cylinders of $\mathcal{S}_{16}$ (`u_2 = r_2(p) / 2^16`, `min Phi_R = 1.000000`, `max Phi_R = 4.293546`), the 2-adic Bernstein–Lagarias coordinate `u_2` decouples almost cleanly from both $S_{16}$ and $\log_{10}\Phi_{\mathbb{R}}$:

- `Pearson corr(u_2, S_16) = -0.016185`
- `Pearson corr(u_2, log10 Phi_R) = -0.013102`

| `u_2` Quartile | Count | Mean $S_{16}$ | Mean $\log_{10}(\Phi_{\mathbb{R}})$ | Max $\Phi_{\mathbb{R}}$ |
| :--- | ---: | ---: | ---: | ---: |
| `[0.00, 0.25)` | `528` | `1.550555` | `0.294463` | `3.9266` |
| `[0.25, 0.50)` | `530` | `1.550190` | `0.292817` | `4.2935` |
| `[0.50, 0.75)` | `527` | `1.543432` | `0.293080` | `3.9452` |
| `[0.75, 1.00)` | `529` | `1.543494` | `0.291544` | `4.0584` |

**Why Beast B blocks 2-adic/real separation alone:** Because every cylinder $\mathcal{C} \in \mathcal{S}_H$ carries its `u_2` anchor almost independently of its real potential $\Phi_{\mathbb{R}} \in [1, 4.3)$, the global invariant Cantor core $\mathcal{S}_\infty$ mixes $\mathbb{Z}_2$ and $\mathbb{R}$ without creating real-axis gaps—until finite-integer truncation ($x_0 \in \mathbb{N}^+$) binds $v_2(S_H + x_0) \ge H$ to $x_H$.

---

## 3. Syracuse Word-Entropy Phase Transition $h(K)$, Excess-Drop $h(\rho)$, & $\{1,2,3\}$-DP Witnesses (Exp 3)

For any large cycle of odd length $a$ and halvings $b = \sum_{m=0}^{a-1} v_m \approx a \log_2 3$, capping Syracuse halving blocks at $v_m \in \{1, \dots, K\}$ restricts candidate words to exponential growth $2^{h(K) a}$, where $h(K)$ solves the Legendre saddle point at mean $\bar{v} = \log_2 3 = 1.58496250$:

| Cap $K$ | Saddle $\lambda^*$ | $h(K)$ (bits/odd step) | Deficit $\Delta(K) = h(K) - \log_2 3$ | Candidate Words / Modulus Scale |
| ---: | ---: | ---: | ---: | :--- |
| `2` | `-0.343179` | `0.97907003` | `-0.60589247` | `2^(-0.605892*a)` |
| `3` | `0.667841` | `1.39206972` | `-0.19289278` | `2^(-0.192893*a)` |
| `4` | `0.882540` | `1.47225700` | `-0.11270550` | `2^(-0.112705*a)` |
| `5` | `0.952521` | `1.49461826` | `-0.09034424` | `2^(-0.090344*a)` |
| `6` | `0.978861` | `1.50179577` | `-0.08316673` | `2^(-0.083167*a)` |
| `8` | `0.993734` | `1.50514112` | `-0.07982138` | `2^(-0.079821*a)` |
| `12` | `0.996686` | `1.50563467` | `-0.07932783` | `2^(-0.079328*a)` |
| `inf` | `0.996768` | `1.50564389` | `-0.07931861` | `2^(-0.079319*a)` |

### Exact Excess-Drop Parameterization $h(\rho)$

Decomposing $v_m \ge 3$ steps via total excess drop $\rho := \frac{1}{a}\sum_{v_m \ge 3} (v_m - 2) \in [0, \log_2 3 - 1]$ uniquely locks $p_1 = (2 - \log_2 3) + \rho$ and $p_2 + q = (\log_2 3 - 1) - \rho$ ($q := \sum_{v \ge 3} p_v$). Maximizing over $(q, p_{\ge 3})$ achieves its unique peak at $\rho^* = 0.215892$ (`p_1 = 0.63093`, `p_2 = 0.23286`, `q = 0.13621`), where $h(\rho^*) = 1.50564389 = h(\infty)$ (`deficit = -0.07931861` bits/step $\approx 2^{-0.0793 a}$).

### Exact $\{1,2,3\}$-Restricted DP Generating Polynomial $f^{\{1,2,3\}}_{a,D}(z)$

Cross-checked `EXACT` against all $3^a$ words up to `a = 8`, evaluating $Z_{\{1,2,3\}}(a, b; |D|)$ across the canonical test set:

| `(a, b, |D|)` | `DP vs 3^a` | Total $0 \bmod |D|$ | $Z_{\{1,2,3\}}$ | $r^*_{1,2,3}$ | `Markov_123` | `3^a / |D|` |
| :---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `(3, 5, 5)` | `EXACT` | `3` | `0` | `1.00000` | `0.000000` | `5.40000` |
| `(5, 8, 13)` | `EXACT` | `12` | `0` | `1.00000` | `0.000000` | `18.69231` |
| `(7, 11, 139)` | `EXACT` | `15` | `0` | `0.73290` | `8.688612` | `15.73381` |
| `(8, 13, 1631)` | `EXACT` | `6` | `0` | `1.00000` | `0.000000` | `4.02269` |
| `(10, 16, 6487)` | `DP_ONLY` | `6` | `0` | `1.00000` | `0.000000` | `9.10267` |
| `(12, 19, 7153)` | `DP_ONLY` | `81` | `0` | `1.00000` | `0.000000` | `74.29624` |

**Sharp transition:** Increasing the alphabet from `{1,2}` to `{1,2,3}` multiplies candidate density by $2^{0.4130 a}$ and populates nonzero total zero-hits mod $|D|$ (`Total0 = 3..81`), yet `Z_{1,2,3} == 0` identically on all 6 pairs and `Markov_123 = 0.000000` on 5 of 6 pairs!

---

## 4. Additive Energy $E_2$, Collision Factor $\kappa_2$, & $L^4$ Character Moments (Exp 4)

### Part A: Residue Histogram Energy $E_2 = \sum c_r^2$ & Excess Collision Factor $\kappa_2 = \frac{E_2 - N}{N^2/|D|}$

| `(a, b, |D|)` | Ensemble | $N_{\text{words}}$ | $Z = c_0$ | $\max c_r$ | $E_2$ | $\kappa_2$ | `occ/|D|` | Poisson `1 - e^{-N/|D|}` |
| :---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `(5, 8, 13)` | `Unrest` | `56` | `0` | `7` | `286` | `0.9534` | `0.92308` | `0.98654` |
| `(5, 8, 13)` | `{1,2}` | `10` | `0` | `2` | `12` | `0.2600` | `0.69231` | `0.53663` |
| `(7, 11, 139)` | `Unrest` | `330` | `11` | `11` | `1070` | `0.9445` | `0.93525` | `0.90690` |
| `(7, 11, 139)` | `{1,2}` | `35` | `0` | `2` | `37` | `0.2269` | `0.24460` | `0.22260` |
| `(8, 13, 1631)` | `Unrest` | `1287` | `0` | `4` | `2125` | `0.8252` | `0.56775` | `0.54574` |
| `(8, 13, 1631)` | `{1,2}` | `56` | `0` | `1` | `56` | `0.0000` | `0.03433` | `0.03375` |
| `(10, 16, 6487)` | `Unrest` | `8008` | `0` | `7` | `18018` | `1.0126` | `0.70433` | `0.70901` |
| `(10, 16, 6487)` | `{1,2}` | `210` | `0` | `2` | `220` | `1.4710` | `0.03160` | `0.03185` |
| `(11, 18, 84997)` | `Unrest` | `31824` | `0` | `4` | `41112` | `0.7795` | `0.32403` | `0.31231` |
| `(11, 18, 84997)` | `{1,2}` | `330` | `0` | `1` | `330` | `0.0000` | `0.00388` | `0.00387` |

### Part B: Exact Parseval Check & $L^4$ Character Kurtosis ($2^{1/4} \approx 1.18921$ for Circular Gaussian)

| `(a, b, |D|)` | Ensemble | `ParsevalErr` | `L2_rms` | `L4_mom` | `L4 / L2` |
| :---: | :---: | ---: | ---: | ---: | ---: |
| `(5, 8, 13)` | `Unrest` | `1.223e-16` | `6.96419` | `8.15087` | `1.17040` |
| `(5, 8, 13)` | `{1,2}` | `0.000e+00` | `2.16025` | `2.54573` | `1.17844` |
| `(7, 11, 139)` | `Unrest` | `1.957e-16` | `16.98891` | `22.09394` | `1.30049` |
| `(7, 11, 139)` | `{1,2}` | `0.000e+00` | `5.32835` | `6.67010` | `1.25181` |
| `(8, 13, 1631)` | `Unrest` | `5.374e-16` | `33.31856` | `56.71765` | `1.70228` |
| `(8, 13, 1631)` | `{1,2}` | `1.275e-15` | `7.35598` | `9.60509` | `1.30575` |

**Diagnosis beyond $L^2$:** On unrestricted words, additive energy stays pseudo-random (`kappa_2 ~ 0.78 - 1.01`, `occ/|D|` closely matching Poisson) while composite moduli such as `1631 = 7 * 233` exhibit strong subgroup character spikes (`L4/L2 = 1.70228` vs. Gaussian `1.18921`). Meanwhile on `{1,2}`, both `(8, 13, 1631)` and `(11, 18, 84997)` have $\kappa_2 = 0.0000$ (`max c_r = 1`, zero residue collisions anywhere in $\mathbb{Z}/|D|\mathbb{Z}$).
