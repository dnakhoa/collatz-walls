# Stage 205 — Swing C: Global Dual-Base $(2, 3)$ Carry Conservation, 2-Adic Capacitor Potential $\Phi_\alpha(x)$, & Non-Finite-Modulus Lyapunov Showdown

**Verification script:** [`dual_base_potential_lab.py`](dual_base_potential_lab.py) (`0.416s`, `exit 0`, zero discrepancies)

> **Executive Verdict:**  
> Swing C establishes two sharp positive theorems and kills one tempting global axiom honestly:  
> 1. **2-Adic Capacitor Potential $\Phi_\alpha(x) = \log_2(x + 1) + \alpha \cdot v_2(x + 1)$ ($\alpha = 0.60 > \log_2(3/2)$):** Turns *every* climbing step ($x \equiv 3 \pmod 4$) into an **exact constant pointwise contraction** $\Delta \Phi_\alpha = \log_2(3/2) - \alpha \approx -0.01504 < 0$ (**Theorem C1**, `0/25,000` violations), boosts 1-step strict decrease from `50.00%` ($\log_2 x$) to **`85.69%`** (exact match to theory `0.8569`), and obeys **Theorem C2** (`0/7,156` 2-step violations): $\Phi_\alpha(x)$ can **never** increase on two consecutive Syracuse steps anywhere on $\mathbb{O}_{\ge 3}$ (`max_up_streak = 1` across `27, 703, 9663, 77031`).  
> 2. **Global Base-3 Conservation & Zero-`2`-Injection Asymmetry:** Derives and verifies the exact Syracuse carry conservation identity $2^k s_3(S(x)) - s_3(x) = 1 + 2\sum_{j=0}^{k-1} 2^{k-1-j} c_3(2^j S(x))$ (`20,000` odd ints, `0` errors) and shows that `3x+1` injects **zero** base-3 `2`-digits (`0.00%` vs `50.01%` for `3x-1`, `66.67%` for `3x+5`, `41.69%` for `5x+1`).  
> 3. **Honest Kill of Wild Axiom DB-1:** None of the global all-bit fuel ($F(x) = H(x) - r_1(x)$) or base-3 excess ($s_3(x) - \log_3 x$) additions outperform $\Phi_{0.60}$ (`46.66%–64.33%` contraction vs `85.69%`, `max_up_streak = 3..10`), because upper-bit carries inject new fuel faster than single shifts consume it. Any purely state-based potential $E(x)$ still encounters isolated $v_2$-recharge spikes (`+4.38` for $\Phi_{0.60}$) and exact zero-sum cycles on `3x-1` (`+0.00e+00`) and `3x+5` (Walls W4/W5).

---

## 1. 2-Adic Capacitor Potential $\Phi_\alpha(x)$: Theorems C1 & C2 (Experiment 1)

Define on odd $x \ge 3$ and $\alpha > \log_2(3/2) \approx 0.5849625$:
$$\Phi_\alpha(x) = \log_2(x + 1) + \alpha \cdot v_2(x + 1).$$

- **Theorem C1 (Pointwise Climbing Contraction):** Whenever $x \equiv 3 \pmod 4$, $v_2(x + 1) = L \ge 2$ implies $S(x) + 1 = \frac{3}{2}(x + 1)$ and $v_2(S(x) + 1) = L - 1$, so:
  $$\Delta \Phi_\alpha(x) = \log_2(3/2) - \alpha < 0 \quad \text{identically for every } x \equiv 3 \pmod 4.$$
  Verified across `25,000` climbing steps in `[3, 100001]` at $\alpha = 0.60$: `max |dPhi - (log2(3/2) - 0.60)| = 3.77e-15`, **`0` violations**.
- **Theorem C2 (No Two Consecutive Non-Decreases):** For every odd $x \ge 3$, if $\Delta \Phi_\alpha(x) \ge 0$, then $x \equiv 1 \pmod 4$ and $v_2(S(x) + 1) \ge 2$ (because at $k = v_2(3x+1) \ge 2$ and $v_2(S(x)+1) = 1$, $S(x) + 1 \le \frac{3x + 5}{4} < x + 1$, giving $\Delta \Phi_\alpha < 0$). Hence $S(x) \equiv 3 \pmod 4$, forcing $\Delta \Phi_\alpha(S(x)) = \log_2(3/2) - \alpha < 0$ at the very next step! Verified across all `7,156` non-decreasing steps in `[3, 100001]`: **`0` 2-step violations**.
- **Exact Contraction Probability ($\alpha = 0.60$):**
  $$p_{\text{dec}}(0.60) = \frac{1}{2} + \frac{1}{2} \sum_{k=2}^{40} 2^{-(k-1)}\left(1 - 2^{-\max(0,\lfloor 1 + (k - \log_2 3)/\alpha \rfloor)}\right) = 0.8569,$$
  matching empirical `0.8569` across `50,000` odd integers (`log2(x)` baseline: `0.5000`).
- **Sibling Separation:**
  - `3x-1` (`\Phi^{(-1)}(x) = \log_2|x-1| + \alpha v_2(x-1)`): net cycle change on `{5, 7}` and `{17..91}` equals `+0.00e+00`, balanced entirely on $k = 2$ capacitor-recharge exits.
  - `5x+1` (`[3, 20001]`): mean drift is `+0.3224` ($\approx \log_2 5 - 2 = +0.3219 > 0$) and climbing contraction fails `201/5000` times at $x \equiv 3 \pmod 8$ recharges.

---

## 2. Exact Base-3 Carry Conservation & `#_2` Injection Asymmetry (Experiment 2)

For integer $n \ge 1$, let $s_3(n)$ be the base-3 digit sum, $\#_2(n)$ the count of digit `2` in base 3, and $c_3(m) = \operatorname{carries}_3(m + m)$ the count of carries when doubling $m$ in base 3. Verified across all `20,000` odd integers $x \in [1, 39999]$ with **`0` errors**:

1. `s_3(3x + 1) = s_3(x) + 1` (appends `1` with zero carries).
2. `s_3(3x - 1) = s_3(x) + 2 v_3(x) + 1` (borrows 1 across $v_3(x) + 1$ trailing positions).
3. `s_3(2m) = 2 s_3(m) - 2 c_3(m)` (each base-3 carry exchanges $3$ for $1$, saving $-2$).
4. **Exact Syracuse Base-3 Carry Conservation Identity:** With $3x + 1 = 2^k S(x)$,
   $$2^k s_3(S(x)) - s_3(x) = 1 + 2 \sum_{j=0}^{k-1} 2^{k-1-j} c_3\bigl(2^j S(x)\bigr).$$
5. **Exact Cycle Carry-Budget Equation:** Verified (`0` errors) on `3x+1 {1}` (`3 == 3`) and all three `3x-1` cycles `{1}` (`1 == 1`), `{5, 7}` (`12 == 12`), and `{17..91}` (`109 == 109`):
   $$\sum_{t=0}^{r-1} (2^{k_t} - 1) s_3(x_{t+1}) = r + 2 \sum_{t=0}^{r-1} \sum_{j=0}^{k_t - 1} 2^{k_t - 1 - j} c_3\bigl(2^j x_{t+1}\bigr).$$

### Base-3 `2`-Digit Injection Asymmetry & Carry Density (`[1, 19999]`, $\gcd(x, q) = 1$)

| Sibling | Coprime $x$ Count | Injects `#_2 > 0` | Mean $\Delta \#_2$ | Doubling Carry Density $\rho_{C_3}$ |
| :--- | :---: | :---: | :---: | :--- |
| `3x+1` | `6,667` | **`0.00%`** | **`+0.0000`** | `0.5631` (`x0=27`), `0.5466` (`x0=77031`) |
| `3x-1` | `6,667` | `50.01%` | `+0.5001` | `0.4444` (`cyc-17`) |
| `3x+5` | `6,667` | `66.67%` | `+1.0010` | `0.2727` (`cyc-19`, tiny 3-step sample) |
| `5x+1` | `8,000` | `41.69%` | `+0.2201` | — (`iid = 0.5000` per ternary digit) |

---

## 3. Global (All-Bits) Lyapunov Showdown & Honest Kill of Wild Axiom DB-1 (Experiment 3)

Testing non-finite-modulus candidates across all `20,000` odd integers `[3, 40001]` and the 4 long `3x+1` climbs (`27, 703, 9663, 77031`):

| Potential $E(x)$ | 1-Step Dec (`[3, 40001]`) | Mean $\Delta E$ | Max Up Streak (`climbs`) | Max Single Jump | Max Cycle Up (`3x-1 / 3x+5 / 5x+1`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `log2(x)` (baseline) | `0.5000` | `-0.4149` | `8` | `+0.65` | `+0.49 / +0.71 / +1.34` |
| **`Phi_0.60`** | **`0.8569`** | `-0.4149` | **`1`** (`Thm C2`) | `+4.38` | `+0.02 / +0.03 / +1.90` |
| `Fuel_0.15` ($+0.15 F(x)$) | `0.4666` | `-0.4256` | `10` | `+1.48` | `+0.72 / +1.13 / +1.45` |
| `Fuel_0.30` ($+0.30 F(x)$) | `0.6034` | `-0.4372` | `4` | `+3.18` | `+1.02 / +1.58 / +1.60` |
| `Fuel_0.60` ($+0.60 F(x)$) | `0.6433` | `-0.4604` | `3` | `+6.78` | `+1.62 / +2.48 / +1.90` |
| `Dual_-0.20` ($\Phi_{0.60} - 0.20\Delta s_3$) | `0.6402` | `-0.5465` | `4` | `+4.53` | `+0.05 / +0.26 / +2.07` |
| `Dual_+0.20` ($\Phi_{0.60} + 0.20\Delta s_3$) | `0.5432` | `-0.2833` | `5` | `+4.44` | `+0.08 / +0.30 / +1.74` |

**Honest Audit & Kill Switch:** **Wild Axiom DB-1 is killed.** Adding global 1-run fuel $F(x) = H(x) - r_1(x)$ or base-3 digit excess $\Delta s_3(x) = s_3(x) - \log_3 x$ severely *degrades* 1-step contraction (`85.69% -> 46.66%–64.33%`) and destroys `max_up_streak = 1` (`1 -> 3..10`), because $3x + 1$ upper-bit carries synthesize new multi-bit runs and ternary digits faster than single shifts burn them. $\Phi_\alpha$ itself remains the cleanest state-level Lyapunov proxy (`85.69%` contraction, strict Theorem C1 + Theorem C2), but its sparse $v_2$-recharge spikes (`+4.38`) still prevent a pointwise global termination proof without solving the multi-step mixing / Diophantine barrier (Walls W4/W5).
