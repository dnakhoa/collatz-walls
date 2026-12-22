# Stage 207 — Boolean Fourier / Walsh–Hadamard Analysis on the Hypercube $\{0, 1\}^m$: Exact Light-Cone Junta Cutoff (Theorem BF-1), Noise Sensitivity of Completely Invariant Basins, & Friedgut/KKL Barrier Audit

**Verification script:** [`boolean_fourier_lab.py`](boolean_fourier_lab.py) (`2.003s`, `exit 0`, zero discrepancies; `max_parseval_err = 0.00e+00`, `max_inf_err = 0.00e+00`)

> **Executive Verdict:**  
> Stage 207 puts Collatz stopping-time slices and invariant sibling basins under an exact Fast Walsh–Hadamard Transform (`fwht`) on the $m$-bit hypercube $\{0, 1\}^m$ ($x(z) = 2^{m+1} + 2z + 1$):  
> 1. **Exact Light-Cone Junta Cutoff (Theorem BF-1):** On `{0, 1}^{13}` (`[16385, 32767]`), first-dip survival $f_t(z) = \mathbf{1}_{\{j^*(x(z)) > t\}}$ has **identically zero** MSB/high-bit influence ($\operatorname{Inf}_i = 0$ for all $i \ge \lfloor t \log_2 3 \rfloor$) and zero high-bit Fourier mass through $t = 8$ (`0` violations), then flips cleanly at $t = 9$ ($K(9) = 14 > 12$: $\operatorname{Inf}_{12}$ jumps `0.0000 -> 0.0200`) and dissolves into full-degree hypercube noise by $t = 32$ ($\bar{d}/m = 0.4849$, $\operatorname{Inf}_{12} = \operatorname{Inf}_0 = 0.0125$).  
> 2. **Noise-Sensitivity Dual of Wall W5 (Completely Invariant Sibling Basins):** Across $m \in \{10, 11, 12, 13\}$, completely invariant basins of `3x-1` (`basin=1`), `3x+5` (`basin=1`), and divergent escape of `5x+1` saturate at linear average Fourier degree $\bar{d}/m \approx 0.47\text{–}0.51$, flat bit influence from LSB to MSB ($\operatorname{Inf}_{\text{msb}} \approx \operatorname{Inf}_0 \approx 2\mu(1-\mu)$), and decaying low-degree Fourier weight ($W^{\le 2}/\operatorname{Var} \to 0.0068\text{–}0.0267$).  
> 3. **Wild Axiom BF-1 Verdict:** Positing $\bar{d}(\mathbf{1}_B \restriction \{0,1\}^m) = o(m)$ (sub-linear Boolean influence / junta approximability) cleanly passes the sibling gate (`3x-1`, `3x+5`, and `5x+1` violate it maximally), while establishing why Friedgut/KKL low-degree junta reductions cannot attack `3x+1` until global high-bit carry scrambling across $t > \frac{m}{\log_2 3}$ is controlled.

---

## 1. Exact Normalization on $\{0, 1\}^m$ & Theorem BF-1 Light-Cone Phase Transition (Experiment 1)

Representing odd integers in $[2^{m+1}+1, 2^{m+2}-1]$ as $x(z) = 2^{m+1} + 2z + 1$ ($z \in \{0, 1\}^m$) with normalized Walsh–Hadamard transform $\hat{f}(S) = 2^{-m}\sum_z f(z)(-1)^{\langle S, z \rangle}$ for $\{0, 1\}$-valued $f$:
$$\operatorname{Var}(f) = \mu(1-\mu) = \sum_{S \ne \emptyset}\hat{f}(S)^2, \qquad \operatorname{Inf}_i(f) = 4 \sum_{S \ni i}\hat{f}(S)^2, \qquad \bar{d}(f) = \frac{I[f]}{4\,\operatorname{Var}(f)}.$$
(Uniform random Bernoulli truth tables satisfy $\operatorname{Inf}_i \approx 2\mu(1-\mu)$ and $\bar{d}/m \approx 0.5000$.)

On $\{0, 1\}^{13}$ (`8,192` odd integers in `[16385, 32767]`):
- **Parseval & Fourier-Influence Identities:** `max_parseval_err = 0.00e+00`, `max_inf_err = 0.00e+00` across all `14` horizons.
- **Theorem BF-1:** Because $x(z) \ge 16385 > U_j(\mathbf{v})$ for all tight ballot words of length $j \le 8$, $f_t(z)$ depends strictly on $x(z) \pmod{2^{K(t)+1}}$ with $K(t) = \lfloor t \log_2 3 \rfloor \le 12 < 13$, forcing $\operatorname{Inf}_i(f_t) = 0$ and $\hat{f}_t(S) = 0$ for all $i \ge K(t)$ and $\max(S) \ge K(t)$ (**`0` violations** across $t = 1..8$). Also note $\operatorname{Inf}_0(f_t) = 2\mu_t$ identically because every surviving word starts with $z_0 = 1$ ($v_0 = 1$).

### Light-Cone Phase Transition on $\{0, 1\}^{13}$ (`m = 13`)

| Horizon $t$ | $K(t) = \lfloor t \log_2 3 \rfloor$ | Density $\mu_t$ | $\operatorname{Inf}_0$ (`LSB`) | $\operatorname{Inf}_{12}$ (`MSB`) | Total Influence $I[f_t]$ | Normalized Degree $\bar{d}_t / m$ | $W^{\le 2} / \operatorname{Var}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1` | `1` | `0.5000` | `1.0000` | **`0.0000`** | `1.000` | `0.0769` | `1.0000` |
| `4` | `6` | `0.2031` | `0.4062` | **`0.0000`** | `1.250` | `0.1485` | `0.7315` |
| `8` | `12` | `0.0896` | `0.1792` | **`0.0000`** | `1.177` | `0.2774` | `0.3772` |
| `9` | **`14 > 12`** | `0.0796` | `0.1592` | **`0.0200`** | `1.140` | `0.2993` | `0.3414` |
| `12` | `19` | `0.0520` | `0.1040` | `0.0386` | `0.936` | `0.3650` | `0.2317` |
| `16` | `25` | `0.0312` | `0.0625` | `0.0361` | `0.649` | `0.4125` | `0.1516` |
| `32` | `50` | `0.0062` | `0.0125` | `0.0125` | `0.156` | **`0.4849`** | `0.0352` |

---

## 2. Walsh–Hadamard Scaling of Invariant Basins (`3x-1`, `3x+5`) & Escape (`5x+1`) Across $m \in \{10..13\}$ (Experiment 2)

Every orbit of `3x-1` and `3x+5` up to `32,767` resolved cleanly into exact finite cycle basins (`0` unresolved orbits). Summary at $m = 10$ vs $m = 13$:

| Function ($m=10 \to m=13$) | $\mu$ (`m=13`) | $I[f]$ (`m=10 -> 13`) | $\bar{d}/m$ (`m=10 -> 13`) | $\operatorname{Inf}_0$ (`m=13`) | $\operatorname{Inf}_{\text{msb}}$ (`m=13`) | $W^{\le 2}/\operatorname{Var}$ (`m=10 -> 13`) | $\operatorname{Stab}_{0.5}^{\text{ex}}/\operatorname{Var}$ (`m=13`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `3x-1 basin=1` | `0.3351` | `4.19 -> 5.48` | `0.4768 -> 0.4733` | `0.356` | `0.447` | `0.0770 -> 0.0267` | `0.0332` |
| `3x+5 basin=1` | `0.1418` | `2.40 -> 3.24` | `0.5142 -> 0.5124` | `0.248` | `0.251` | `0.0459 -> 0.0068` | `0.0210` |
| `5x+1 esc250` | `0.9790` | `1.11 -> 0.53` | `0.5090 -> 0.4925` | `0.041` | `0.039` | `0.0641 -> 0.0200` | `0.0279` |
| `3x+1 j*>m` | `0.0448` | `0.93 -> 0.86` | `0.3967 -> 0.3846` | `0.090` | `0.039` | `0.2854 -> 0.2010` | `0.1018` |
| `Random (p=0.35)` | `0.3564` | `4.49 -> 5.99` | `0.5041 -> 0.5022` | `0.453` | `0.460` | `0.0422 -> 0.0092` | `0.0225` |

(`Random` analytical baselines at $m = 13$: $W^{\le 2}/\operatorname{Var} = 0.0111$, $\operatorname{Stab}_{0.5}^{\text{ex}}/\operatorname{Var} = 0.75^{13} = 0.0238$.)

---

## 3. Wild Axiom BF-1 Verdict & Honest Wall Audit (Experiment 3)

**Wild Axiom BF-1 (Sub-Linear Fourier Degree of Completely Invariant Sets — Hypothesis):**
> Any completely invariant set $B \subset \mathbb{O}_{>0}$ of `3x+1` satisfies $\bar{d}(\mathbf{1}_B \restriction \{0, 1\}^m) = o(m)$ on dyadic shells, forcing $B \in \{\emptyset, \mathbb{O}_{>0}\}$.

- **Sibling Gate:** **Passes cleanly** — `3x-1 basin=1`, `3x+5 basin=1`, and `5x+1 esc250` all exhibit maximal linear Fourier degree $\bar{d}/m \in [0.473, 0.515]$, flat bit influences $\operatorname{Inf}_{\text{msb}} \approx \operatorname{Inf}_0 \approx 2\mu(1-\mu)$, and exponentially decaying low-degree Fourier energy $W^{\le 2}/\operatorname{Var} \to 0$.
- **Wall Audit (Fourier Dual of Wall W5):** Proving BF-1 directly for `3x+1` faces the exact **Noise-Sensitivity Dual of Wall W5**: once orbits evolve past the carry light cone $t > \frac{m}{\log_2 3}$, non-trivial completely invariant sets look spectrally indistinguishable from random high-degree parity functions on $\{0, 1\}^m$, putting Friedgut/KKL junta theorems and low-degree Boolean tests out of reach without a new global obstruction.
