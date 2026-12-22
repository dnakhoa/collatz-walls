# Siegel's $(2,3)$-Adic Numen $\chi_3$, Joint Fourier Spectrum, Time-Reversal Duality, & Self-Certified Krasikov–Lagarias Exponents

> **Script:** [`siegel_numen_lab.py`](siegel_numen_lab.py) — runtime `2.246s`, all assertions passed (`exit 0`).  
> **Literature Scope:** Tests recent non-Archimedean spectral work—Maxwell Charles Siegel's $(p,q)$-adic Numen framework (`arXiv:2412.02902`) and difference-inequality inverse-tree counting bounds (Krasikov–Lagarias 2003; Liu `arXiv:2512.13760`)—directly against **Beast B** (divergence) and **Beast A** ($L \to \infty$ cycles).

---

## 1. Siegel's $(2,3)$-Adic Numen $\chi_3 : \mathbb{Z}_2 \to \mathbb{Z}_3$, Correspondence Principle, & Moment Divergence (Exp 1)

For any non-negative integer $n = \sum_{m=0}^{k-1} 2^{\lambda_m}$ ($0 \le \lambda_0 < \dots < \lambda_{k-1}$), Siegel's $(2,3)$-adic Numen is defined in $\mathbb{Q} \cap \mathbb{Z}_3$ by:

$$\chi_3(n) = \sum_{m=0}^{k-1} \frac{3^m}{2^{\lambda_m + 1}}, \qquad \chi_3(2w) = \frac{\chi_3(w)}{2},\qquad \chi_3(2w+1) = \frac{3\chi_3(w)+1}{2}.$$

Verified in exact `Fraction` arithmetic for all `0 <= w < 512` (`0` errors).

### Exact Correspondence Principle on Periodic 2-Adic Rationals

For any periodic backward-branch rational $\mathfrak{z} = -M / (2^b - 1) \in \mathbb{Q}_{<0} \cap \mathbb{Z}_2$ with odd-step bit indices $\lambda_0,\dots,\lambda_{a-1} \in [0, b)$, $\chi_3(\mathfrak{z})$ evaluates to the exact cycle element $x_0$:

| Cycle | $x_0$ | $b$ | $a$ | $\mathfrak{z} \in \mathbb{Q}_{<0} \cap \mathbb{Z}_2$ | $\chi_3(\mathfrak{z}) = x_0$ (exact `Fraction`) | 3-adic match $\bmod\, 3^{15}$ |
| :---: | ---: | ---: | ---: | ---: | :---: | :---: |
| `+1` | `1` | `2` | `1` | `-2/3` | `EXACT` | `True` |
| `+2` | `2` | `2` | `1` | `-1/3` | `EXACT` | `True` |
| `-1` | `-1` | `1` | `1` | `-1` | `EXACT` | `True` |
| `-5` | `-5` | `3` | `2` | `-6/7` | `EXACT` | `True` |
| `-7` | `-7` | `3` | `2` | `-5/7` | `EXACT` | `True` |
| `-17` | `-17` | `11` | `7` | `-1976/2047` | `EXACT` | `True` |

### Exact Monna–Springer Moment Divergence Laws ($N = 0 \dots 12$)

Averaging $\chi_3(j)$ and $\chi_3(j)^2$ over $0 \le j < 2^N$ satisfies exact doubling laws verified against brute force for $N = 0 \dots 10$ and exact recurrence for $N = 0 \dots 12$:

$$I_N := \frac{1}{2^N}\sum_{j=0}^{2^N-1} \chi_3(j) = \frac{N}{4}, \qquad Q_{N+1} := \frac{1}{2^{N+1}}\sum_{j=0}^{2^{N+1}-1} \chi_3(j)^2 = \frac{5}{4} Q_N + \frac{3N}{16} + \frac{1}{8}.$$

Selected exact observed values:
- `N = 0`: `I_0 = 0`, `Q_0 = 0.000000`
- `N = 4`: `I_4 = 1`, `Q_4 = 2.044922`
- `N = 8`: `I_8 = 2`, `Q_8 = 11.361626`
- `N = 10`: `I_10 = 5/2`, `Q_10 = 21.596290`
- `N = 12`: `I_12 = 3`, `Q_12 = 38.431703`

**Structural Consequence:** Because both raw $L^1$ ($I_N = N/4$) and $L^2$ ($Q_N \asymp (5/4)^N$) Archimedean norms of $\chi_3$ diverge, naive $\mathbb{R}$-valued integration over $\chi_3$ is divergent; analysis must pass to bounded complex characters $e^{2\pi i \xi \chi_3(\cdot)/3^k}$ modulo $3^k$.

---

## 2. Exact Terminating Joint $(2,3)$-Adic Fourier Spectrum $F_\infty(\xi, a/2^N)$ (Exp 2)

For modulus $3^k$ and frequency $(\xi, \omega) \in (\mathbb{Z}/3^k\mathbb{Z}) \times \mathbb{T}_2$, define the joint characteristic function $F_M(\xi, \omega) = \frac{1}{2^M} \sum_{j=0}^{2^M-1} e^{2\pi i \xi (\chi_3(j) \bmod 3^k)/3^k} e^{-2\pi i \omega j}$. Splitting $j = 2w, 2w+1$ yields the exact transfer step (verified against brute-force at `mod 9`, `M = 10`, `N = 0..4` to `max_abs_err = 7.661e-14`):

$$F_{M+1}(\xi, \omega) = \frac{1}{2} F_M(\xi 2^{-1}, 2\omega) + \frac{1}{2} e^{2\pi i (\xi 2^{-1} \bmod 3^k)/3^k} e^{-2\pi i \omega} F_M(3\xi 2^{-1}, 2\omega).$$

At any dyadic 2-adic frequency $\omega = a / 2^N$, $2^N \omega \equiv 0 \pmod 1$, so iterating backwards $N$ steps from the exact stationary vector $F_\infty(\cdot, 0)$ (`StatDiff <= 6.37e-17`) computes **$F_\infty(\xi, a/2^N)$ without truncation error**. Sweeping all primitive $\xi \in (\mathbb{Z}/3^k\mathbb{Z})^\times$ and all odd $a \in [0, 2^N)$:

| $k$ (`mod 3^k`) | `StatDiff` | $N$ | Odd freqs | $\max \|F_\infty\|$ | $\min \|F_\infty\|$ | $\text{rms } \|F_\infty\|$ | Near-zeros (`< 1e-9`) |
| :---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1 (3)` | `5.55e-17` | `0` | `1` | `0.577350` | `0.577350` | `0.577350` | `0` |
| `1 (3)` | — | `2` | `2` | `0.288675` | `0.288675` | `0.288675` | `0` |
| `1 (3)` | — | `8` | `128` | `0.004511` | `0.004511` | `0.004511` | `0` |
| `2 (9)` | `5.55e-17` | `0` | `1` | `0.377924` | `0.214290` | `0.281718` | `0` |
| `2 (9)` | — | `2` | `2` | `0.471953` | `0.128985` | `0.339233` | `0` |
| `2 (9)` | — | `8` | `128` | `0.032367` | `0.000498` | `0.012254` | `0` |
| `3 (27)` | `5.72e-17` | `0` | `1` | `0.252237` | `0.087084` | `0.160134` | `0` |
| `3 (27)` | — | `3` | `4` | `0.347995` | `0.040734` | `0.195921` | `0` |
| `3 (27)` | — | `8` | `128` | `0.078312` | `0.000422` | `0.021980` | `0` |
| `4 (81)` | `6.37e-17` | `0` | `1` | `0.176999` | `0.026208` | `0.092718` | `0` |
| `4 (81)` | — | `4` | `8` | `0.270453` | `0.007025` | `0.112040` | `0` |
| `4 (81)` | — | `8` | `128` | `0.152727` | `0.000472` | `0.029780` | `0` |

**Diagnosis for Wiener Tauberian Density:** Every finite projection modulo $3^k$ (`k = 1..4`, `N <= 8`) has **`0`** zeros (`min |F_inf| >= 0.000422`), consistent with non-vanishing on finite quotient layers, while peak energy shifts outward to higher 2-adic shell $N \sim k$ (`rms` peaks at `N = 1` for `k=2`, `N = 2` for `k=3`, `N = 4` for `k=4`) before decaying.

---

## 3. Time-Reversal Duality ($\Phi_2 \leftrightarrow \chi_3$) & Backward-Tree Capture of $\mathbb{N}^+$ (Exp 3)

1. **Periodic Cycle Duality (Beast A):** Across `+1`, `-1`, `-5`, `-7`, and `-17`, forward Bernstein–Lagarias $\Phi_2(\vec{p}_{\text{fwd}}) \bmod 2^{20}$ and backward Siegel $\chi_3(\vec{p}_{\text{rev}}) \bmod 3^{12}$ reconstruct the exact same anchor $x_0$ simultaneously (`EXACT`, `0` errors: e.g. `-17` $\mapsto$ `1048559 mod 2^20` and `531424 mod 3^12`).
2. **Aperiodic Backward Capture of $\mathbb{N}^+$ (Beast B):** Every integer $x_0$ with $3 \nmid x_0$ (`x0 in {1, 5, 7, 11, 13, 19, 25, 29, 31}`) already carries an explicit infinite non-3-divisible backward branch $\mathfrak{z}_{\text{back}} \in \mathbb{Z}_2$ matching $\chi_3(\mathfrak{z}_{\text{back}}) \equiv x_0 \pmod{3^{14}}$ (`EXACT`), whereas multiples of 3 (`3, 9, 27`) have **`0`** $B_1$ ancestors in `50` steps.
   - **Structural lesson:** Showing $\chi_3(\mathfrak{z}) = x_0$ on $\mathbb{Z}_2$ does *not* distinguish basin membership from Beast B divergence unless one tracks **global backward-tree density back to `1`** rather than arbitrary infinite branches in $\mathbb{Z}_2$.

---

## 4. Self-Certified Krasikov–Lagarias Exponents via Howard Policy Iteration (Exp 4)

On the inverse-tree residue automaton $S_k = (\mathbb{Z}/3^k\mathbb{Z})^\times$ (`n = 2 \cdot 3^{k-1}` states), minimizing over all adversarial 3-lift choices $j \in \{0, 1, 2\}$ at every $s \equiv 2, 8 \pmod 9$ via exact Howard policy iteration and verifying the dual inequality $T_\alpha(w) \ge w$ componentwise yields independent rigorous lower bounds on inverse-tree density exponent $\alpha$ (`< X^\alpha` bottleneck vs. Krasikov–Lagarias 2003 `0.84` benchmark):

| $k$ | $\|S_k\|$ | $\alpha_{\text{mean}}(k)$ (exact column-sum law) | $\alpha_{\text{adv}}(k)$ | Certified $\alpha_{\text{cert}}$ | $\min_s (T_{\alpha_{\text{cert}}} w)_s / w_s$ | Howard PI iters |
| :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2` | `6` | `1.000000` | `0.436588` | `0.436578` | `1.0000050` | `2` |
| `3` | `18` | `1.000000` | `0.611262` | `0.611252` | `1.0000041` | `3` |
| `4` | `54` | `1.000000` | `0.689109` | `0.689099` | `1.0000037` | `3` |
| `5` | `162` | `1.000000` | `0.733580` | `0.733570` | `1.0000034` | `4` |

Every column sum of the mean-field transition matrix at $\alpha = 1$ equals $\frac{1}{2} + \frac{1}{3} \cdot \frac{3}{2} = 1$ identically ($\alpha_{\text{mean}} = 1.000000$ verified across `k = 2..5`), while adversarial worst-case 3-lifts lock $\alpha_{\text{adv}}(k)$ along a slowly rising hierarchy (`0.4366 -> 0.7336`, remaining strictly below `1.0`—defining the exact Krasikov–Lagarias gap).
