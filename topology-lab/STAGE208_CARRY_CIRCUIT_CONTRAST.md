# Stage 208 — $\mathbb{F}_2[t]$ Carryless vs $\mathbb{Z}$ Carry-Coupled Contrast, Exact 1-Circuit Divisibility Pinch ($L \le 5000$), & Lean 4 Core Certification

**Verification script:** [`stage208_carry_circuit_lab.py`](stage208_carry_circuit_lab.py) (`2.137s`, `exit 0`, zero discrepancies)  
**Lean 4 Core proof:** [`CircuitPinch.lean`](lean/CollatzCore/CollatzCore/CircuitPinch.lean) (`lean` `exit 0`, zero `Mathlib`, zero warnings, constructive `[propext, Quot.sound]`, zero `sorryAx`)

> **Executive Verdict:**  
> Putting the carryless function field $\mathbb{F}_2[t]$ side-by-side with integer 1-circuit arithmetic exposes *both* halves of the Collatz mystery quantitatively:  
> 1. **Carries as the Degree-Lifting Scrambler (Theorem FF-1):** Switching off carries in $\mathbb{F}_2[t]$ for $P(t) = t+1$ preserves the *exact same* 2-adic capacitor law on climbing steps ($v_t(S(f)+1) = v_t(f+1) - 1$), while capping $\deg S(f) \le \deg f$ on every climb and forcing $\deg S(f) \le \deg f - 1$ on every drop (`4,096 / 4,096` degree-13 polynomials reach `1` in mean `11.88` steps with `0` violations). In binary Boolean Fourier space (`{0, 1}^{12}`), integer carries scramble median stopping times `8.4x` deeper into high-degree parity noise (`W<=2/Var`: `0.3514` in $\mathbb{F}_2[t]$ vs `0.0417` in $\mathbb{Z}$; $\bar{d}/m$: `0.2965` vs `0.4772`) and lift effective degree from $1 \to \log_2 3 \approx 1.585$, triggering degree-2-like non-trivial cycles and escapes (`t^2+1` hits `0/4096 -> 1`, `799` cycles; `t^2+t+1` hits `248/4096 -> 1`, `641` cycles).  
> 2. **Exact 1-Circuit Divisibility Pinch (`L = 1..5000`):** Rearranging the 1-circuit equation into $D m = c(2^{k-1} - 1)$ proves (machine-checked in Lean 4) that any `3x+1` 1-circuit requires **$2^{k-1}(2^L - 1) \le 3^L - 1$** and **$D \mid 2^{k-1}-1$** — an exponential $O(2^{-L})$ Diophantine pinch window. Across all $L \in [1, 5000]$, **`3x+1` enters the pinch window only ONCE (`(L=1, k=2, y0=1)`)**, whereas `3x-1` (`(2,2,y0=5)`), `3x+5` (`(1,2,5)`, `(1,3,1)`, `(3,3,19)`), and `5x+1` (`(2,4,1)`, `(3,5,13)`) exploit negative $D$, $c = 5$, or wide $(5/2)^L$ windows to hit small cycles immediately.

---

## 1. Prior-Work Audit (`collatz-switch-approach-when-stuck`)

1. **Hicks, Mullen, Yucas & Zavislak (Amer. Math. Monthly 115, 2008):** Proved $(t+1)f + 1$ ($f/t$ when $t \mid f$) in $\mathbb{F}_2[t]$ reaches `1` for every nonzero $f \in \mathbb{F}_2[t]$; later work tightened stopping time to $O(\deg^{1.5})$ (arXiv:2401.03210) and showed degree-2 multipliers like $t^2 + t + 1$ fail via non-trivial cycles (arXiv:1610.02545).
2. **$m$-Circuit Equations (Steiner 1977; Simons–de Weger 2005; Hercher 2023):** Classically analyze $D y_0 = (3^L - 2^L)$ via linear forms in logarithms.
3. **What Stage 208 adds:** (i) Direct verification of the $\mathbb{F}_2[t]$ capacitor law $v_t(S(f)+1) = v_t(f+1)-1$ and an exact `4,096`-point FWHT hypercube comparison between $\mathbb{F}_2[t]$ and $\mathbb{Z}$; (ii) the clean multiplicative pinch transformation $D m = c(2^{k-1} - 1)$ checked to $L = 5000$ across all 4 siblings; and (iii) constructive pure Lean 4 Core certification of the exact 1-circuit pinch.

---

## 2. $\mathbb{F}_2[t]$ Carryless vs $\mathbb{Z}$ Carry-Coupled Contrast (Experiment 1, `m = 12`, `N = 4,096`)

Evaluating all `4,096` odd degree-13 polynomials $f(t) = t^{13} + 2 z + 1 \in \mathbb{F}_2[t]$ (`deg = 13`):

| System | Reach `1` (`/4096`) | Escape / Non-Trivial Cycles | `%` Deg-Increasing Steps | Median-Split $\bar{d}/m$ | Median-Split $W^{\le 2}/\operatorname{Var}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $\mathbb{F}_2[t],\; P = t + 1$ | **`4,096 / 4,096`** (`mean 11.88, max 26`) | `0` esc / `0` cycles | **`0.00%`** (`FF-1 viol = 0`) | **`0.2965`** | **`0.3514`** (`I = 3.47`) |
| $\mathbb{F}_2[t],\; P = t^2 + 1$ | `0 / 4,096` | `973` esc / `799` cycles (`min t^2+t+1`) | `66.53%` | — | — |
| $\mathbb{F}_2[t],\; P = t^2 + t + 1$ | `248 / 4,096` | `437` esc / `641` cycles (`min t^2+1, t^5+t^3+1`) | `54.42%` | — | — |
| $\mathbb{Z},\; 3x + 1$ (`[8193, 16383]`) | `4,096 / 4,096` (`med 31`) | `0` esc / `0` cycles | Carries lift deg ($\log_2 3$) | **`0.4772`** | **`0.0417`** (`I = 5.72`) |

---

## 3. Exact 1-Circuit Divisibility Pinch Across $L \in [1, 5000]$ (Experiment 2)

For any 1-circuit ($L - 1$ climbs of $v_2 = 1$, exit $v_2 = k \ge 2$) under $qx + c$ starting at $y_0$, setting $m = \frac{(q-2)y_0 + c}{2^L} \in \mathbb{Z}$ transforms $(2^{L+k-1} - q^L) y_0 = c \frac{q^L - 2^L}{q - 2}$ identically into:
$$D m = c(2^{k - 1} - 1), \qquad D := 2^{L + k - 1} - q^L,$$
requiring $0 < |D| \le |c|(2^{k-1} - 1)$ (`y0 >= 1` $\implies |D| \le |c|\frac{q^L - 2^L}{q - 2}$). Sweep across all $L \in [1, 5000]$ (`0` discrepancies):

| Sibling | Pinch-Window Hits ($L \le 5000$) | Genuine 1-Circuit Cycles Found (`L, k, D, y0`) | Structural Reason |
| :--- | :---: | :--- | :--- |
| `3x+1` | **`1`** | `1`: `(L=1, k=2, D=1, y0=1)` | $2^{-L}$ pinch leaves **zero** hits on $L = 2..5000$ |
| `3x-1` | `1` | `1`: `(L=2, k=2, D=-1, y0=5)` | Negative $D = 8 - 9 = -1$ divides everything |
| `3x+5` | `6` | `3`: `(1,2,1,5)`, `(1,3,5,1)`, `(3,3,5,19)` | $c = 5$ widens target & matches $D = 5$ at $L = 1, 3$ |
| `5x+1` | `2` | `2`: `(2,4,7,1)`, `(3,5,3,13)` | $(5/2)^L$ lifts $k = 4, 5$ early so $7 \mid 7$ & $3 \mid 15$ |

---

## 4. Pure Lean 4 Core Formal Certification ([`CircuitPinch.lean`](lean/CollatzCore/CollatzCore/CircuitPinch.lean))

Compiled directly via `lean` (`exit 0`, zero `Mathlib`, constructive axioms `[propext, Quot.sound]`, zero `sorryAx`):
- **`one_circuit_divisibility_pinch`:** Unconditionally proves for all `L ≥ 1, k ≥ 2, m ≥ 1` with `3^L < 2^(L+k-1)` and `(2^(L+k-1) - 3^L) * (m * 2^L - 1) = 3^L - 2^L` that `(2^(L+k-1) - 3^L) * m = 2^(k-1) - 1`, `(2^(L+k-1) - 3^L) ∣ (2^(k-1) - 1)`, and `2^(L+k-1) - 3^L ≤ 2^(k-1) - 1`.
- **`one_circuit_gap_upper`:** Unconditionally deduces `2^(k-1) * (2^L - 1) ≤ 3^L - 1` directly from the algebraic identity alone (no logarithms or Baker bounds).

## 5. Honest Wall Audit (W1–W5)

Stage 208 pinpoints both **what carries do** ($\mathbb{F}_2[t]$ `(t+1)` drops lex-monotonically; $\mathbb{Z}$ carries simulate degree-2 scrambling) and **why `3x+1` misses every 1-circuit up to $L=5000$** (the $2^{-L}$ pinch leaves only `(1, 2)`). Yet closing the pinch window for *all* $L \to \infty$ (without Baker/Steiner–Rhin linear forms in logarithms) and extending to $m \to \infty$ circuits still meets **Walls W3 & W4**.
