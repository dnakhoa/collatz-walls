# Stage 210: De Mol (2008) Post 2-Tag Systems, Non-Local Mañé–Aubry Excess Potential, and Exact Cramér–Lundberg Root $\theta^* = 1$

**The Collatz conjecture is not proved here.** Following the Stage 209 closure of every local, 2-adic, 3-adic, non-commutative, Boolean Fourier, $\mathbb{F}_2[t]$, additive-combinatorial, and two-point coalescence shortcut, Stage 210 tests two genuinely orthogonal non-local mechanisms via [`stage210_tag_mane_lab.py`](stage210_tag_mane_lab.py) (`4.252s`, `exit 0`, zero errors):

1. **Untouched Section 58 Meta-Angle:** Liesbeth De Mol (2008) universal 2-tag system over `{a, b, c}` and exhaustive classification of small 3-symbol `v = 2` tag rules.
2. **Genuinely Non-Local Cohomology Mechanism:** The **Mañé–Aubry Excess Potential**
   $$M_{q,c}(x) := \sup_{n \ge 0}\Bigl(n \log_2 q - S_n(x)\Bigr)$$
   along accelerated Syracuse orbits $T_{q,c}(x) = (qx+c)/2^{v_2(qx+c)}$, paired with the exact Cramér–Lundberg ruin exponent $\theta^* = 1$.

---

## 1. Experiment 1 — De Mol (2008) 2-Tag System Family & Exhaustive Search

Consider the 3-symbol, deletion-number-$v=2$ Post tag system over $\{a, b, c\}$ with rules
$$a \mapsto bc, \qquad b \mapsto a, \qquad c \mapsto a^q \qquad (q \in \{3, 5, 7\}).$$

### Analytical Reduction Verified on $a^n$ (`n = 2..150`)
Starting from unary $a^n$, the deterministic rewrite sweeps the word and returns to pure $a^{f_q(n)}$:
$$f_q(n) = \begin{cases} n / 2 & n \text{ even}, \\ (qn + q - 2)/2 & n \text{ odd}. \end{cases}$$
Thus **`q = 3` is uniquely the `+1` Collatz offset** ($q - 2 = +1$), whereas `q = 5` embeds $(5n+3)/2$ and `q = 7` embeds $(7n+5)/2$.

| System `{a:bc, b:a, c:a^q}` | `a^n -> a^{f_q(n)}` Mismatches (`n=2..150`) | Halted (`n=1..150`) | Cycled (`n=1..150`) | Overflow (`len > 15,000`) |
| --- | ---: | ---: | ---: | ---: |
| `q = 3` (`(3n+1)/2`) | `0` | **`150`** | `0` | `0` |
| `q = 5` (`(5n+3)/2`) | `0` | `11` | `38` | `101` |
| `q = 7` (`(7n+5)/2`) | `0` | `8` | `56` | `86` |

### Exhaustive `468`-Rule Scan (`|p_a| <= 2, |p_c| <= 3, p_b = a`) on `n = 2..26`
Scanning all `468` rules `{a: p_a, b: a, c: p_c}` over `{a, b, c}` on `n = 2..26` (`max_len = 500`, `max_tag_steps = 2,500`):
- **`152`** halt for all `n = 2..26`,
- **`273`** enter cycles,
- **`43`** overflow or timeout.
- **Strictly one** rule in the entire `468`-rule box halts universally on `n = 2..26` while sustaining `>= 300` non-trivial expansion steps: **`('bc', 'aaa')`** (`max_tag_steps = 300`).

### Honest Wall W5 Verdict
De Mol's 2-tag translation trades binary carries for unary string length `len(a^n) = n`, placing Collatz squarely at the smallest known boundary of universal/undecidable Post tag systems (`3` symbols, `v = 2`, **Wall W5**). It yields exact faithful simulation without an algebraic invariant separating `q = 3` from `q = 5, 7`.

---

## 2. Experiment 2 — Non-Local Mañé–Aubry Excess Potential & Corrected Lyapunov Coordinate

For any odd integer $x > 0$ under $T_{q,c}(x) = (qx+c)/2^{v_2(qx+c)}$, define the Mañé–Aubry excess potential:
$$M_{q,c}(x) := \sup_{n \ge 0}\Bigl(n \log_2 q - \sum_{j=0}^{n-1} v_2(q\, T_{q,c}^j(x) + c)\Bigr).$$
Unlike finite-window local functionals (`Wall W1`), $M_{q,c}(x)$ is a **global future-horizon supremum** satisfying the exact Bellman / dynamical cohomology equation:
$$M_{q,c}(x) = \max\Bigl(0,\ \log_2 q - v_2(qx+c) + M_{q,c}(T_{q,c}(x))\Bigr).$$
Defining the corrected coordinate $\Phi_{q,c}(x) := \log_2 x + M_{q,c}(x)$, Bellman optimality immediately yields the one-step ceiling:
$$\Phi_{q,c}(T_{q,c}(x)) - \Phi_{q,c}(x) \le \log_2\!\left(1 + \frac{c}{qx}\right).$$

### 4-Sibling Phase Portrait across `10,000` Odd Integers `[3, 20001]`

| System | Neg-Drift Cycle (Finite $M$) | Pos-Drift Cycle ($M = +\infty$) | Escaped (`> 400` bits) | Bellman Errors | Mean $M$ | Max $M$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `3x+1` | **`10,000`** | `0` | `0` | **`0`** | `1.1978` | `9.8692` |
| `3x-1` | `0` | **`10,000`** | `0` | `0` | $+\infty$ | $+\infty$ |
| `3x+5` | **`10,000`** | `0` | `0` | **`0`** | `1.1709` | `13.3038` |
| `5x+1` | `394` | `0` | **`9,606`** | **`0`** | `2.9578` | `15.2675` |

- **Lyapunov Bound Check (`3x+1`):** `0 / 10,000` violations of $\Phi(T(x)) - \Phi(x) \le \log_2(1 + \frac{1}{3x})$, with `2,798 / 10,000` strict single-step drops.
- **Wall W1 Non-Locality (`x` vs `x + 2^{14}`, `2,000` pairs each):**
  - `[3, 4001]`: `Pearson_r = 0.7201`, `frac(|dM| > 2) = 7.45%`, `mean(|dM|) = 0.4713`.
  - `64-bit odd`: `Pearson_r = 0.7157`, `frac(|dM| > 2) = 6.85%`, `mean(|dM|) = 0.4209`.
  *(Most inputs with `k >= 2` settle their excess within the first few bits (`< 2^{14}`), keeping `r ~ 0.72`, while the ~7% high-climbing tail decouples globally past bit 14.)*

---

## 3. Experiment 3 — Exact Cramér–Lundberg Root $\theta^* = 1$ & Honest Wall Audit

Under the random-walk approximation $K \sim \mathrm{Geom}(1/2)$ on $\mathbb{Z}_{\ge 1}$ with step $Z = \log_2 q - K$, the moment generating equation
$$\psi_q(\theta) := \mathbb{E}[2^{\theta Z}] = \frac{q^\theta}{2^{\theta + 1} - 1} = 1 \iff 2^{\theta + 1} - q^\theta = 1$$
is solved **at exact equality $\theta^* = 1$** for **$q = 3$**:
$$2^{1+1} - 3^1 = 4 - 3 = 1 \implies \psi_3(1) = \frac{3}{4 - 1} = 1.000000000000000.$$
(For supercritical $q = 5$, $\mathbb{E}[Z] = \log_2 5 - 2 > 0$, so no positive root $\theta^* > 0$ exists.)

Cramér–Lundberg ruin theory therefore predicts an exact $2^{-\lambda}$ tail decay for the excess supremum $P(M_{3,+1}(x) \ge \lambda)$ (Pareto exponent `1` in height amplification $2^{M(x)}$):
- **`[3, 20001]` (`N = 10,000`):** `lam=2: 0.21180`, `lam=4: 0.05290`, `lam=6: 0.01130`, `lam=8: 0.00160` (`lam >= 10: 0`); finite-height cutoff steepens OLS slope to **`theta_hat = 1.1686`**.
- **`64-bit random odd` (`N = 10,000`, `Random(210)`):** **`10,000 / 10,000` finite** (`0` timeouts/unknowns); survival `lam=2: 0.21110`, `lam=4: 0.05690`, `lam=6: 0.01610`, `lam=8: 0.00410`, `lam=10: 0.00070`, `lam=12: 0.00020`; OLS slope **`theta_hat = 0.9440`** (vs exact theory `1.0000`).

### Honest Wall W3 / W4 Verdict on Mañé–Aubry Cohomology
Why does $\Phi(x) = \log_2 x + M_{3,+1}(x)$ with exact $\theta^* = 1$ **not** prove the Collatz conjecture?
Because **proving $M_{3,+1}(x) < \infty$ for all odd $x$ IS logically equivalent to ruling out both divergent trajectories and positive-drift cycles** — as directly demonstrated by `3x-1` having $M_{3,-1}(x) \equiv +\infty$ on `10,000/10,000` inputs and `5x+1` escaping on `9,606/10,000` inputs. Without an *a priori* proof that the excess supremum is finite (`Walls W3 / W4`), $M_{3,+1}(x)$ serves as an exact *a posteriori* dynamical cohomology certificate and gives the exact Cramér–Lundberg $\theta^* = 1$ fluctuation law, rather than an *a priori* proof bypass.
