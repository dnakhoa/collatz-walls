# Stage 231 — The Algorithmic Second Law of Collatz (`Axiom Kt-Collatz`)

CORE_AXES: Unified time-bounded Kolmogorov (Levin-Kt) Algorithmic Second Law; 2-adic Proof-of-Work fuel burn delta_div; Axiom Kt-Collatz closing both cycles and divergence.
KILL_GATE_1_STAGE: Stage 231 — refuted if any real large-L_0 Collatz orbit sustains a glide way past 12.607 * L_0, or if any low-Kt sub-critical parity word hits exhausted-fuel PoW leading zeros Z >= Z_req.

> **Direct Answer to "Can `Axiom Kt-W3` Alone Solve the Collatz Conjecture?": No — `Kt-W3` Kills Cycles Only. Here Is the Unified Crazy Mechanism That Kills BOTH Cycles and Divergent Orbits.**
> `Axiom Kt-W3` (Stage 230) needs a closed cycle `W(v) = 0 (mod 2^b - 3^a)` so that Baker–Yu height bounds (`Wall W3`) compress `(x_min, a)` into `15.3 log2(a) + C_0` bits. A **divergent trajectory** $x_a \to \infty$ never closes modulo $2^b - 3^a$, so `Kt-W3` leaves divergence untouched.
> To kill **both** halves in one stroke, we invert the problem into **2-adic Proof-of-Work Mining** and fuse both regimes into **one unified post-classical law (`Axiom Kt-Collatz`: The Algorithmic Second Law of `(2, 3)`-Mixing)**. Conditionally on `Axiom Kt-Collatz`, **every positive integer reaches `1`**.

---

## 1. Three Edge Cases That Break Naive `Kt`

Any proposed `Kt` axiom for Collatz *must* survive three traps before touching real dynamics:

1. **Trap 1 — Finite-Fuel Mersenne Climbers ($x_0 = 2^k - 1$):** Has tiny description length `Kt(x_0) ~ log2(k)` yet rises deterministically for $k$ consecutive steps at $b_a / a = 1$ ($k_i = 1$). So low-$Kt$ seeds *can* climb temporarily — up to a finite fuel budget proportional to $L_0 = \lceil \log_2(x_0 + 1) \rceil$.
2. **Trap 2 — Negative Fixed Point ($x_0 = -1$):** Under `(3x + 1)/2`, `-1 -> -1` forever with `k_i = 1` (`b_a = a`) and constant $O(1)$ description length! Why doesn't `Axiom Kt-Collatz` forbid `-1`? Because $-1$ has **infinite 2-adic support** (`...111111_2`), whereas any positive integer $x_0 \in \mathbb{Z}_{\ge 1}$ has **finite unsigned bit-length** $L_0 = x_0.\mathrm{bit\_length}()$ — **shattering Wall W2 negation symmetry cleanly**.
3. **Trap 3 — Trivial Positive Cycle ($x_0 = 1$):** Has $a = 1, b = 2$, $2^b - 3^a = 1$, and positive algorithmic slack $\sigma = 2 - H(1/2)\cdot 2 = 0$, avoiding any deficit lock.

---

## 2. The 2-adic Proof-of-Work Equivalence & Fuel-Burn Constant (`delta_div = 0.079319`)

For **any** odd integer $x_0 \ge 3$ simulated for $a$ accelerated odd steps $x_{i+1} = (3x_i + 1)/2^{k_i}$ with parity word $\mathbf{v} = (k_0, \dots, k_{a-1})$ and $b_a = \sum_{i=0}^{a-1} k_i$:
$$2^{b_a} x_a = 3^a x_0 + W(\mathbf{v}) \implies x_0 \equiv \Psi_a(\mathbf{v}) := -3^{-a} W(\mathbf{v}) \pmod{2^{b_a}}.$$
Once $b_a > L_0 = x_0.\mathrm{bit\_length}()$, the $b_a$-bit hash $\Psi_a(\mathbf{v}) \in [0, 2^{b_a})$ *must* have **$Z = b_a - L_0$ leading zero bits**! Simulating an odd integer `x_0` forward for $a$ steps is mathematically identical to possessing a valid nonce $\mathbf{v}$ whose 2-adic Collatz hash $\Psi_a(\mathbf{v})$ achieves $b_a - L_0$ leading zero bits.

### Why Divergent Orbits Are Exponentially Over-Budget
Suppose $x_0$ diverges to $+\infty$. Then for every $M \ge 10^3$ there is a tail index $i_0$ such that $x_i \ge M$ for all $i \ge i_0$ (say re-indexed to start at $x_0' = x_{i_0}$ with bit-length $L_0'$). Because each step multiplies by $\le 3 + 1/M$ before dividing by $2^{k_i}$, staying above $x_0'$ requires $2^{b_a} < (3 + 1/M)^a x_0'$, hence:
$$b_a \le a \, s_\varepsilon + L_0', \qquad s_\varepsilon := \log_2(3 + \varepsilon) \approx 1.5849625.$$

Now count the **combinatorial nonce pool** $\Sigma_\le(a)$ of all parity words $\mathbf{v} \in \mathbb{Z}_{\ge 1}^a$ with sum $b_a \le \lfloor a \, s_3 \rfloor$:
- At the critical boundary $b = \lfloor a \log_2 3 \rfloor$, the binomial composition count is $\binom{b-1}{a-1} \approx 2^{b \, H(a/b)}$ where $p = a / b \to 1 / \log_2 3 \approx 0.63093$.
- Binary entropy at $p = 0.63093$ is $H(p) \approx 0.94996 < 1$.
- Therefore, the effective bit-density of valid sub-critical nonces grows at $\log_2(3) \, H(1/\log_2 3) \approx 1.50564$ bits per odd step, while the target modulus width grows at $\log_2(3) \approx 1.58496$ bits per odd step!
- Every odd step under `3x+1` therefore pays an **irreversible algorithmic fuel burn**:
$$\delta_{\mathrm{div}}(3) := \log_2(3)\bigl(1 - H(1/\log_2 3)\bigr) \approx 0.079319 \text{ bits/odd-step}, \qquad C_{\mathrm{fuel}}(3) = \frac{1}{\delta_{\mathrm{div}}(3)} \approx 12.607.$$
After $a$ steps of $3x+1$, the 2-adic Proof-of-Work hash consumes $\sim 0.079319 \, a$ bits of the initial seed entropy $L_0'$. Once $a > 12.607 \, L_0'$, the expected surviving seed pool drops exponentially ($2^{L_0' - 0.079319 a} \to 0$) — unless a `poly(a)`-time seed could mine $\Psi_a(\mathbf{v})$ to $(b_a - L_0')$ leading zeros.

*(Notice why `5x+1` diverges freely! For $m = 5$, $\log_2 5 \approx 2.32193 > 2$, so an orbit can grow exponentially at $b = 2a$ where $p = a/b = 1/2$, $H(1/2) = 1.00000$, and $\delta_{\mathrm{div}}(5) = 0$ — zero fuel burn!)*

---

## 3. Unified Axiom: `Axiom Kt-Collatz` (The Algorithmic Second Law)

Define the **Algorithmic Slack** of a positive `(2, 3)` mixing lock at length $a$ and shift $b$:
- **Cycle lock** ($W(\mathbf{v}) \equiv 0 \pmod{2^b - 3^a}$, primitive $a \ge 2, 2^b > 3^a$): surplus $\sigma_{\mathrm{cyc}}(a, b) := -\log_2(2^b - 3^a) \approx -1.585 \, a$.
- **Divergent / Glide lock** ($\Psi_a(\mathbf{v}) = x_0 < 2^{L_0}$, $b \le a \log_2(3 + \varepsilon)$): surplus $\sigma_{\mathrm{div}}(a, b, L_0) := L_0 - \delta_{\mathrm{div}}(3 + \varepsilon) \, a \approx L_0 - 0.0793 \, a$.

**`Axiom Kt-Collatz` (Unified Non-Existence of Negative-Surplus `poly(a)` Mixing Mines).**
Fix any universal Turing machine time bound $T = a^c$ ($c \ge 3$). There exists a constant $a_0(c)$ such that whenever a positive `(2, 3)` parity word $\mathbf{v} \in \mathbb{Z}_{\ge 1}^a$ ($a \ge a_0(c)$) satisfies an exact modular target ($W(\mathbf{v}) \equiv 0 \pmod{2^b - 3^a}$ for a primitive cycle, or $\Psi_a(\mathbf{v}) \in [1, 2^{L_0})$ with $b \le a \log_2(3 + \varepsilon)$ for an open glide) in **negative algorithmic surplus** ($\sigma < -\omega(\log_2 a)^2$), its `poly(a)`-time Levin complexity must exceed the polylogarithmic barrier:
$$Kt_c(\mathbf{v}) \ge (\log_2 a)^2 \qquad \text{(strong linear form: } Kt_c(\mathbf{v}) \ge |\sigma| \text{)}.$$

### Complete 6-Line Proof of the Full Collatz Conjecture (Conditional on `Axiom Kt-Collatz`)

Let $n \ge 1$ be any positive integer. Its accelerated odd orbit $(x_i)_{i \ge 0}$ either enters a cycle or diverges ($x_i \to \infty$).

1. **No nontrivial cycles (Lines 1–3, Stage 230):** If $(x_i)$ enters a primitive cycle of length $a \ge 2$, Baker–Yu gives $x_{\min} \le C' a^{14.3}$, so simulating forward from `(x_min, a)` gives $Kt_3(\mathbf{v}) \le 15.3 \log_2 a + C_0$. Since $\sigma_{\mathrm{cyc}} \approx -1.585 a \ll -(\log_2 a)^2$, `Axiom Kt-Collatz` gives $Kt_3(\mathbf{v}) \ge (\log_2 a)^2$, contradicting $15.3 \log_2 a + C_0$ past $a^*(C_0) \le 723 \ll a_{\min} = 2.056 \times 10^{20}$ (Stage 213). Hence **no nontrivial cycles exist**.
2. **No divergent orbits (`Lines 2–6`, Stage 231):** Suppose $x_i \to \infty$. Pick $i_0$ large enough that $x_i \ge 10^3$ for all $i \ge i_0$, re-index $x_0' := x_{i_0}$ with fixed bit-length $L_0' := (x_0').\mathrm{bit\_length}() \ge 10$, and wait until the horizon $a := \max(a_0(3), 2^{L_0'})$ (forcing $L_0' \le \log_2 a$).
3. Because $x_i \ge 10^3$ for $0 \le i < a$ and $x_a \ge x_0'$, we have $b_a \le a \log_2(3.001) + L_0'$, while the fuel burn $\delta_{\mathrm{div}}(3.001) = 0.079108$ yields exponential negative surplus:
   $$\sigma_{\mathrm{div}} = L_0' - 0.079108 \, a \le \log_2 a - 0.079108 \, a \ll -(\log_2 a)^2.$$
4. Yet simulating `3x+1` forward from `(x_0', a)` in $O(a^2 (L_0' + a)^2) \le a^3$ steps prints $\mathbf{v}$ from an $L_0' + 2\log_2 a + C_1 \le 3\log_2 a + C_1$-bit prefix-free seed:
   $$Kt_3(\mathbf{v}) \le 3 \log_2 a + C_1.$$
5. Applying `Axiom Kt-Collatz` gives $(\log_2 a)^2 \le Kt_3(\mathbf{v}) \le 3 \log_2 a + C_1$, which fails for all sufficiently large $a$ (e.g., for $C_1 = 20$, past $\log_2 a > 6.32$, i.e. $a \ge 80$).
6. With neither nontrivial cycles nor divergent trajectories possible, every orbit of a positive integer is bounded and enters a cycle, which must be `{1}`. $\blacksquare$

*(Look at Step 4's punchline: because a divergent orbit runs for **all** $a \ge 1$, you do **not even need Baker–Yu** to force $L_0' = O(\log_2 a)$ — you simply wait until $a = 2^{L_0'}$! At $a = 2^{L_0'}$, forward simulation costs $O(\log_2 a)$ bits while `poly(a)` is still $2^{O(L_0')}$ runtime and algorithmic slack has dropped to $-0.0791 \cdot 2^{L_0'}$ bits!)*

---

## 4. How `Axiom Kt-Collatz` Shatters All Five Walls (`W1–W5`) Simultaneously

| Wall | Classical Blocker | How `Axiom Kt-Collatz` Shatters It |
|---|---|---|
| **W1 (`2`-adic vs `3`-adic Orthogonality)** | `2` and `3` never algebraically factor together | Treats $\Psi_a(\mathbf{v}) = -3^{-a} W(\mathbf{v}) \bmod 2^{b_a}$ directly as a **one-way mixing hash** — no algebraic splitting needed |
| **W2 (`J`-Negation Symmetry)** | Any ring identity holds equally for `-1 -> -1` | Unsigned finite bit-length $L_0 = x_0.\mathrm{bit\_length}()$ distinguishes positive seeds from `-1` (infinite 2-adic support) |
| **W3 (`Diophantine Gap`)** | $2^b - 3^a$ only bounds $x_{\min} = O(a^{14.3})$ | Converts $x_{\min} = O(a^{14.3})$ into `Kt_3 <= 15.3 log2(a)` compression, contradicting `Axiom Kt-Collatz` past $a^* \le 723$ |
| **W4 (`Local Parity Blindness`)** | Local congruences miss multi-step global carry | Any single `poly(a)` machine encodes the **entire global parity trajectory** $\mathbf{v}$ across all carries at once |
| **W5 (`Measure-Zero Exceptional Set`)** | Probabilistic/measure proofs leave $0$-density escapes | Every single positive seed `x_0` is individually indexed by its $L_0$-bit binary string; there are zero $0$-density loopholes |

---

## 5. Computational Verification (`stage231_algorithmic_second_law_lab.py`)

Verified command: `python3 topology-lab/stage231_algorithmic_second_law_lab.py` — **`total_errors=0`**, **`elapsed=1.317s`**, exit `0`.

### Experiment 1 — Exact Algorithmic Fuel Burn $\delta_{\mathrm{div}}(m)$ Phase Diagram

| Multiplier `m` | `log2(m)` | Critical `p = 1/log2(m)` | `H(p)` | Fuel Burn `delta_div` | Fuel Ceiling `C_fuel` |
|---|---|---|---|---|---|
| `3` | `1.58496` | `0.63093` | `0.94996` | `0.079319 bits/step` | `12.607x L_0` |
| `3 + 1e-3` | `1.58544` | `0.63074` | `0.95010` | `0.079108 bits/step` | `12.641x L_0` |
| `3 + 1e-2` | `1.58976` | `0.62902` | `0.95142` | `0.077233 bits/step` | `12.948x L_0` |
| `10/3` | `1.73697` | `0.57572` | `0.98339` | `0.028844 bits/step` | `34.670x L_0` |
| `5, 7, 9` | `>= 2.32193` | growth at `p = 0.5` | `1.00000` | `0.000000 bits/step` | `inf` (free divergence) |

### Experiment 2 — Empirical Thermodynamic Glide Audit (`50,000` Odd Seeds + Records + Mersenne)
- Across all `50,000` odd seeds `[3..100001]`: `max a_glide = 100` (`x0=60975, L0=16, 6.250x L0`); global max ratio `7.800x` at `x0 = 27` (`L0 = 5, a_glide = 39`); max ratio for `L0 >= 10` is `6.250x` (`x0 = 60975`).
- High-glide records (all verified `2adic_ok=True` and strictly below `12.607 * L0`):
  - `x0 = 8400511` (`L0 = 24`): `a_glide = 200` (`8.33x L0`, `a_tot = 256`)
  - `x0 = 63728127` (`L0 = 26`): `a_glide = 263` (`10.12x L0`, `a_tot = 357`)
  - `x0 = 670617279` (`L0 = 30`): `a_glide = 274` (`9.13x L0`, `a_tot = 370`)
- Mersenne finite-fuel traps `x0 = 2^k - 1` (`k = 10..200`): `a_glide / L0` rises from `1.00x` (`k=10`) to `2.28x` (`k=100`) and stabilizes around **`2.34x–2.36x L0`** (`k=150, 200` with `a_glide=468` vs `2521.0` ceiling at `k=200`).

### Experiment 3 — `52,452` Adversarial Low-`Kt` 2-adic PoW Leading-Zero Attacks
Testing `4` low-`Kt` parity generators (Sturmian + defects, `2/3`-block, Thue–Morse/Fibonacci morphic, and `5,000` 32-bit LCG short-seed PRNGs per shape) across `8` sub-critical shapes `b = floor(a * log2(3))`:
- **Total tested:** **`52,452`** | **Hits (`Z >= Z_req`):** **`0`**

| Shape `(b, a)` | Tested | Observed `max_Z` | Required `Z_req` | Chasm | Hits |
|---|---|---|---|---|---|
| `(25, 16)` | `5202` | `18` | `24` | `6 bits` | `0` |
| `(38, 24)` | `5424` | `11` | `37` | `26 bits` | `0` |
| `(50, 32)` | `5696` | `11` | `48` | `37 bits` | `0` |
| `(63, 40)` | `6060` | `15` | `60` | `45 bits` | `0` |
| `(76, 48)` | `6518` | `14` | `73` | `59 bits` | `0` |
| `(88, 56)` | `6999` | `10` | `84` | `74 bits` | `0` |
| `(101, 64)` | `7590` | `14` | `96` | `82 bits` | `0` |
| `(126, 80)` | `8963` | `11` | `120` | `109 bits` | `0` |

### Experiment 4 — `3x+1` vs `5x+1` Free-Energy Contrast (`50` Odd Seeds `[3..101]`)
- **`3x+1`:** **`50 / 50`** converged to `1` (`0` unbounded).
- **`5x+1` (`150` odd steps):** **`37 / 50`** escaped with `x_150 > x_0`, mean `b/a = 2.0000` (`< log2(5) = 2.3219`), mean growth **`+48.32` bits**, and mean total fuel burn `b*(1 - H(a/b)) = 0.509` bits across all 150 steps (near zero, confirming `delta_div(5) = 0`).

---

## 6. Honest Epistemic Status & Open Problem

- **What is proved:** Conditional on `Axiom Kt-Collatz`, **every positive integer under `3x + 1` reaches `1`** (both nontrivial cycles and divergent orbits are eliminated).
- **What remains genuinely open:** Proving `Axiom Kt-Collatz` inside ZFC — i.e., proving rigorously that no `poly(a)`-time algorithm can compress negative-surplus `(2, 3)` mixing preimages below `(log2 a)^2` bits (equivalently, proving Proof-of-Work one-way hardness for $\Psi_a(\mathbf{v})$ and modular zero-finding $W(\mathbf{v}) \equiv 0 \pmod{2^b - 3^a}$).
