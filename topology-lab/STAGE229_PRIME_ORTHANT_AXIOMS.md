# Stage 229: Subtraction-Free Prime-Orthant Directed Topology ($\mathfrak{T}_{\mathcal{P}}$)

CORE_AXES: Positive prime orthant P = Z>=0^(primes); negation does not exist (kills W2), non-integer rationals breach v_p >= 0 (kills rational 3x+c cycles), and non-exact edge 1-forms target Wall W3 beyond linear height.
KILL_GATE_1_STAGE: Compare orthant boundary breaches, prime-support incidence homology (|S|, b_1, radical excess), and 3 non-exact directed 1-forms Omega_1, Omega_2, Omega_3 across 3x+1, 3x-1 (-1,-5,-17), 3x+5 (187,347), 5x+1, and all 62 primitive |c|<=49 cycles.

> **Honest Mathematical Disclaimer:** **The Collatz conjecture is not proved here.** This specification formalizes a brand-new subtraction-free topological object built directly from the Core Thesis, proves by exact telescoping why linear/exact functionals collide with `Wall W3`, and records the exact 1-stage falsification verdict of [`stage229_prime_orthant_lab.py`](stage229_prime_orthant_lab.py) (`0.637s`, `exit 0`, `total_errors=0`).

---

## Part I — Why Both Cuts Must Live Inside the Geometry

Over 228 stages, every cycle of `3x - 1` (`-1, -5, -17`) and every cycle of `3x + 5` (`1/5, 19/5, 23/5, 187/5, 347/5`) proved to be a rational periodic orbit of **one** map $T(y) = (3y + 1)/2^k$ on $\mathbb{Z}_{(2)}$. Only two cuts collapse $\infty$ cycles down to the trivial orbit `y = 1`:
1. **Positivity ($y > 0$):** destroys `-1, -5, -17` (`W2`).
2. **All-Prime Integrality ($v_p(y) \ge 0$ for every odd prime $p \ge 3$):** destroys `187/5, 347/5, ...` (`W4`).

Classical groups, rings, and completions fail because they possess additive inverses (`-x`, breaking Cut 1) or only restrict one prime at a time (breaking Cut 2). We discard them and construct a space whose **points are strictly $\mathbb{N}_{>0}$**.

---

## Part II — The Five Exact Axioms of $\mathfrak{T}_{\mathcal{P}}$

### Axiom P1 (The Subtraction-Free Positive Prime Orthant $\mathcal{P}$)
Define the underlying topological space as the countable-support non-negative integer lattice:
$$\mathcal{P} := \mathbb{Z}_{\ge 0}^{(\mathbb{P})} = \Bigl\{\mathbf{v} = (v_2, v_3, v_5, v_7, \dots) : v_p \in \mathbb{Z}_{\ge 0},\ \sum_p v_p < \infty\Bigr\},$$
under the isomorphism $\mathbf{v}(n) = (v_p(n))_{p \in \mathbb{P}}$:
- **Origin:** $\mathbf{0} := \mathbf{v}(1) = (0, 0, 0, \dots)$.
- **Axiomatic Negation Ban:** Elements with negative value or any $v_p < 0$ are **non-existent** (outside $\mathcal{P}$). Every rational `3x+c` loop except `y = 1` breaches the boundary walls $\{v_p = 0\}$ or positivity.
- **Verified (`Exp 1`):** Lifting all `10` canonical `q = 3` cycles onto $T(y) = (3y + 1)/2^k$ gives `2 / 10` at origin `y = 1` (`3x+1 x_0=1`, `3x+5 x_0=5`) and **`8 / 10` strictly outside $\mathcal{P}$**; across all `62` primitive `|c| <= 49` (`3 \nmid c`) cycles, `1` sits at origin, `18` breach via `sign < 0`, and `43` breach via `v_p < 0` denominator primes (`0` non-trivial `3y+1` loops inside $\mathcal{P}$), whereas `q = 5` (`5x+1`) puts **`3 / 3`** (`1, 13, 17`) strictly inside $\mathcal{P}$.

### Axiom P2 (Irreversible `+1` Orthogonal Face Surgery $\sigma_{+1}$)
Each Syracuse odd transition $x \mapsto (3x+1)/2^k$ decomposes in $\mathcal{P}$ into three directed moves:
1. **Axis-3 Ascent ($\times 3$):** $\mathbf{v}(x) \mapsto \mathbf{v}(x) + \mathbf{e}_3$.
2. **Orthogonal `+1` Face Surgery ($\sigma_{+1}$):** $\mathbf{v}(3x) \xrightarrow{+1} \mathbf{v}(3x+1)$, satisfying simultaneously:
   - *Total Support Orthogonality:* $\mathbf{v}(3x) \cdot \mathbf{v}(3x+1) = 0$ ($\gcd(3x, 3x+1) = 1$, destroying every active prime axis at once);
   - *Face Landing:* $v_2(3x+1) \ge 1$ and $v_3(3x+1) = 0$;
   - *Strict Outward Linear Kick:* Against linear log-height $H(\mathbf{v}) = \sum_p v_p \log p$, every jump strictly increases height: $\Delta H = \log(1 + \frac{1}{3x}) > 0$.
3. **Axis-2 Collapse ($/2^k$):** $\mathbf{v}(3x+1) \mapsto \mathbf{v}(3x+1) - k\,\mathbf{e}_2$ back onto the odd hyperplane $\{v_2 = 0\} \cap \{v_3 = 0\}$.
- **Verified (`Exp 1`):** `0 / 20,000` violations across odd integers `[1, 40001]`.

### Axiom P3 (The Anti-Linearity / Exact-Form No-Go Theorem)
Let $e_i$ be the directed edge $\mathbf{v}(x_i) \to \mathbf{v}(x_{i+1})$ along any closed cycle of length $a$ (viewing rescaled $3x+c$ cycles in $\mathcal{P}$). Then:
1. For *any* vertex potential $F: \mathcal{P} \to \mathbb{R}$, the exact discrete 1-form $dF(e_i) = F(\mathbf{v}_{i+1}) - F(\mathbf{v}_i)$ telescopes to **`0`**.
2. For linear height $H$, $\sum_{i=0}^{a-1} (H(3x_i + c) - H(3x_i)) = b \log 2 - a \log 3$, canceling **every odd prime axis $p \ge 5$ identically**.
3. For radical height $\mathrm{rad}_H(\mathbf{v}) = \sum_{v_p > 0} \log p$, because $3 \nmid x_i$ (`3 \nmid c`) implies $\mathrm{rad}(3x_i) = 3\,\mathrm{rad}(x_i)$ and $\mathrm{rad}(3x_i + c) = 2\,\mathrm{rad}(x_{i+1})$, the jump sum collapses to $\sum_{i=0}^{a-1} (\mathrm{rad}_H(3x_i + c) - \mathrm{rad}_H(3x_i)) = a (\log 2 - \log 3)$ regardless of repeated exponents (`max_H_err = 4.44e-15`, `max_radH_err = 5.33e-15` across all `62` cycles).

**Theorem-level consequence for Wall W3:** *Every invariant that breaks `Wall W3` using primes $p \ge 5$ MUST be a non-exact directed 1-form ($\oint \Omega \ne 0$) or a 2-complex / multi-edge holonomy coupling prime axes across edges.*

### Axiom P4 (Prime-Support Incidence Complex $\mathcal{O}_{\mathrm{loop}}$)
Associate to any closed `a`-step walk $\gamma = (x_0, \dots, x_{a-1})$ its bipartite prime-vertex incidence complex $\mathcal{O}_\gamma$ with vertices $[0..a-1] \sqcup S$ ($S = \bigcup_i \mathrm{supp}_{p \ge 5}(x_i)$), edges $(i, p)$ whenever $p \mid x_i$, component count $b_0$, cycle rank $b_1 = |E| - (a + |S|) + b_0$, and mean radical excess $\overline{E} = \frac{1}{a}\sum_i \log(x_i / \mathrm{rad}(x_i))$.
- **Observed (`Exp 2`):** Every canonical `3x+c` cycle (`-1, -5, -17, 1, 5, 19, 23, 187, 347`) has **`b_1 = 0`** (pure forest; `|S|/a <= 1.35`, even on `a=17` `187` and `347` where `|S| = 21, 23`), and only `4 / 62` primitive cycles have $b_1 \ge 1$ (`c=-23: b_1=1`, `c=17: b_1=1`, `c=23: b_1=2`). By contrast, `100` open 40-bit `3x+1` trajectories have `mean b_1 = 0.41` (`a=17`) and `mean b_1 = 3.56` (`max = 12`, `a=41`).

### Axiom P5 (Wall-W3 Directed Loop-Tension Forms & 1-Stage Kill Gate)
In `Exp 3`, we tested three natural non-exact directed edge 1-forms around all `13` canonical cycles and `62` primitive `|c| <= 49` cycles:
- $\Omega_1(e_i) = \mathrm{rad}_H(x_i) \bigl(k_i \log 2 - \log 3\bigr)$
- $\Omega_2(e_i) = (k_i - 1)\log 2 \cdot \log\bigl(1 + \tfrac{c}{3x_i}\bigr)$
- $\Omega_3(e_i) = \bigl(\omega_{\ge 5}(x_{i+1}) - \omega_{\ge 5}(x_i)\bigr)(k_i - 1)$

| Group | $\Omega_1$ signs (`>0 / =0 / <0`) | $\Omega_2$ signs (`>0 / =0 / <0`) | $\Omega_3$ signs (`>0 / =0 / <0`) | Example `3x+5` `187` / `347` |
| --- | --- | --- | --- | --- |
| `c > 0` (`44` cycles) | `[39, 4, 1]` | `[44, 0, 0]` | `[6, 21, 17]` | $\Omega_1=+4.603/+4.203$, $\Omega_2=+0.0066/+0.0104$, $\Omega_3=+3/+2$ |
| `c < 0` (`18` cycles) | `[12, 1, 5]` | `[0, 1, 17]` | `[6, 5, 7]` | `3x-1` `17`: $\Omega_1=+2.266$, $\Omega_2=-0.0118$, $\Omega_3=-4$ |

---

## Part III — Honest 1-Stage Kill-Gate Verdict (Next Concept Boundary)
1. **Killed in Stage 229:** Single-edge non-exact 1-forms ($\Omega_1, \Omega_3$ split signs even within `c > 0`; $\Omega_2 > 0$ holds trivially by $k_i \ge 1$ and $c > 0$ without yielding an upper-bound contradiction).
2. **What Genuinely Survived for the Next Design:**
   - **Axiom P3 (Anti-Linearity Theorem)** explains mathematically *why* Wall W3 exists (`H` and `rad_H` both cancel $p \ge 5$).
   - **Axiom P1–P2** isolates the *exact* two-cut boundary (`sign > 0` + $v_p \ge 0$ for all $p \ge 3$) inside $\mathcal{P}$.
   - **Open Frontier on $\mathfrak{T}_{\mathcal{P}}$:** Any obstruction that solves `Wall W3` inside $\mathcal{P}$ cannot live on single edges $x_i \to x_{i+1}$ alone; it must couple **multi-step prime-factor transport** (2-simplices / prime-sharing overlap across steps $x_i, x_{i+1}, \dots$) directly with the orthant boundary $v_p \ge 0$ when $x_{\min} \ge 2^{71}$.
