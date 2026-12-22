# Attacking the Full $L \to \infty$ & Full-Conjecture Wall

This document consolidates the four $L$-independent ($L \to \infty$ and Beast B) investigations in [`global_wall_lab.py`](global_wall_lab.py) (`python3 topology-lab/global_wall_lab.py`, exited `0` in `5.145s`) and synthesizes the true irreducible mathematical core across the entire [`topology-lab/`](.) program.

---

## 1. Exact $(2^b, 3^a)$-Adic Collision Equivalence & 1D Diagonal Collapse (Exp 1)

### Theorem (Eliminating $D = 2^b - 3^a$)
For any parity vector $\vec{p} \in \{0,1\}^b$ of Hamming weight $a = |\vec{p}| \ge 1$ with $N(\vec{p}) = \sum_{j=0}^{a-1} 2^{d_j} 3^{a-1-j}$, define the canonical 2-adic and 3-adic inverse endpoints:

$$Q_b^{-1}(\vec{p}) := (-3^{-a} N(\vec{p})) \bmod 2^b, \qquad R_a^{-1}(\vec{p}) := (2^{-b} N(\vec{p})) \bmod 3^a.$$

- **Positive ($c = +1$, $2^b > 3^a$):** $x_0 = \frac{N(\vec{p})}{2^b - 3^a} \in \mathbb{Z} \cap [1, 3^a)$ **if and only if** $1 \le Q_b^{-1}(\vec{p}) = R_a^{-1}(\vec{p}) < 3^a$.
- **Negative ($c = -1$, $3^a > 2^b$):** $x_0 = \frac{N(\vec{p})}{3^a - 2^b} \in \mathbb{Z} \cap [1, 2^b)$ **if and only if** $1 \le 2^b - Q_b^{-1}(\vec{p}) = 3^a - R_a^{-1}(\vec{p}) < 2^b$.

Verified identically (`DivHits == CollHits`) across all 8 test pairs from `(1,2)` through `(11,18)` (`31,824` words).

### Exact 1D Diagonal Collapse on $[0,1)^2$
Writing $\alpha = Q_b^{-1}(\vec{p})/2^b$ and $\beta = R_a^{-1}(\vec{p})/3^a$, CRT modulo $2^b 3^a$ gives

$$3^a Q_b^{-1}(\vec{p}) - 2^b R_a^{-1}(\vec{p}) \equiv -N(\vec{p}) \pmod{2^b 3^a}
\implies \beta - \alpha \equiv \frac{N(\vec{p})}{2^b 3^a} \in (0, 2^{-a}) \pmod{1}.$$

Because $\frac{N(\vec{p})}{2^b 3^a} < 2^{-a}$ decays exponentially, the 2D torus embedding collapses onto the **1D main diagonal** (`corr = +1.0000`, `p_00 ~ p_11 ~ 0.10` — `10x` the uniform `[0, 0.1)^2` corner density `0.01`):

| `(a, b)` | $D = 2^b - 3^a$ | $\binom{b}{a}$ | `DivHits == CollHits` | `corr` | `p_00` (`[0,0.1)^2`) | `p_11` (`[0.9,1)^2`) | `min_d0` | `min_d1` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `(1, 2)` | `+1` | `2` | `2` | `+1.0000` | `0.0000` | `0.0000` | `0.3333` | `0.5000` |
| `(2, 3)` | `-1` | `3` | `2` | `+0.9972` | `0.0000` | `0.0000` | `0.2222` | `0.2500` |
| `(3, 5)` | `+5` | `10` | `0` | `+0.9977` | `0.1000` | `0.1000` | `0.0741` | `0.0938` |
| `(5, 8)` | `+13` | `56` | `0` | `+0.9998` | `0.0714` | `0.1250` | `0.0329` | `0.0234` |
| `(7, 11)` | `-139` | `330` | `11` | `+1.0000` | `0.0909` | `0.1394` | `0.0201` | `0.0034` |
| `(8, 13)` | `+1,631` | `1,287` | `0` | `+1.0000` | `0.1026` | `0.1111` | `0.0139` | `0.0011` |
| `(10, 16)` | `+6,487` | `8,008` | `0` | `+1.0000` | `0.0993` | `0.1011` | `0.0015` | `0.0001` |
| `(11, 18)` | `+84,997` | `31,824` | `0` | `+1.0000` | `0.1014` | `0.1007` | `0.0005` | `0.0000` |

---

## 2. Universal $L$-Independent Mellin Moment & Cycle Spread Theorem (Exp 2)

For **any** Syracuse cycle $2^{v_{m-1}} z_m = 3 z_{m-1} + c$ of length $a$ (arbitrary $L \in [1, \infty)$), raising to $k \ge 1$ and summing cyclically yields the exact moment hierarchy:

$$\sum_{m=0}^{a-1} (2^{k v_{m-1}} - 3^k) z_m^k = \sum_{j=0}^{k-1}\binom{k}{j} 3^j c^{k-j} \sum_{m=0}^{a-1} z_m^j$$

and for $k = -1$: $\sum_{m=0}^{a-1}(2^{-v_{m-1}} - \frac{1}{3})z_m^{-1} = -c\sum_{m=0}^{a-1}\frac{1}{3z_m(3z_m+c)}$ (verified to $\le 6.36 \times 10^{-15}$ across 8 cycles of $T_{+1}, T_{-1}, T_{+5}, T_{+13}$).

### Theorem (Universal $L \to \infty$ Covariance Deficit & Amplitude Spread)
For **every** positive $T_{+1}$ cycle of **any** number of macro-blocks $L \ge 1$:
1. Since $\sum r p_r = b/a > \log_2 3$ and $r \mapsto 2^r$ is convex on $\mathbb{Z}_{\ge 1}$, $\mathbb{E}[2^v] \ge 2\log_2 3 \approx 3.169925$, while $k=1$ gives $\mathbb{E}[2^{v_{m-1}} z_m] = 3\bar{z} + 1$, forcing a strictly negative covariance deficit:
   $$\mathrm{Cov}(2^{v_{m-1}}, z_m) \le -(2\log_2 3 - 3)\bar{z} + 1 \approx -0.169925\,\bar{z} + 1.$$
2. Splitting $k=1$ at $v_{m-1} = 1$ vs. $v_{m-1} \ge 2$ gives an **$L$-independent** universal spread lower bound whose sharp global infimum over all integer distributions with mean $\ge \log_2 3$ occurs uniquely at $k=1$ on $\{1, 2\}$:
   $$\frac{z_{\max}}{z_{\min}} \ge 1 + \frac{2\log_2 3 - 3}{2 - \log_2 3} = \frac{\log_2 3 - 1}{2 - \log_2 3} = \mathbf{1.4094208\ldots}$$
   (Higher moments $k = 2, 3, 4, 5, 10$ yield weaker bounds `1.40470 -> 1.37431`.) By contrast, $T_{-1}$'s `(2,3)` cycle $\{5, 7\}$ has spread $7/5 = 1.400 < 1.40942$, violating the $T_{+1}$ threshold.

---

## 3. Unified Rhin ($\mu \le 5.125$) + Eliahou Law vs. Empirical Glides (Exp 3)

Combining Rhin's (1987) irrationality measure $\mu(\log_2 3) \le 5.125$ (`min_{q <= 8.81e28} q^{4.125} |p\ln 2 - q\ln 3| = 0.2877` at `q = 1`) with Eliahou's $L$-independent inequality $b\ln 2 - a\ln 3 \le a / (3 x_{\min})$ gives an unconditional $L \to \infty$ polynomial cycle-length law:

$$x_{\min} \le C \cdot a^{5.125} \iff a \ge c_0 \cdot x_{\min}^{1/5.125} \approx c_0 \cdot x_{\min}^{0.19512}.$$

Compare against exact empirical maximum accelerated stopping times $\max_{3 \le n \le X} \sigma(n)$ and climb exponents $\max \log_2(\text{peak}(n))/\log_2 n$ measured across all $n \le 2^{20}$ (`27` remains the global climb exponent record at `2.5600` up to $2^{20}$):

| $X$ | `max sigma(n)` | `n*` | `sigma / log2 X` | `max log2(peak)/log2(n)` | Cycle threshold $X^{1/5.125}$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `2^8` | `59` | `27` | `7.375` | `2.5600` | `2.95` |
| `2^10` | `83` | `703` | `8.300` | `2.5600` | `3.87` |
| `2^12` | `84` | `1,407` | `7.000` | `2.5600` | `5.07` |
| `2^14` | `108` | `10,087` | `7.714` | `2.5600` | `6.64` |
| `2^16` | `135` | `35,655` | `8.438` | `2.5600` | `8.71` |
| `2^18` | `135` | `35,655` | `7.500` | `2.5600` | `11.41` |
| `2^20` | `183` | `1,027,431` | `9.150` | `2.5600` | `14.95` |

Empirical stopping times grow logarithmically ($\approx 7\text{--}9\log_2 X$), whereas ruling out all $L$-circuits via Rhin + Eliahou requires deterministically excluding glides of polynomial length $\ge X^{0.19512}$ for **every** integer.

---

## 4. Mean-Field vs. Adversarial Krasikov–Lagarias 3-Lift Obstruction (Exp 4)

On the exact Syracuse inverse graph over $(\mathbb{Z}/3^k\mathbb{Z})^\times$ ($k = 1, 2, 3, 4$; `2, 6, 18, 54` states), each target $v \bmod 3^k$ lifts to three sibling classes $v + j \cdot 3^k \pmod{3^{k+1}}$ ($j \in \{0, 1, 2\}$), one of which maps into the preimage dead-end $u \equiv 0 \pmod 3$:

| $k$ | $\|(\mathbb{Z}/3^k\mathbb{Z})^\times\|$ | $\gamma_{\text{mean}}$ (`r >= 1`) | $\gamma_{\text{adv}}$ (`r >= 1`) | $\gamma_{\text{mean}}$ (`r >= 2`, contractive) | $\gamma_{\text{adv}}$ (`r >= 2`, contractive) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `1` | `2` | `1.000000` | `0.436585` | `0.492657` | `0.370829` |
| `2` | `6` | `1.000000` | `0.611262` | `0.492657` | `0.416788` |
| `3` | `18` | `1.000000` | `0.689109` | `0.492657` | `0.435721` |
| `4` | `54` | `1.000000` | `0.733580` | `0.492657` | `0.449993` |

Unrolling the contractive cap ($\alpha = 3^d / 2^S < 1$) to depth $d = 1, 2, 4, 6, 8, 10$ under uniform 3-lift equidistribution gives $\gamma = 0.492658 \to 0.651009 \to 0.826695 \to 0.898309 \to 0.935357 \to 0.956883 \to 1$.

**Exact Beast B Core:** Under uniform 3-lift equidistribution $\bmod\, 3^{k+1}$, $\gamma_{\text{mean}} = 1.000000$ identically; without proving equidistribution across the 3 sibling lifts (precisely Tao's $\mathbb{Z}_3$ obstruction), an adversary routing mass toward $0 \bmod 3$ dead-ends keeps $\gamma_{\text{adv}}$ bounded strictly below $1$.

---

## 5. Honest Synthesis Across the Entire Lab Program

Across 16 experimental modules:
1. **Closed / Ruled Out:** Pure $\mathbb{Z}_2$ topology (`conjugacy_2adic.py`, `basin_boundary.py`), pure $\mathbb{Z}_3$ Fourier symmetry (`syracuse_3adic.py`), bulk inverse-word repulsion (`entropy_barrier.py`), $n \mapsto 2\lfloor\sqrt{n}\rfloor$ analogy (`climb_steepness.py`), and sign-blind $L^2$ / Parseval bounds on $P_b(z)$ (`complex_spectral.py`, `THEOREM_M_CYCLES.md` Theorem 1).
2. **Proved:** Exact universal $L \to \infty$ cycle spread ($z_{\max}/z_{\min} \ge 1.40942$), exact 1D diagonal collapse on $[0,1)^2$, exact $\theta=1$ martingale tail balance, and self-contained brute-force-verified elimination of positive $L$-circuits up to **$L \le 102$** ($x_{\min} > 2^{68}$) and **$L \le 104$** ($x_{\min} > 2^{71}$) via 2-adic $G_2(B)$ carry collapse.
3. **Why the Full Conjecture Remains Open:** Every global route (`Beast A` at $L \to \infty$, `Beast B` for all $n \in \mathbb{N}^+$) reduces to **global coupling across all bits/scales simultaneously** — either bounding signed Fourier cancellation on the 1D diagonal $\beta - \alpha \in (0, 2^{-a})$ mod $2^b 3^a$ (Beast A), ruling out polynomial glides $\ge X^{0.1951}$ for every integer, or ruling out adversarial 3-lift concentration in $\mathbb{Z}_3$ (Beast B). No known local or finite-modulus technique closes that global gap.
