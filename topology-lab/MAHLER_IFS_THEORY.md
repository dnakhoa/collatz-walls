# Mahler $3/2$ Dynamics, 3-Adic IFS ($\mathcal{K}_{\{1,2\}}$), & the Furstenberg Gap

> **Script:** [`mahler_ifs_lab.py`](mahler_ifs_lab.py) — runtime `0.792s`, all assertions passed (`exit 0`).  
> **Scope:** Pushing **Beast B** (global divergence / $L \to \infty$) and **Beast A** ($\{1,2\}$-restricted $L$-cycles) onto three non-Tao mathematical fronts outside Tao's logarithmic-density and 2-adic Haar machinery.

---

## 1. Exact Collatz $\Longleftrightarrow$ Generalized Mahler $Z$-Number Equivalence (Exp 1)

From the Real-Shadow formula derived in [`FINAL_WALL_ANALYSIS.md`](FINAL_WALL_ANALYSIS.md), along any super-critical periodic parity word $\vec{p} = (p_0, \dots, p_{H-1})^\infty$ ($3^{a_H} > 2^H$), the real-shadow potential

$$\Phi_{\mathbb{R}}(\sigma^t \vec{p}) = \sum_{j=0}^{\infty} \frac{p_{t+j}\,2^j}{3^{a(t,j)+1}} = M_t + \theta_t, \qquad M_t := \lfloor \Phi_{\mathbb{R}}(\sigma^t \vec{p}) \rfloor \in \mathbb{Z}_{\ge 0},\quad \theta_t := \{\Phi_{\mathbb{R}}(\sigma^t \vec{p})\} \in [0, 1),$$

linearizes the accelerated Collatz trajectory $x_t$ identically via $\alpha_t := \frac{3^{a_t}}{2^t}\bigl(x_0 + \Phi_{\mathbb{R}}(\vec{p})\bigr)$:

$$\alpha_t = x_t + \Phi_{\mathbb{R}}(\sigma^t \vec{p}) = (x_t + M_t) + \theta_t \implies \lfloor \alpha_t \rfloor = x_t + M_t,\qquad \{\alpha_t\} = \theta_t.$$

Because $p_t = x_t \bmod 2$ and $\lfloor \alpha_t \rfloor \bmod 2 = \mathbf{1}_{[1/2, 1)}\bigl(\{\alpha_t / 2\}\bigr)$, the binary parity sequence is an **exact coupled Mahler $3/2$ carry rule**:

$$p_t = \Bigl(M_t + \mathbf{1}_{[1/2, 1)}\bigl(\{\alpha_t / 2\}\bigr)\Bigr) \bmod 2, \qquad \alpha_{t+1} = \begin{cases} \tfrac{3}{2}\alpha_t & \text{if } p_t = 1,\\ \tfrac{1}{2}\alpha_t & \text{if } p_t = 0. \end{cases}$$

Verified to `MaxFracErr = 0.00e+00` (`Fraction` equality) and `ParityErrs = 0` across super-critical horizons of climbing trajectories:

| Seed $x_0$ | Stopping time $\sigma(x_0)$ | Super-critical $H$ | Odd steps $a_H$ | $\Phi_{\mathbb{R}}(\vec{p}^\infty)$ | `MaxFracErr` | `ParityErrs` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `3` | `4` | `3` | `2` | `5.0000000000` | `0.00e+00` | `0` |
| `27` | `59` | `58` | `37` | `6.7936307570` | `0.00e+00` | `0` |
| `703` | `81` | `80` | `51` | `4.6190945620` | `0.00e+00` | `0` |
| `35655` | `135` | `134` | `85` | `9.0737044653` | `0.00e+00` | `0` |

### Flatto–Lagarias–Pollington (1995) Dispersion & Pure $Z$-Runs

For the classical Mahler $Z$-number map $\alpha \mapsto \alpha (3/2)^n$ ($0 \le n \le 200$, `220`-digit `Decimal`), every test constant—including real Collatz anchors $x_0 + \Phi_{\mathbb{R}}(\vec{p})$—strictly satisfies the Flatto–Lagarias–Pollington (1995) lower bound $\max\{\alpha(3/2)^n\} - \min\{\alpha(3/2)^n\} \ge \tfrac{1}{3}$ and fills nearly `[0, 1)`:

| $\alpha$ | $\min \{\alpha(3/2)^n\}$ | $\max \{\alpha(3/2)^n\}$ | Span $\Delta_{200}$ | Frac $< 1/2$ | FLP $\ge 1/3$ |
| :--- | ---: | ---: | ---: | ---: | :---: |
| `sqrt(2)` | `0.00290765` | `0.99790961` | `0.99500195` | `0.4876` | PASS |
| `pi` | `0.01951486` | `0.99190473` | `0.97238988` | `0.4577` | PASS |
| `e` | `0.00003924` | `0.99077576` | `0.99073651` | `0.5124` | PASS |
| `2^71 + 3` | `0.00000000` | `0.99511719` | `0.99511719` | `0.4826` | PASS |
| `1000001/17` | `0.00026891` | `0.99678546` | `0.99651655` | `0.4428` | PASS |
| `x0=27+Phi` | `0.01125747` | `0.99873909` | `0.98748162` | `0.5323` | PASS |
| `x0=703+Phi` | `0.00482263` | `0.99524573` | `0.99042310` | `0.4677` | PASS |

Across `4096` odd-dyadic seeds in `[1, 2)`, the longest unbroken pure $Z$-run where $\{\alpha(3/2)^n\} < 1/2$ had `mean_run = 0.8521` and `max_run = 4`. **Significance:** Diverging infinitely ($x_t \to \infty$) requires keeping the parity-carry sequence $(p_t)$ synchronized against $\alpha_t \bmod 2$ indefinitely—a direct generalization of Mahler's unsolved 1968 $Z$-number problem ($\forall n,\, \{\alpha(3/2)^n\} < 1/2 \implies$ no non-zero $\alpha$ known).

---

## 2. Exact 3-Adic IFS Cantor Set $\mathcal{K}_{\{1,2\}} \subset \mathbb{Z}_3$ & CRT $(1/2)^k$ Thinning (Exp 2)

Restricting Syracuse halving exponents to $v_m \in \{1, 2\}$ (the ascent-maximizing regime for **Beast A** $L \to \infty$ since $v_m \ge 3$ drops magnitude by $3/8 < 1$) induces the two contraction maps on $\mathbb{Z}_3$:

$$f_1(y) = \frac{3y + 1}{2} \quad(\text{fixed pt } -1 \in \mathbb{Z}_3), \qquad f_2(y) = \frac{3y + 1}{4} \quad(\text{fixed pt } +1 \in \mathbb{Z}_3).$$

Because $f_1(y) \equiv 2 \pmod 3$ and $f_2(y) \equiv 1 \pmod 3$ uniformly with contraction ratio $|\cdot|_3 = 1/3$, iterating $\{f_1, f_2\}$ for $k$ steps converges modulo $3^k$ (independent of initial seed) to a disjoint binary Cantor tree of exact size $|\mathcal{K}_k| = 2^k \subset (\mathbb{Z}/3^k\mathbb{Z})^\times$:

$$\dim_H(\mathcal{K}_{\{1,2\}}) = \frac{\log 2}{\log 3} \approx 0.6309297536.$$

### Sign-Asymmetry Under $+1 \leftrightarrow -1$ ($y \mapsto -y$)

Unlike the homogeneous $\times 3$ shift, the `+1` translation breaks negation symmetry ($f_i(-y) \neq -f_i(y)$): while both $\{+1, -1\} \subset \mathcal{K}_k$ survive at every depth, the symmetric overlap $|\mathcal{K}_k \cap (-\mathcal{K}_k)| / 2^k$ decays rapidly toward `0`:

| $k$ | $3^k$ | $\|\mathcal{K}_k\| = 2^k$ | $\mu_3(\mathcal{K}_k) = (2/3)^k$ | $\|\mathcal{K}_k \cap (-\mathcal{K}_k)\|$ | SymRatio | $\{+1, -1\} \subset \mathcal{K}_k$ |
| ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `1` | `3` | `2` | `0.66666667` | `2` | `1.00000000` | `True` |
| `2` | `9` | `4` | `0.44444444` | `2` | `0.50000000` | `True` |
| `3` | `27` | `8` | `0.29629630` | `4` | `0.50000000` | `True` |
| `4` | `81` | `16` | `0.19753086` | `6` | `0.37500000` | `True` |
| `5` | `243` | `32` | `0.13168724` | `10` | `0.31250000` | `True` |
| `6` | `729` | `64` | `0.08779150` | `12` | `0.18750000` | `True` |
| `7` | `2187` | `128` | `0.05852766` | `18` | `0.14062500` | `True` |
| `8` | `6561` | `256` | `0.03901844` | `28` | `0.10937500` | `True` |
| `9` | `19683` | `512` | `0.02601229` | `40` | `0.07812500` | `True` |
| `10` | `59049` | `1024` | `0.01734153` | `54` | `0.05273438` | `True` |
| `11` | `177147` | `2048` | `0.01156102` | `74` | `0.03613281` | `True` |

### Coupled $\mathbb{Z}_2 \times \mathbb{Z}_3$ CRT Density $(3/4)^k \times (2/3)^k = (1/2)^k$

Exact enumeration modulo $2^{2k+1}$ confirms that surviving $k$ consecutive Syracuse steps with $v_m \in \{1, 2\}$ has 2-adic Haar density $(3/4)^k$, and every survivor's $k$-th iterate $T_{\text{Syr}}^k(x_0) \bmod 3^k$ lands inside $\mathcal{K}_k$ with `100%` certainty (`K_k HitRate = 1.00000000`). Simultaneously requiring periodic self-containment ($x_0 \bmod 3^k \in \mathcal{K}_k$ alongside $v_0,\dots,v_{k-1} \in \{1, 2\}$) cuts odd-integer CRT density by $(3/4)^k \cdot (2/3)^k = (1/2)^k$:

| $k$ | Exact 2-adic ($\bmod\, 2^{2k+1}$) | $(3/4)^k$ | `K_k HitRate` | Emp. CRT ($\le 2\times 10^5$) | $(1/2)^k$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `1` | `0.75000000` | `0.75000000` | `1.00000000` | `0.50000000` | `0.50000000` |
| `2` | `0.56250000` | `0.56250000` | `1.00000000` | `0.24999000` | `0.25000000` |
| `3` | `0.42187500` | `0.42187500` | `1.00000000` | `0.12497000` | `0.12500000` |
| `4` | `0.31640625` | `0.31640625` | `1.00000000` | `0.06253000` | `0.06250000` |
| `5` | `0.23730469` | `0.23730469` | `1.00000000` | `0.03128000` | `0.03125000` |
| `6` | `0.17797852` | `0.17797852` | `1.00000000` | `0.01539000` | `0.01562500` |

---

## 3. Exhaustive $\{1,2\}$-Cycle Scan up to `(17, 27)` & DP Markov Witnesses (Exp 3)

In a $\{1,2\}$-cycle of odd length $a$ and total halvings $b = \sum_{m=0}^{a-1} v_m = a + s$ ($s$ twos, $a - s$ ones), the Syracuse cycle equation is:

$$z_0 (2^b - 3^a) = N_{\text{Syr}}(\vec{v}) = \sum_{m=0}^{a-1} 3^{a-1-m} 2^{V_m}, \qquad V_0 = 0,\quad V_{m+1} = V_m + v_m.$$

### Part A: Exhaustive Combinatorial Scan (`1 <= a <= 17`, minimal $b = \lceil a \log_2 3 \rceil$)

Scanning every word $\vec{v} \in \{1, 2\}^a$ with $\sum v_m = b$ up to `(17, 27)` (`D = 5,077,565`, `C(17, 10) = 19,448` words) yields **zero non-trivial $\{1,2\}$-cycles**: only the trivial `{1}` loop at `(1, 2)` (`v=[2]`) and repeated trivial loop `(2, 4)` (`v=[2,2]`) satisfy $N_{\text{Syr}}(\vec{v}) \equiv 0 \pmod{D}$.

Key selected/highest entries observed across `a = 1..17`:
- `(1, 2)`: `D = 1`, `C(1, 1) = 1`, `Z_{1,2} = 1` (trivial `z0 = 1`), `NontrivCycles = 0`
- `(2, 4)`: `D = 7`, `C(2, 2) = 1`, `Z_{1,2} = 1` (trivial `z0 = 1`), `NontrivCycles = 0`
- `(5, 8)`: `D = 13`, `C(5, 3) = 10`, `Z_{1,2} = 0`, `MinModDist = 1`
- `(8, 13)`: `D = 1631`, `C(8, 5) = 56`, `Z_{1,2} = 0`, `MinModDist = 11`
- `(10, 16)`: `D = 6487`, `C(10, 6) = 210`, `Z_{1,2} = 0`, `MinModDist = 31`
- `(13, 21)`: `D = 502829`, `C(13, 8) = 1287`, `Z_{1,2} = 0`, `MinModDist = 41`
- `(15, 24)`: `D = 2428309`, `C(15, 9) = 5005`, `Z_{1,2} = 0`, `MinModDist = 1793`
- `(17, 27)`: `D = 5077565`, `C(17, 10) = 19448`, `Z_{1,2} = 0`, `MinModDist = 205`

### Part B: Exact $\{1,2\}$-Restricted Generating Polynomial & Entropy Compression

At step $m$, $V_m = m + s$ depends only on $(m, s)$, giving an exact $O(a^2 |D|)$ DP for $f^{\{1,2\}}_{a,D}(z) = \sum_{s=0}^{a} c_s z^s$. Restricting to $\{1,2\}$ collapses the topological entropy from unrestricted $\binom{b}{a} \approx 2^{1.5005 a}$ down to $\binom{a}{b-a} \approx 2^{0.9615 a}$ (`< 2^a`), well below Baker/Rhin's modulus $|D| \asymp 2^{1.5850 a - O(\log a)}$. Cross-checking all $2^a$ words by brute force gives `DP = Brute (EXACT)`:

| `(a, b, |D|)` | `DP=Brute?` | Total $0 \bmod |D|$ (`sum c_s`) | $Z_{\{1,2\}}$ (`c_{b-a}`) | $r^*_{1,2}$ | `Markov_12` | `2^a / |D|` |
| :---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `(3, 5, 5)` | `EXACT` | `0` | `0` | `1.00000` | `0.000000` | `1.600000` |
| `(5, 8, 13)` | `EXACT` | `0` | `0` | `1.00000` | `0.000000` | `2.461538` |
| `(7, 11, 139)` | `EXACT` | `2` | `0` | `1.00000` | `0.000000` | `0.920863` |
| `(8, 13, 1631)` | `EXACT` | `0` | `0` | `1.00000` | `0.000000` | `0.156959` |
| `(10, 16, 6487)` | `EXACT` | `0` | `0` | `1.00000` | `0.000000` | `0.157854` |
| `(12, 19, 7153)` | `EXACT` | `0` | `0` | `1.00000` | `0.000000` | `0.572627` |

At `(3, 5, 5)`, `(5, 8, 13)`, `(8, 13, 1631)`, `(10, 16, 6487)`, and `(12, 19, 7153)`, the entire polynomial $f^{\{1,2\}}_{a,D}(z)$ vanishes identically; at `(7, 11, 139)` only $s \in \{1, 2\}$ are nonzero (`c_{b-a} = c_4 = 0`), forcing $\inf_{r > 0} f^{\{1,2\}}_{7,139}(r)/r^4 = 0$. **Key open gap for $a \to \infty$:** proving $c_{b-a} = 0$ deterministically (not merely $\binom{a}{b-a}/|D| \approx 2^{-0.6235 a} \to 0$) remains equivalent to bounding exponential sums over `{1,2}`-words modulo $|D|$.

---

## 4. Furstenberg $\times 2, \times 3$ 2D Semigroup vs. 1D Syracuse Weyl Discrepancy (Exp 4)

On $\mathbb{T} = \mathbb{R}/\mathbb{Z}$, Furstenberg's (1967) theorem locks any infinite $\times 2, \times 3$-invariant closed set (and Host/Rudolph/Lindenstrauss partial-entropy measure rigidity locks $\times 2, \times 3$-invariant measures with positive entropy) to Lebesgue. Comparing `20x20` (`N=400`) 2D grids $\{2^j 3^k \alpha \bmod 1\}$ against 1D free $(3/2)^n \pi \bmod 1$ and finite super-critical Collatz climber traces $u_t = \{\Phi_{\mathbb{R}}(\sigma^t \vec{p})\}$ (`x0 = 703, 77031, 837799`):

| Orbit / Semigroup | $N$ | $D^*_N$ | $\|m_1\|$ | $\|m_2\|$ | $\|m_3\|$ | $W_1(\mu, T_{2*}\mu)$ | $W_1(\mu, T_{3*}\mu)$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2D Furst sqrt(2) (400)` | `400` | `0.031126` | `0.035653` | `0.028368` | `0.036444` | `0.008233` | `0.011134` |
| `2D Furst 1/6487 (400)` | `400` | `0.121833` | `0.077495` | `0.074518` | `0.072425` | `0.006489` | `0.005585` |
| `1D Free (3/2)^n*pi(400)` | `400` | `0.053014` | `0.061509` | `0.009453` | `0.009417` | `0.019045` | `0.019328` |
| `Collatz x0=703 (H=80)` | `80` | `0.150605` | `0.135311` | `0.072156` | `0.124067` | `0.025640` | `0.032055` |
| `Collatz x0=77031 (H=88)` | `88` | `0.111335` | `0.104388` | `0.060846` | `0.141726` | `0.036995` | `0.051298` |
| `Collatz x0=837799 (H=104)` | `104` | `0.092586` | `0.051192` | `0.109037` | `0.059570` | `0.023039` | `0.025470` |

**Where the Furstenberg Wall sits:**
- A 2D $\langle 2, 3 \rangle$ orbit directly satisfies $T_2$- and $T_3$-invariance ($W_1 \approx 0.008 - 0.011$ on `400` points).
- A 1D Collatz trace uses only **one coupled path** ($u_{t+1} = \{\tfrac{3}{2} u_t\}$ or $\{\tfrac{1}{2} u_t\}$ switched by parity carry $M_t$). Along finite natural climbs (`x0 = 837799`, `H = 104`), `D*_N = 0.092586` and `W_1` stay small only because the orbit behaves pseudo-uniformly; nothing in Furstenberg's theorem independently forbids a thin Cantor-like invariant measure under the **single 1D switched map** without first ruling out carry-locked Mahler $Z$-type synchronization.
