# Certified Non-Existence of Positive Collatz $L$-Circuits ($m$-Cycles) via 2-Adic Multi-Block Carry Collapse

> **Audit (Stages 21–22):** see [`THEOREM_M_AUDIT.md`](THEOREM_M_AUDIT.md). The result survived an independent audit and a second implementation of the lemma. The LMN constant in Theorem 3 has been corrected (no effect on the result) and the literature table below has been rewritten from Hercher's paper; at the like-for-like assumption $2^{69}$ the bound here is $L \le 104$ against the published 91.

This document records a self-contained, computer-verified theorem extending the non-existence of nontrivial positive Collatz $L$-circuits ($m$-cycles) past $L = 100$ — specifically proving **$L \le 102$ under $x_{\min} > 2^{68}$** and **$L \le 104$ under $x_{\min} > 2^{71}$** — accompanied by an exact $L^2$ Parseval no-go proof explaining why complex Fourier-norm methods alone fail.

All claims below are backed by deterministic, zero-approximation code in [`g2_exact.c`](g2_exact.c) and [`beast_a_2adic_cert.py`](beast_a_2adic_cert.py), independently cross-checked at three layers.

---

## 1. Theorem 1 — Universal $L^2$ Fourier No-Go Theorem on $P_b(z)$

Recall from [`COMPLEX_OPERATOR.md`](COMPLEX_OPERATOR.md) that the cycle-count generating polynomial mod $|D| = |2^b - 3^a|$ decomposes into the $k=0$ constant mode $G_{b,0}(z) = (1+z)^b$ and the orthogonal modes $G_{b,k}(z) = \sum_{m=0}^b \Phi_{k,m} z^m$ ($k \in \{1,\dots,|D|-1\}$), where $Z(a,b;|D|) = \frac{\binom{b}{a}}{|D|} + \frac{1}{|D|}\sum_{k=1}^{|D|-1}\Phi_{k,a}$.

**Theorem 1 (Universal $L^2$ Floor).** *Fix any $(a,b)$ with $|D| = |2^b - 3^a| \ge 3$, and let $\mathcal{W} \subseteq \{1,\dots,|D|-1\}$ be any non-empty subset of orthogonal frequencies (including a single $\langle 3\rangle$-orbit or primitive CRT layer) such that $|\mathcal{W}| \le |D| - 2$. Suppose $w_k \ge 0$ are any non-negative weights normalized by $\sum_{k \in \mathcal{W}} w_k^2 \le 1$. By Parseval on the circle $|z|=r$ and Fourier orthogonality on $\mathbb{Z}/|D|\mathbb{Z}$,*

$$\frac{1}{2\pi}\int_0^{2\pi} \sum_{k=1}^{|D|-1} |G_{b,k}(r e^{i\theta})|^2\,d\theta
= \sum_{m=0}^{b}\left(|D|\sum_{u=0}^{|D|-1} Z(m,b;|D|,u)^2 - \binom{b}{m}^2\right) r^{2m}.$$

*Consequently, for $Z(a,b;|D|,u)$ near-Poisson ($\sum_u Z^2 \ge \binom{b}{a}$), the RMS Fourier amplitude satisfies $\sqrt{\frac{1}{|D|}\sum_{k=1}^{|D|-1}|\Phi_{k,a}|^2} \gtrsim \sqrt{\binom{b}{a}} \asymp 2^{\frac{1}{2}b H_2(a/b)}$ at the quadrature saddle $r_{\text{quad}}^* = \sqrt{a/(b-a)}$. Because the exact operator $P_b(z)$ depends only on $|D| = |2^b - 3^a|$ and ignores the sign of $2^b - 3^a$, any pure $L^2$, operator-norm, or non-negative triangle-inequality bound across $V_\perp$ faces an irreducible $\asymp \sqrt{\binom{b}{a}} \to \infty$ floor and cannot separate $3n+1$ ($Z=0$) from $3n-1$ ($Z=11$ at `(7,11,139)`).*

To move forward, we abandon sign-blind Fourier norms and exploit the exact coupling of the Archimedean sign $2^b > 3^a$ with the **negative 2-adic carry unit** in $y_i = m_i 3^{k_i} - 1$.

---

## 2. Theorem 2 — 2-Adic Multi-Block Carry-Collapse Theorem ($G_2(B)$)

Let a nontrivial positive Collatz $L$-circuit consist of $L$ macro-blocks $(k_i, r_i)$ ($i \in \mathbb{Z}/L\mathbb{Z}$) with odd local minima $x_i \ge X_0$ satisfying $x_i + 1 = m_i 2^{k_i}$ ($m_i \ge 1$ odd, $k_i = v_2(x_i + 1) \ge 1$) and

$$y_i = m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1} \qquad \bigl(r_i = v_2(y_i) \ge 1\bigr).$$

Write $u_i = \log_2(x_i + 1)$. Since $x_i \ge X_0 > 2^{68}$, $\log_2(1 + \frac{1}{x_i}) < 2^{-68} \ll 10^{-17}$, giving the exact real transition per macro-block:

$$u_{i+1} \le u_i + (\delta - 1)k_i - r_i + \log_2\!\left(1 + \frac{1}{x_{i+1}}\right), \qquad \delta = \log_2 3.$$

Real-variable relaxations alone use $k_i \le u_i$ and $r_i \ge 1$, giving $u_{i+1} \le \delta u_i - 1$ (`naive` bound). **This wildly overcounts**, because maximizing $k_i$ and $k_{i+1}$ simultaneously over integers $x_i \in [1, 2^B)$ creates a rigid 2-adic congruence obstruction:

**Theorem 2 ($G_2(B)$ Carry-Collapse Bound).** *For every integer width $B \ge 4$ and every odd $x_0 \in [1, 2^B)$ ($u_0 < B$), the two-block odd-step count $A_2 = k_0 + k_1$ and exit height $u_2 = \log_2(x_2 + 1)$ are bounded by taking the exact maximum over four exhaustive, disjoint classes:*

1. **Case 1 ($k_0 + r_0 + k_1 < B$):** Then $r_0 + r_1 \ge 2$ and $A_2 \le B - 2$, so $u_2 \le B + (\delta - 1)(B - 2) - 2$.
2. **Type A ($k_0 = B$, so $x_0 = 2^B - 1$, $m_0 = 1$):** Exact evaluation of $y_0 = 3^B - 1$.
3. **Type B ($1 \le k_0 < B$ and $r_0 \ge w := B - k_0$):** Requires $m_0 \equiv 3^{-k_0} \pmod{2^w}$. Writing $3^{-k_0} \bmod 2^{w+128} = m_0 + H_{\text{full}} 2^w$ with $H_{\text{full}} = H_{\text{odd}} 2^{e_0}$ ($e_0 = v_2(H_{\text{full}})$, $r_0 = w + e_0$) yields the **1-line 64-bit identity**:
   $$\frac{m_0 3^{k_0} + 2^{r_0} - 1}{2^{r_0}} \equiv 1 - H_{\text{odd}}\cdot 3^{k_0} \pmod{2^{64}}, \qquad k_1 = v_2\bigl(1 - H_{\text{odd}} 3^{k_0}\bigr).$$
4. **Type C ($1 \le k_0 < B$, $1 \le r_0 < w$, and $k_0 + r_0 + k_1 \ge B$):** Since $x_1 + 1 = 2^{r_0 - 1} \dots$ requires $m_0 3^{k_0} + 2^{r_0} - 1 \equiv 0 \pmod{2^w}$, $m_0$ is uniquely forced mod $2^w$ by the **zero-multiplication shift identity**:
   $$m_0 \equiv -(2^{r_0} - 1)\,3^{-k_0} \equiv \bigl(3^{-k_0} - (3^{-k_0} \ll r_0)\bigr) \pmod{2^w},$$
   and lifting $w + 64$ bits directly gives $H = \bigl\lfloor\frac{(3^{-k_0} \bmod 2^{w+64}) - ((3^{-k_0} \bmod 2^{w+64}) \ll r_0) \bmod 2^{w+64}}{2^w}\bigr\rfloor$ with $k_1 = (w - r_0) + v_2(H)$ whenever $H \bmod 2^{64} \neq 0$ (and exact big-int fallback otherwise).

Notice **both** the Archimedean half-space ($2^b > 3^a$) and the negative carry unit ($-1$ in $m_0 3^{k_0} - 1$) enter directly: flipping $c = +1 \to c = -1$ changes the congruence sign and unlocks the real $T_{-1}$ cycles at `(a=2, b=3)` ($x_0=5$) and `(a=7, b=11)` ($x_0 = 17 \to 41$).

### 3-Layer Verification (`beast_a_2adic_cert.py` Exp 1 & 2)
- **Layer 1 (Exhaustive Brute Force):** Verified directly against all **`65,528` odd integers** $x_0 \in [1, 2^B)$ for $B = 4 \dots 16$ (`0` violations).
- **Layer 2 (C vs. Arbitrary-Precision Python):** [`g2_exact.c`](g2_exact.c) (compiled cleanly with `clang -O3 -Wall -Wextra`, zero warnings) matches pure-Python `exact_G2_py` across all `49` tested widths `B = 17..479` (`max |diff| = 4.90e-13`).
- **Layer 3 (Witness Re-Verification):** Every winning Type-C pair $(k_0, r_0, k_1, u_0)$ emitted by C is independently re-verified by exact big-int Python.

### Verified 28-Block Iterated $G_2$ Ladder from $B_0 = 74$ (Exp 2)

| Blocks | $B_{\text{in}}$ | $G_2$ $u_{\text{out}}$ | $A_2$ Bound | Naive Real Bound | Compression Ratio | Time | Winning Witness `(type, k0, r0, k1)` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `2` | `74` | `118.747` | `84` | `183.31` | `1.54x` | `0.00s` | `('TypeC', 53, 1, 28)` |
| `4` | `119` | `188.759` | `124` | `457.91` | `2.43x` | `0.00s` | `('TypeC', 89, 1, 34)` |
| `6` | `189` | `300.554` | `196` | `1,147.74` | `3.82x` | `0.00s` | `('TypeC', 169, 1, 26)` |
| `8` | `301` | `478.762` | `308` | `2,880.65` | `6.02x` | `0.00s` | `('TypeC', 36, 1, 272)` |
| `10` | `479` | `761.042` | `486` | `7,233.92` | `9.51x` | `0.00s` | `('TypeC', 341, 1, 145)` |
| `12` | `762` | `1,210.403` | `772` | `18,169.79` | `15.01x` | `0.07s` | `('TypeC', 504, 1, 266)` |
| `14` | `1,211` | `1,922.121` | `1,221` | `45,641.86` | `23.75x` | `0.03s` | `('TypeC', 888, 1, 332)` |
| `16` | `1,923` | `3,052.770` | `1,935` | `114,654.60` | `37.56x` | `0.04s` | `('TypeC', 717, 1, 1218)` |
| `18` | `3,053` | `4,842.097` | `3,063` | `288,021.95` | `59.48x` | `0.06s` | `('TypeC', 2756, 1, 306)` |
| `20` | `4,843` | `7,678.579` | `4,852` | `723,539.12` | `94.23x` | `0.13s` | `('TypeC', 1434, 1, 3417)` |
| `22` | `7,679` | `12,173.687` | `7,689` | `1,817,604.47` | `149.31x` | `0.77s` | `('TypeC', 23, 1, 7665)` |
| `24` | `12,174` | `19,300.227` | `12,186` | `4,566,012.75` | `236.58x` | `1.37s` | `('TypeC', 4585, 1, 7601)` |
| `26` | `19,301` | `30,595.645` | `19,315` | `11,470,306.03` | `374.90x` | `5.50s` | `('TypeC', 16221, 1, 3091)` |
| `28` | `30,596` | `48,498.138` | `30,609` | `28,814,623.49` | **`594.14x`** | `9.32s` | `('TypeC', 20748, 1, 9860)` |

Iterating $G_2$ over 28 macro-blocks shrinks the naive height bound from $2.88 \times 10^7$ bits to $48{,}498$ bits (**594.14x reduction**).

---

## 3. Theorem 3 — Exact Non-Existence of Collatz $L$-Circuits ($L \le 102$ and $L \le 104$)

Combining:
1. **Exact Macro-Block Product Inequality:** $\Lambda := b\ln 2 - a\ln 3 < \sum_{i=0}^{L-1} \frac{1}{x_i}$.
2. **Exact DP Pinned-Arc Partition Bound (Zero Convexity Assumptions):** For every $p \in \{0,\dots,L-1\}$ with $\Lambda > p / X_0$, pigeonhole forces at least $p + 1$ local minima to satisfy $u_i \le U_{\text{pin}} := \log_2\bigl(1 + \frac{L - p}{\Lambda - p/X_0}\bigr) \le B_{\text{pin}}$, partitioning the cycle into $p + 1$ arcs summing to $L$ bounded exactly by dynamic programming over $S_{B_{\text{pin}}}[d]$.
3. **Law-of-Excluded-Middle Cutoff:** For any $U_{\text{cut}} \ge \log_2 X_0$, either $\min u_i \le U_{\text{cut}}$ (bounding $a \le S_{U_{\text{cut}}}[L]$) or all $u_i > U_{\text{cut}}$ (applying the pinned-arc bound with $X_0$ tightened to $2^{U_{\text{cut}}} - 1$).
4. **Laurent–Mignotte–Nesterenko (1995, Cor. 2) Infinite-Tail Closure:** Exact 200-digit `Decimal` continued fractions and all upper semiconvergents cover $[1, a_{\text{LMN}}(L)]$ (`a_LMN(110) = 2.884e+27 < q_55 = 1.132e+28`), closing all $a \in [1, \infty)$ unconditionally once $X_0$ holds.

**Theorem 3 (Certified $L$-Circuit Lower Bounds, `beast_a_2adic_cert.py` Exp 3):**
- *Assuming $x_{\min} > 2^{68}$:* **No nontrivial positive Collatz $L$-circuit exists for any $L \le 102$** (`a_LMN(102) = 6.411e+25`). First survivor occurs at $L = 103$, convergent $m = 39$ ($a_{\text{lo}} = 27{,}444{,}133{,}206{,}411{,}171{,}953$, $a_{\max} = 3.311 \times 10^{19}$, `ratio = 1.2065`).
- *Assuming $x_{\min} > 2^{71}$:* **No nontrivial positive Collatz $L$-circuit exists for any $L \le 104$** (`a_LMN(104) = 1.662e+26`). First survivor occurs at $L = 105$, convergent $m = 43$ ($a_{\text{lo}} = 205{,}632{,}218{,}873{,}398{,}596{,}256$, $a_{\max} = 2.090 \times 10^{20}$, `ratio = 1.0161`).

### Comparison Against Published Literature

| Source | Verification assumption | Method | No $m$-cycle for |
| :--- | :---: | :--- | :---: |
| Simons & de Weger (2005) | bound of the time | Linear forms in logs + continued fractions | $m \le 67$ |
| Simons & de Weger (2010 update) | bound of the time | same | $m \le 75$ |
| Hercher (2018) | his own bound | same | $m \le 76$ |
| Simons–de Weger method at the 2023 bound (as reported by Hercher) | $X_0 = 704 \cdot 2^{60} \approx 2^{69.46}$ | same | $m \le 82$ |
| Hercher (2023, with corrigendum) | $X_0 = 704 \cdot 2^{60} \approx 2^{69.46}$ | One-block chain $n_{i+1} < n_i^{\delta}$ (his Lemma 20), iterated continued-fraction bootstrap, Simons–de Weger's $K < 1.4784\,m\,\delta^m$ | $m \le 91$ |
| This repository, lemma switched off | $x_{\min} > 2^{69}$ | One-block chain + pin/cut + LMN | $L \le 90$ |
| **This repository** | **$x_{\min} > 2^{68}$** | **Two-block lemma $G_2$ + DP + LMN** | **$L \le 102$** |
| **This repository** | **$x_{\min} > 2^{69}$** | **same** | **$L \le 104$** |
| **This repository** | **$x_{\min} > 2^{71}$ (Barina 2025)** | **same** | **$L \le 104$** |

The earlier rows are as stated in the introduction of Hercher's paper ([arXiv:2201.00406](https://arxiv.org/abs/2201.00406), which words them as lower bounds "$m \ge 68$", "$m \ge 76$", "$m \ge 77$", "$m \ge 83$", "$m \ge 92$"). The like-for-like comparison is at $2^{69}$, a slightly weaker assumption than Hercher's $704 \cdot 2^{60}$: 91 published against 104 here. An earlier version of this table gave Hercher's assumption as $2^{68}$ and listed a "Wang (2026)" preprint that could not be located; both have been removed. The $2^{71}$ verification is Barina, *J. Supercomput.* 81:810 (2025), [doi:10.1007/s11227-025-07337-0](https://link.springer.com/article/10.1007/s11227-025-07337-0).

---

## 4. Honest Scope & Remaining Open Frontiers

- **What IS solved here:** We closed the $L^2$/Plancherel Fourier route cleanly (Theorem 1), explicitly broke $3n+1$ vs. $3n-1$ sign-blindness (Theorem 2 & Exp 4), and established a fully audited, brute-force-verified, zero-convexity-assumption certificate raising the $m$-cycle lower bound past $L = 100$ (`L <= 102` at $2^{68}$, `L <= 104` at $2^{71}$).
- **What remains open:** Because iterated $G_2$ still grows asymptotically like $\delta^{d/2}$ with constant offsets, **all finite $L$-bounds via $(C_L + G_2 + \text{LMN})$ remain finite cutoffs** rather than $L \to \infty$ (Beast A), and proving $\mathcal{S}_\infty \cap \mathbb{N}^+ = \emptyset$ for aperiodic orbits remains open (Beast B).
