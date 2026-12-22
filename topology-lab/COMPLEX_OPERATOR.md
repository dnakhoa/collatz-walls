# Complex Unitary Transfer Operator & Plancherel Analysis of Beast A

This document records the complex-analytic, spectral, and harmonic formulation of Beast A's cycle divisibility equation, consolidating verified results from [`complex_transfer.py`](complex_transfer.py) and [`complex_spectral.py`](complex_spectral.py).

---

## 1. Exact Unitary Transfer Operator & Cauchy Contour Formulation

For an odd cycle parity vector $\vec{p} \in \{0,1\}^b$ with Hamming weight $a = |\vec{p}|$ (positions $0 \le d_0 < d_1 < \dots < d_{a-1} < b$) and $D = 2^b - 3^a$, Beast A's integer cycle condition requires $|D| \mid N(\vec{p})$, where

$$N(\vec{p}) = \sum_{m=0}^{a-1} 2^{d_m} 3^{a-1-m}.$$

Because $3 \nmid |D|$ for all $a, b \ge 1$, multiplication by $3 \bmod |D|$ defines a unitary permutation operator $S_3$ on $\ell^2(\mathbb{Z}/|D|\mathbb{Z})$ via $(S_3 v)_k = v_{3k \bmod |D|}$, and each bit position $j \in \{0, \dots, b-1\}$ defines a unitary diagonal phase operator

$$(\Omega_j v)_k = \zeta_{|D|}^{k \cdot 2^j} v_k, \qquad \zeta_{|D|} = e^{2\pi i / |D|}.$$

Introducing a complex fugacity $z \in \mathbb{C}$ to weight Hamming weight $m = |\vec{p}|$ by $z^m$, define the non-commuting transfer matrix product

$$P_b(z) = \prod_{j=b-1}^{0} \bigl(I + z\,\Omega_j S_3\bigr), \qquad \vec{G}_b(z) = P_b(z)\vec{1}.$$

Expanding the ordered product yields the exact Fourier mode generating function:

$$G_{b,k}(z) = \sum_{\vec{p} \in \{0,1\}^b} z^{|\vec{p}|}\,\zeta_{|D|}^{k N(\vec{p})} = \sum_{m=0}^{b} \Phi_{k,m}\,z^m, \qquad \Phi_{k,m} = \sum_{|\vec{p}|=m} \zeta_{|D|}^{k N(\vec{p})}.$$

Averaging over all $|D|$ characters recovers the exact integer cycle-count generating polynomial:

$$f_{b,D}(z) = \frac{1}{|D|}\sum_{k=0}^{|D|-1} G_{b,k}(z) = \sum_{m=0}^{b} Z(m, b; |D|)\,z^m,$$

where $Z(m, b; |D|) = \#\{\vec{p} \in \{0,1\}^b : |\vec{p}| = m,\, N(\vec{p}) \equiv 0 \pmod{|D|}\}$. Decomposing $\ell^2(\mathbb{Z}/|D|\mathbb{Z}) = V_0 \oplus V_\perp$ into the $k=0$ trivial mode ($G_{b,0}(z) = (1+z)^b$) and the $(|D|-1)$-dimensional orthogonal complement $V_\perp = \{k \neq 0\}$ gives Cauchy's contour identity on any radius $r > 0$:

$$Z(a,b;|D|) = \frac{1}{2\pi i}\oint_{|z|=r} \frac{f_{b,D}(z)}{z^{a+1}}\,dz = \frac{\binom{b}{a}}{|D|} + \frac{S_\perp}{|D|}, \qquad S_\perp = \sum_{k=1}^{|D|-1} \Phi_{k,a}.$$

---

## 2. Verified Contour Recovery, Spectral Gap & Markov Witnesses (`complex_transfer.py`)

Evaluated across small cycles and early $\log_2 3$ convergents (`complex_transfer.py`, runtime `3.358s`):

| Case `(a, b, \|D\|)` | `Z_Cauchy` (`< 1e-6` err) | Main $\binom{b}{a}/|D|$ | $S_\perp / |D|$ | $\max_k |\Phi_{k,a}|$ | $\eta_{\max}$ | $\mathrm{RMS}_\perp$ vs $\sqrt{\binom{b}{a}}$ | $E/C$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `(1, 2, 1)` | `2` | — | — | — | — | — | — |
| `(2, 3, 1)` | `3` | — | — | — | — | — | — |
| `(3, 5, 5)` | `0` | — | — | `4.09` | `0.6115` | `3.16` vs `3.16` | `2.8000` |
| `(5, 8, 13)` | `0` | — | — | `12.07` | `0.6188` | `6.96` vs `7.48` | `5.1071` |
| `(7, 11, 139)` | `11` | `2.3741` | `+8.6259` | `51.09` | `0.6783` | `16.99` vs `18.17` | `3.2424` |
| `(8, 13, 1631)` | `0` | `0.7891` | — | `232.31` | `0.7609` | `33.32` vs `35.87` | `1.6511` |
| `(10, 16, 6487)` | `0` | `1.2345` | — | `1166.17` | `0.7856` | `90.19` vs `89.49` | `2.2500` |

### Saddle Spectral Gap & Real-Axis Markov Witness

At the $k=0$ saddle radius $r^* = a/(b-a)$, $G_{b,0}(r^*) = (1+r^*)^b$ grows with Lyapunov exponent $\lambda_0 = \ln(1+r^*)$, whereas $\vec{G}_\perp(r^*)$ grows at the depressed Pythagorean rate $\lambda_\perp = \frac{1}{b}\ln\frac{\|\vec{G}_\perp(r^*)\|_2}{\sqrt{|D|-1}}$:

| Case `(a, b, \|D\|)` | $r^*$ | $\lambda_0 = \ln(1+r^*)$ | $\lambda_\perp$ | $\Delta\lambda = \lambda_0 - \lambda_\perp$ | $\frac{\|\vec{G}_\perp(r^*)\|_2}{\sqrt{|D|}\,(r^*)^a}$ | $\min_{r>0}\frac{f_{b,D}(r)-1}{r^a}$ (Markov) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `(3, 5, 5)` | `1.5000` | `0.91629` | `0.54079` | `+0.37550` | `3.96` | — |
| `(5, 8, 13)` | `1.6667` | `0.98083` | `0.59524` | `+0.38559` | `8.74` | `13.54` |
| `(7, 11, 139)` | `1.7500` | `1.01160` | `0.69469` | `+0.31691` | `41.29` | `15.17` |
| `(8, 13, 1631)` | `1.6000` | `0.95551` | `0.63553` | `+0.31998` | `90.16` | **`0.44`** (`< 1` certifies $Z=0$) |
| `(10, 16, 6487)` | `1.6667` | `0.98083` | `0.66646` | `+0.31437` | `258.53` | `7.66` |

Because all coefficients $c_m = Z(m, b; |D|) \ge 0$ and $c_0 = 1$, for any $r > 0$,

$$Z(a, b; |D|) \le \frac{f_{b,D}(r) - 1}{r^a}.$$

At `(8, 13, 1631)`, this single real-axis matrix evaluation drops to `0.44 < 1.0`, deterministically certifying $Z(8, 13; 1631) = 0$. At `(10, 16, 6487)`, however, non-trivial $u=0$ hits at nearby weights $m \in \{6, 8, 9, 12\}$ keep $\min_{r>0}(f_{16,6487}(r)-1)/r^{10} = 7.66 > 1$.

---

## 3. Full Generating Polynomials & Lee–Yang Zeros (`complex_spectral.py`, Exp 1)

Exact integer DP gives the full polynomials $f_{b,D}(z) = \sum_{m=0}^b c_m z^m$, with $c_0 = 1$ always (the empty subset gives $N(\emptyset) = 0$) and Aberth–Ehrlich root finding solving all complex roots to scaled residual $\le 2.93 \times 10^{-16}$:

| Case `(a, b, \|D\|)` | `c_0` | `c_a` | `deg` | `sum(c_m)` | `min\|z\|` | `max\|z\|` | `\|z\|<1` | `min\|z-r*\|` | `max_res` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `(3, 5, 5)` | `1` | `0` | `4` | `8` | `0.5774` | `1.0000` | `2` | `1.6073` | `6.25e-17` |
| `(5, 8, 13)` | `1` | `0` | `8` | `18` | `0.4777` | `1.8245` | `4` | `1.3785` | `1.06e-16` |
| `(7, 11, 139)` | `1` | `11` | `8` | `19` | `0.6472` | `10.7468` | `7` | `1.2241` | `2.93e-16` |
| `(8, 13, 1631)` | `1` | `0` | `6` | `5` | `0.7937` | `0.7937` | `6` | `0.9952` | `2.78e-16` |
| `(10, 16, 6487)` | `1` | `0` | `12` | `13` | `0.7200` | `1.2575` | `6` | `1.0094` | `1.78e-16` |

Exact coefficient vectors `c_0 .. c_b`:
- `(3, 5, 5)`: `[1, 0, 4, 0, 3, 0]`
- `(5, 8, 13)`: `[1, 0, 0, 6, 9, 0, 1, 0, 1]`
- `(7, 11, 139)`: `[1, 0, 0, 0, 0, 3, 3, 11, 1, 0, 0, 0]` (sharp spike `c_7 = 11` matching `Z_Cauchy = 11`)
- `(8, 13, 1631)`: `[1, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0]` ($1 + 4z^6$, so all 6 roots lie on $|z| = 4^{-1/6} = 0.7937$)
- `(10, 16, 6487)`: `[1, 0, 0, 0, 0, 0, 7, 0, 1, 2, 0, 0, 2, 0, 0, 0, 0]`

Because $c_m \ge 0$ for all $m$ and $c_0 = 1$, no Lee–Yang zero can lie on $\mathbb{R}_{>0}$, keeping $z = r^*$ bounded away from zeros (`min|z - r*| >= 0.9952`).

---

## 4. Exact Plancherel Circle-Average Proof & the $L^2$ Floor (Exp 2)

### Proof of the Circle-Average Identity and $\lambda_\perp \approx \frac{1}{2}\ln(1+r^2)$

Integrate $|G_{b,k}(r e^{i\theta})|^2$ around $|z| = r$ and sum over $k = 1, \dots, |D|-1$. By Parseval on the circle followed by Fourier orthogonality on $\mathbb{Z}/|D|\mathbb{Z}$,

$$\frac{1}{2\pi}\int_0^{2\pi} \sum_{k=1}^{|D|-1} |G_{b,k}(r e^{i\theta})|^2\,d\theta
= \sum_{m=0}^{b}\left(|D|\sum_{u=0}^{|D|-1} Z(m,b;|D|,u)^2 - \binom{b}{m}^2\right) r^{2m}.$$

When $N(\vec{p}) \bmod |D|$ exhibits near-Poisson residue statistics, $\sum_u Z(m,b;|D|,u)^2 \approx \binom{b}{m} + \frac{\binom{b}{m}^2}{|D|}$, reducing the inner bracket to $|D|\binom{b}{m}$ and the circle average to $(|D|-1)(1+r^2)^b$. Taking $\frac{1}{2b}\ln(\text{avg}/(|D|-1))$ gives the Pythagorean exponent directly:

$$\lambda_{\text{Plancherel}}(r) = \frac{1}{2b}\ln\!\left(\frac{1}{|D|-1}\sum_{k=1}^{|D|-1} \frac{1}{2\pi}\int_0^{2\pi} |G_{b,k}(r e^{i\theta})|^2\,d\theta\right) \approx \frac{1}{2}\ln(1+r^2).$$

Moreover, applying Cauchy's coefficient inequality and Cauchy–Schwarz across $k \in V_\perp$ yields an $L^2$ upper bound whose scaling is minimized at the **quadrature saddle** $r_{\text{quad}}^* = \sqrt{a/(b-a)}$:

$$\frac{(1 + (r_{\text{quad}}^*)^2)^{b/2}}{(r_{\text{quad}}^*)^a} = 2^{\frac{1}{2} b H_2(a/b)} \approx \sqrt{\binom{b}{a}},$$

verified to machine precision (`rel_err <= 8.58e-16`) in `complex_spectral.py`:

| Case `(a, b, \|D\|)` | Saddle | `r` | `rel_err` | $\lambda_{\text{Plan}}$ | $\frac{1}{2}\ln(1+r^2)$ | `L2_bnd` | $2^{\frac{1}{2}b H_2(a/b)}$ | $\|S_\perp\|/|D|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `(3, 5, 5)` | `r*` | `1.5000` | `1.20e-16` | `0.61579` | `0.58933` | `5.15` | `5.38` | `2.0000` |
| `(3, 5, 5)` | `r_quad` | `1.2247` | `1.25e-16` | `0.47326` | `0.45815` | `4.64` | `5.38` | `2.0000` |
| `(5, 8, 13)` | `r*` | `1.6667` | `5.93e-16` | `0.67511` | `0.66457` | `15.91` | `14.10` | `4.3077` |
| `(5, 8, 13)` | `r_quad` | `1.2910` | `5.02e-16` | `0.48685` | `0.49041` | `12.65` | `14.10` | `4.3077` |
| `(7, 11, 139)` | `r*` | `1.7500` | `0.00e+00` | `0.69590` | `0.70090` | `41.70` | `36.79` | `8.6259` |
| `(7, 11, 139)` | `r_quad` | `1.3229` | `2.33e-16` | `0.49854` | `0.50580` | `33.72` | `36.79` | `8.6259` |
| `(8, 13, 1631)` | `r*` | `1.6000` | `8.58e-16` | `0.63188` | `0.63488` | `85.95` | `76.01` | `0.7891` |
| `(8, 13, 1631)` | `r_quad` | `1.2649` | `3.28e-16` | `0.47367` | `0.47776` | `72.03` | `76.01` | `0.7891` |

This explains both phenomena from [`complex_transfer.py`](complex_transfer.py): why $\lambda_\perp$ sits cleanly on $\frac{1}{2}\ln(1+r^2)$, and why any pure $L^2$/Plancherel bound on $|\Phi_{k,a}|$ hits an irreducible floor of size $\asymp 2^{\frac{1}{2}b H_2(a/b)}$.

---

## 5. Invariant $\langle 3 \rangle$-Orbits, CRT Layers & Operator Norms (Exp 3 & 4)

Because $S_3$ acts by $k \mapsto 3k \bmod |D|$ and $\Omega_j$ is diagonal, each multiplicative $\langle 3 \rangle$-orbit $\mathcal{O} \subset \{1, \dots, |D|-1\}$ is **strictly invariant** under every factor $I + z\,\Omega_j S_3$, splitting $P_b(z)|_{V_\perp}$ into block-diagonal $L \times L$ matrices $P_b(z)|_{\mathcal{O}}$ with orbit contributions $c_{\mathcal{O}} = \frac{1}{|D|}\sum_{k \in \mathcal{O}} \Phi_{k,a}$ summing exactly (`< 1e-6`) to $S_\perp/|D|$.

### CRT Factorization Contrast on Composite Convergents

- **`(5, 8, 13)`**: `4` orbits of length `3` (`ord_13(3) = 3`), each contributing identically `c_O = -1.0769` despite differing `RMS|Phi|` (`5.99` vs `7.82`).
- **`(7, 11, 139)`**: `139` is prime with primitive root `3` (`1` orbit of length `138`), accumulating `c_O = +8.6259` to create `Z = 11`.
- **`(8, 13, 1631 = 7 * 233)`**: `main = +0.7891` is already canceled by the **`mod 233` (`7|k`) layer** (`232` freqs, `1` orbit, `sum c_O = -0.7891`), while `mod 7` (`+0.0478`) and `primitive mod 1631` (`-0.0478`) cancel each other.
- **`(10, 16, 6487 = 13 * 499)`**: `main = +1.2345`, `mod 13` adds `+0.0802` (`12` freqs, `4` orbits), and `mod 499` adds **`+3.0732`** (`498` freqs, `3` orbits) — meaning $\bmod\,499$ still has many cycle congruences — and ONLY the **`primitive mod 6487` layer** (`5976` freqs, `12` orbits of length `498`) contributes **`-4.3879`** to force $Z = 0$.

### Exact $L \times L$ Orbit Operator Norms $\|P_b(r^*)|_{\mathcal{O}}\|_{\text{op}}$ (`L <= 80`)

Verified to `< 1e-9` consistency (`M @ 1 == G_b(r*)[orbit]`):

| Case `(a, b, \|D\|)` | `rep` | `L` | $\|M\|_{\text{op}}$ | $\lambda_{\text{op}} = \frac{1}{b}\ln\|M\|_{\text{op}}$ | $\lambda_0 - \lambda_{\text{op}}$ | $\lambda_{\text{op}} - \lambda_{\text{Pyth}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `(3, 5, 5)` | `1` | `4` | `41.3997` | `0.74465` | `+0.17164` | `+0.15533` |
| `(5, 8, 13)` | `1` | `3` | `295.8414` | `0.71123` | `+0.26960` | `+0.04666` |
| `(5, 8, 13)` | `2` | `3` | `252.4593` | `0.69141` | `+0.28942` | `+0.02684` |
| `(5, 8, 13)` | `4` | `3` | `295.8414` | `0.71123` | `+0.26960` | `+0.04666` |
| `(5, 8, 13)` | `7` | `3` | `252.4593` | `0.69141` | `+0.28942` | `+0.02684` |
| `(7, 11, 139)` | — | `138` | *(skipped, `L > 80`)* | — | — | — |
| `(8, 13, 1631)` | `233` | `6` | `2607.6101` | `0.60509` | `+0.35042` | **`-0.02979`** |

On the `mod 7` invariant block of `|D|=1631`, the exact block operator norm exponent $\lambda_{\text{op}} = 0.60509$ drops even below the Pythagorean value $\lambda_{\text{Pyth}} = 0.63488$.

---

## 6. Remaining Analytic Gap

1. **The Triangle-Inequality / Plancherel $L^2$ Floor:** Any proof that bounds $|S_\perp|$ via $\sum_{k=1}^{|D|-1} |\Phi_{k,a}|$ or individual circle averages on $V_\perp$ faces the exact Plancherel floor $\sim 2^{\frac{1}{2} b H_2(a/b)} \approx \sqrt{\binom{b}{a}} \gg 1$ whenever $|D| \asymp 2^b$ or smaller. Thus proving $Z(a,b;|D|) = 0$ analytically from $P_b(z)$ requires bounding the **signed/phase-coherent cancellation** $\sum_{k=1}^{|D|-1} \Phi_{k,a}$ across $k$, rather than $\sum_k |\Phi_{k,a}|$.
2. **Primitive vs. Prime-Factor Obstruction:** As `(10, 16, 6487)` proves, survival or annihilation is not always inherited from proper prime factors $p \mid |D|$; cancellation can live purely inside primitive $\langle 3 \rangle$-orbits modulo $|D|$.
3. **Positive-Coefficient Markov Condition:** Single real-axis evaluations $(f_{b,D}(r)-1)/r^a < 1$ certify $Z(a,b;|D|) = 0$ cleanly when nearby Hamming weights also vanish (`(8, 13, 1631) -> 0.44`), but cannot by themselves separate $m=a$ from nonzero $u=0$ hits at nearby $m \neq a$ (`(10, 16, 6487) -> 7.66`).
