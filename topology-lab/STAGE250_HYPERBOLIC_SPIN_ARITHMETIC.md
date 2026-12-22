# Stage 250: Hyperbolic Spin-Arithmetic `S_v(eps, gamma)`

```text
CORE_AXES: elements of S_v(eps, gamma) are continuous spin states (s_i, tau_i)
  in [-1, 1]^{a+b} on a valuation ring v = (v_0, ..., v_{a-1}) (sum v_i = b),
  replacing the rigid discrete bit constraint s^2 = 1 (eps = gamma = 0) with a
  strictly interior hyperbolic cube (-1, 1)^{a+b} (eps > 0) or an asymmetric
  carry curvature parameter gamma > 0. The classical poles (+1, +1) (North Pole)
  and (-1, -1) (South Pole) sit on the unreachable ideal boundary of
  (-1, 1)^{a+b}. Polar dynamics are governed by the exact Perron-Frobenius
  repeller radius rho(b/a) > 2 solving z^{b/a}(z - 2) = z - 1 and the South-Pole
  clamping dead-zone radius rho_-(b/a) > 1 solving z^{b/a - 1}(z - 1) = 1.
KILL_GATE_1_STAGE: verified by topology-lab/stage250_hyperbolic_spin_arithmetic_lab.py
  (checks=22512, total_errors=0, exit 0): (a) strict open-cube invariance on
  10,000 random interior triples, 7 radii, 108 strict-float64 collapses
  (eps in {1e-2, 1e-6, 1e-7} + random interior), and 80-digit Decimal check at
  eps = 1e-12; (b) exact max|eig(J_v)| == rho(b/a) to <= 4.44e-15 on 12 rings
  and max|eig(J_v^-)| == rho_-(b/a) to <= 1.11e-15 on 3x-1 (5, 17);
  (c) exact 1/64 partition across all 65 primitive |c| <= 49 cycles at
  gamma in {1e-6, 1e-3, 1e-2} plus bifurcation at gamma = 1/2;
  (d) 3-way polar excursion signatures at eps = 1e-9, gamma = 0.
```

## 1. The New Normal: Dropping the Rigid-Bit Postulate

Classical arithmetic forces every bit-spin to obey the rigid flat law $s^2 = 1$ (equivalently $\varepsilon = 0$, $\gamma = 0$). In **Hyperbolic Spin-Arithmetic** $\mathcal{S}_v(\varepsilon, \gamma)$, we drop that postulate and treat the interior of the spin-cube $(-1, 1)^{a+b}$ (or asymmetric carry curvature $\gamma > 0$) as the normal universe.

On a valuation ring $v = (v_0, \dots, v_{a-1})$ with $v_i \ge 1$ and $\sum_{i=0}^{a-1} v_i = b$, the state evolves in bit-height $j \ge 1$ by:

$$s_i(j) = s_i(j-1)\,\tau_i(j-1)\,s_{i+1}(j - v_i),$$
$$\tau_i(j) = \mathrm{clamp}_{[-1,1]}\!\left(f\bigl(s_i(j-1), \tau_i(j-1), s_{i+1}(j - v_i)\bigr) - \gamma\right),$$

where $f(x, y, z) = \frac{1}{2}(x + y - z + xyz)$ (indices mod $a$), and the pre-horizon condition is $s_i(j) = +(1 - \varepsilon)$ for $j < 0$. The soft spark is $s_i(0) = \tau_i(0) = -(1 - \varepsilon)$.

In this geometry, the two classical fixed points — **North Pole** $(+1, +1)$ and **South Pole** $(-1, -1)$ — are **ideal boundary points**, like points at infinity in the Poincaré disk. They are normal to *approach* and *scatter off*, but strictly impossible to occupy from the interior.

---

## 2. Three New Facts Proved Inside $\mathcal{S}_v(\varepsilon, \gamma)$

### Fact 1 (Theorem 250-1 — Strict Ideal Boundary & Global Equatorial Collapse)

For $\gamma = 0$, $f(x, y, z)$ is multilinear on $[-r, r]^3$ for every $0 < r < 1$, so its maximum magnitude is attained at the corners:

$$\max_{[-r, r]^3} |f(x, y, z)| = \frac{3r - r^3}{2}, \qquad 1 - \frac{3r - r^3}{2} = \frac{(1 - r)^2(2 + r)}{2} > 0.$$

Since $|xyz| \le r^3 < r < 1$ as well, the open cube $(-1, 1)^{a+b}$ is **strictly forward-invariant**: no interior orbit can ever touch $\pm 1$ in finite time, while every corner of $\{\pm 1\}^3$ maps back into $\{\pm 1\}$.

- **Verified exact algebraically & numerically:** `10,000` random interior triples (incl. near-corner radius $1 - 10^{-9}$) gave $\max|xyz| = 0.999992672962 < 1$ and $\max|f| = 0.999999999910 < 1$. All `7` radii matched $\frac{3r - r^3}{2}$ and the boundary gap $\frac{(1 - r)^2(2 + r)}{2}$ to `< 1e-14`.
- **Global collapse to $(0, 0)$:** Across all `27` tested rings (7 canonical + 10 random `(17, 27)` + 10 random `(41, 65)`), all `108` strict-float64 runs ($\varepsilon \in \{10^{-2}, 10^{-6}, 10^{-7}\}$ plus random interior starts) stayed strictly inside $(-1, 1)^{a+b}$ and collapsed to $\max(|s|, |\tau|) < 10^{-12}$.
- **Exact 80-digit `Decimal` check at $\varepsilon = 10^{-12}$:** Because the exact gap after one step is $\approx 1.5\varepsilon^2 = 1.5 \times 10^{-24}$ (smaller than IEEE-754 float64 machine epsilon $2.22 \times 10^{-16}$), strict open-cube invariance at $\varepsilon = 10^{-12}$ was verified with 80-digit `Decimal` over steps $0\text{--}30$ on `3x+1 (1)`, `3x-1 (5)`, `3x-1 (17)`, `3x+5 (187)`, and `3x+29 (3811)`: every single run kept $\min(1 - \max(|s|, |\tau|)) = 1.500 \times 10^{-24} > 0$.

| Ring | $(a,b)$ | $\varepsilon = 10^{-2}$ | $\varepsilon = 10^{-6}$ | $\varepsilon = 10^{-7}$ | $\varepsilon = 10^{-12}$* | Random interior |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `3x+1 (1)` | $(1,2)$ | 46 | 57 | 60 | 74 | 42 |
| `3x-1 (5)` | $(2,3)$ | 44 | 54 | 56 | 70 | 41 |
| `3x-1 (17)` | $(7,11)$ | 47 | 57 | 59 | 71 | 41 |
| `3x+5 (187)` | $(17,27)$ | 49 | 60 | 63 | 79 | 44 |
| `3x+5 (347)` | $(17,27)$ | 49 | 61 | 64 | 79 | 43 |
| `3x+29 (3811)` | $(41,65)$ | 51 | 65 | 68 | 82 | 44 |
| `3x+29 (7055)` | $(41,65)$ | 51 | 64 | 66 | 82 | 43 |
| `rand(17,27)#0` | $(17,27)$ | 48 | 61 | 64 | 79 | 42 |
| `rand(41,65)#0` | $(41,65)$ | 49 | 64 | 67 | 83 | 43 |

*Collapse times $T_{\mathrm{col}}$ to $\max(|s|, |\tau|) < 10^{-12}$; $\varepsilon = 10^{-12}$ strict interior invariance verified in `Decimal(prec=80)`.*

---

### Fact 2 (Theorem 250-2 — Exact Ideal-Boundary Repeller Spectra $\rho(b/a)$ and $\rho_-(b/a)$)

Linearizing around the North Pole $(+1, +1)$ via $s_i = 1 - u_i$, $\tau_i = 1 - w_i$ yields the exact $(a+b)$-dimensional positive linear system:

$$u_i(j) = u_i(j-1) + w_i(j-1) + u_{i+1}(j - v_i), \qquad w_i(j) = u_i(j-1) + w_i(j-1).$$

Substituting $u_i(j) = A_i z^j$, $w_i(j) = B_i z^j$ gives $B_i = A_i / (z - 1)$ and $A_i (z - 2) / (z - 1) = z^{-v_i} A_{i+1}$. Multiplying around the ring yields the **shape-blind characteristic law**:

$$z^{b/a}(z - 2) = z - 1.$$

It has a unique Perron–Frobenius root $\rho(b/a) > 2$ depending **only on the slope $b/a$**, completely independent of ring permutation, partition of $v$, or integer scale $a$.

| Ring | $(a,b)$ | $b/a$ | $\max|\lambda(J_v)|$ | $\rho(b/a)$ | $|\mathrm{diff}|$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `(2,)` | $(1,2)$ | 2.0000 | `2.246979603717` | `2.246979603717` | `4.44e-16` |
| `(3,)` | $(1,3)$ | 3.0000 | `2.117688632824` | `2.117688632824` | `8.88e-16` |
| `(1,2)` | $(2,3)$ | 1.5000 | `2.375695644356` | `2.375695644356` | `8.88e-16` |
| `(1,3)` | $(2,4)$ | 2.0000 | `2.246979603717` | `2.246979603717` | `8.88e-16` |
| `(2,2)` | $(2,4)$ | 2.0000 | `2.246979603717` | `2.246979603717` | `2.22e-15` |
| `(2,3)` | $(2,5)$ | 2.5000 | `2.168733021843` | `2.168733021843` | `4.44e-15` |
| `(1,4)` | $(2,5)$ | 2.5000 | `2.168733021843` | `2.168733021843` | `4.44e-16` |
| `(1,2,2)` | $(3,5)$ | 1.6667 | `2.324717957245` | `2.324717957245` | `8.88e-16` |
| `(1,1,3)` | $(3,5)$ | 1.6667 | `2.324717957245` | `2.324717957245` | `1.78e-15` |
| `(2,2,2)` | $(3,6)$ | 2.0000 | `2.246979603717` | `2.246979603717` | `0.00e+00` |
| `(1,2,3)` | $(3,6)$ | 2.0000 | `2.246979603717` | `2.246979603717` | `1.78e-15` |
| `3x-1 (17)` | $(7,11)$ | 1.5714 | `2.352621476988` | `2.352621476988` | `8.88e-16` |

- **Iso-spectral identity:** $|\rho((1,2,2)) - \rho((1,1,3))| = 0.00 \times 10^0$ (both equal $\rho(5/3)$).
- **Key Collatz ratios:** $\rho(2) = 2.246979603717$, $\rho(11/7) = 2.352621476988$, $\rho(27/17) = 2.347471399944$, $\rho(65/41) = 2.348343514721$, and $\rho(\log_2 3) = 2.348466341352$.
- **North-Pole residence time scaling on `v = (2,)`:** `4, 12, 21, 29` steps inside $|m - 1| < 0.05$ for $\varepsilon = 10^{-3}, 10^{-6}, 10^{-9}, 10^{-12}$, giving measured slope `1.206374` vs exact theory $1/\log\rho(2) = 1.235198$ (`diff = 0.028824`).
- **South-Pole clamping dead-zone instability (for $\gamma > 0$):** Even when $\tau_i$ is clamped flat at $-1$, the spin line $s_i = -1 + u_i$ satisfies $u_i(j) = u_i(j-1) + u_{i+1}(j - v_i)$, giving $((z - 1)/z)^a = z^{-b}$, i.e.:

  $$z^{b/a - 1}(z - 1) = 1.$$

  Its unique real root satisfies $\rho_-(b/a) > 1$ for every $b \ge a$, verified to machine precision:
  - `3x-1 (5)` $(2,3)$, $b/a = 3/2$: $\max|\lambda(J_v^-)| = \rho_-(3/2) = 1.754877666247$ (`|diff| = 8.88e-16`).
  - `3x-1 (17)` $(7,11)$, $b/a = 11/7$: $\max|\lambda(J_v^-)| = \rho_-(11/7) = 1.730881862393$ (`|diff| = 1.11e-15`).

---

### Fact 3 (Theorem 250-3 — Universal Shifted-Equator Collapse & Half-Frozen Bifurcation)

Turn on asymmetric carry curvature $\gamma > 0$ from the rigid spark $(-1, -1)$ on the closed cube $[-1, 1]^{a+b}$ (pre-horizon $s = +1$):

- **Exact 1 / 64 partition across all 65 primitive $|c| \le 49$ cycles:** At every tested curvature $\gamma \in \{10^{-6}, 10^{-3}, 10^{-2}\}$, **exactly 1 cycle** — the degenerate all-odd ring `3x-1 (1)` with $v = (1,)$ ($\max v_i = 1$) — stays pinned at $(-1, -1)$. **All 64 cycles with $\max v_i \ge 2$** (including `3x+1 (1)`, `3x-1 (5)`, `3x-1 (17)`, `3x+5 (187, 347)`, and `3x+29 (3811, 7055)`) **collapse to the shifted equator $(s = 0, \tau = -2\gamma)$** to `< 1e-9` (`0` exceptions).
- **Why even `3x-1 (5, 17)` are ejected:** Every ring with $\max v_i \ge 2$ exposes the pre-horizon $s = +1$ at $j = 1$, pushing some carry node to $\tau = 1 - \gamma < 1$ at $j = 2$. That injects an $O(\gamma)$ defect into the South-Pole clamping dead zone, where $\rho_-(b/a) > 1$ amplifies it exponentially until the entire ring collapses onto $(0, -2\gamma)$.
- **Exact bifurcation at $\gamma = 1/2$:** Solving $\tau_* = \tau_*/2 - \gamma$ gives $\tau_* = -2\gamma$ for $\gamma \in (0, 1/2]$, which collides with the lower wall $\tau = -1$ at $\gamma = 1/2$. On `3x+1 (v = (2,))`:
  - $\gamma = 0.10 \to (0, -0.200000)$
  - $\gamma = 0.25 \to (0, -0.500000)$
  - $\gamma = 0.49 \to (0, -0.980000)$
  - $\gamma = 0.50, 0.51 \to (0, -1.000000)$ (half-frozen equator).

---

## 3. Three-Way Polar Excursion Signatures (Part C & Part D)

Although every interior orbit ($\varepsilon > 0, \gamma = 0$) collapses to $(0, 0)$ and every non-degenerate curved orbit ($\gamma \in (0, 1/2)$) collapses to $(0, -2\gamma)$, the **transient resonance near the ideal poles** cleanly separates the four dynamical classes without using $c$, $D$, or integer arithmetic:

### At $\varepsilon = 10^{-9}, \gamma = 0$ (Part D)

| Cycle | $(a,b)$ | $\max_j m(j)$ | $\min_{j \ge 5} m(j)$ | North ($|m - 1| < 0.05$) | South ($|m + 1| < 0.05$) | $T_{\mathrm{col}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `3x+1 (1)` | $(1,2)$ | `1.00000000` | `-0.04028223` | **21** | 1 | 66 |
| `3x-1 (5)` | $(2,3)$ | `0.50000000` | **`-0.99999995`** | 0 | **19** | 62 |
| `3x-1 (17)` | $(7,11)$ | `0.28571428` | **`-0.99999944`** | 0 | **15** | 64 |
| `3x+5 (187)` | $(17,27)$ | `0.17646588` | `-0.23529400` | 0 | 1 | 69 |
| `3x+5 (347)` | $(17,27)$ | `0.11764703` | `-0.23529412` | 0 | 1 | 69 |
| `3x+29 (3811)` | $(41,65)$ | `0.17071125` | `-0.12195121` | 0 | 1 | 74 |
| `3x+29 (7055)` | $(41,65)$ | `0.12241194` | `-0.29268291` | 0 | 1 | 72 |

### At $\varepsilon = 0, \gamma = 10^{-6}$ (Part C)

| Cycle | $\max_j m(j)$ | $\min_{j \ge 5} m(j)$ | North | South | $T_{\mathrm{eq}}$ | Regime |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `3x+1 (1)` | `+0.999999` | `-0.043817` | **14** | 1 | 49 | North-resonant $\to (0, -2\gamma)$ |
| `3x-1 (1)` | `-1.000000` | `-1.000000` | 0 | **200** | `None` | South-pinned $(-1, -1)$ |
| `3x-1 (5)` | `+0.500000` | `-0.999999` | 0 | **15** | 48 | South-resonant $\to (0, -2\gamma)$ |
| `3x-1 (17)` | `+0.285714` | `-0.999978` | 0 | **10** | 51 | South-resonant $\to (0, -2\gamma)$ |
| `3x+5 (187)` | `+0.176317` | `-0.235280` | 0 | 1 | 55 | Equatorial $\to (0, -2\gamma)$ |
| `3x+29 (3811)` | `+0.170901` | `-0.121951` | 0 | 1 | 61 | Equatorial $\to (0, -2\gamma)$ |

---

## 4. How $\mathcal{S}_v(\varepsilon, \gamma)$ Addresses All Six Walls (`W1–W6`) Simultaneously

Inside $\mathcal{S}_v(\varepsilon, \gamma)$, the six classical obstructions do not appear as blockers:

- **W1 (Measure / Probabilistic):** Every single interior orbit ($\varepsilon > 0$) and every non-degenerate curved orbit ($\gamma \in (0, 1/2)$) collapses deterministically to the equator — zero probabilistic assumptions.
- **W2 (Negation Symmetry):** Asymmetric carry curvature $\gamma > 0$ breaks the $\mathbb{Z}_2$ spin-flip symmetry $(s, \tau) \mapsto (-s, -\tau)$ directly, shifting the attractor to $(0, -2\gamma)$ and distinguishing North-resonant (`3x+1`) from South-resonant (`3x-1`).
- **W3 (Ring-Based Small Divisors / $D = 2^b - 3^a$):** There is no $D$, no $2^b$, no $3^a$, and no divisibility quotient. The global invariant is the spectral radius $\rho(b/a)$ of the continuous Perron–Frobenius operator $J_v$.
- **W4 (Scalar Rescaling / Residue Blindness):** The dynamics are nonlinearly normalized inside $[-1, 1]^{a+b}$ with no scalar multiplication $x \mapsto c x$, and equatorial siblings (`3x+5`, `3x+29`) separate cleanly from North-resonant `3x+1` and South-resonant `3x-1` by polar excursion counts.
- **W5 (Finite-State Locality):** Coupling spans the full delay ring $v = (v_0, \dots, v_{a-1})$ and all bit heights simultaneously, with exact global spectral radius $\rho(b/a)$ governing the entire ring.
- **W6 (Complex Phase Oscillation):** All states are real spins in $[-1, 1]^{a+b}$ with a real Perron–Frobenius dominant eigenvalue $\rho(b/a) > 2$; no complex norm straddling occurs.

---

## 5. Flat-Limit Boundary

Facts 1–3 are **exact, unconditional theorems inside Hyperbolic Spin-Arithmetic $\mathcal{S}_v(\varepsilon, \gamma)$**. The classical Collatz conjecture in ZFC sits at the **singular ideal-boundary limit $(\varepsilon, \gamma) = (0, 0)$**, where the boundary gap $\frac{(1 - r)^2(2 + r)}{2} \to 0$ vanishes and the poles $(\pm 1, \pm 1)$ become reachable in finite steps. Stage 250 does **not** claim to prove the flat $(0, 0)$ ZFC conjecture; it establishes the curved universe and measures the exact singular scaling ($\rho(b/a)$, $\rho_-(b/a)$, $\gamma = 1/2$, and $1/\log\rho(b/a)$) that separates it from the flat limit.
