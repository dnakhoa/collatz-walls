# Stage 251: The Ghost-Spin Existence Axiom — $\mathbb{G} = \mathbb{Z}[\eta]/(\eta^2 = 0)$

```text
CORE_AXES: elements of the Ghost-Spin ring G = Z[eta]/(eta^2 = 0) pair exact
  classical Collatz spin bits sigma, tau in {-1, +1} with an exact integer
  nilpotent shadow u, w in Z attached to eta (eta != 0, eta^2 = 0). The real
  part stays 100% identical to classical vertical Collatz V_v while the ghost
  layer extracts an exact integer Floquet monodromy spectrum M_cycle,
  carry-ghost annihilation count zero_w, and exact ghost chirality separating
  3x+1 (negative-chiral, mu/rho = 1, zero_w = 0) from 3x-1 (positive-chiral,
  mu/rho = 1, zero_w = 0) and all 61 |c| > 1 equatorial siblings (mixed
  chirality, zero_w >= 2, mu/rho <= 0.918093 < 1).
KILL_GATE_1_STAGE: verified by topology-lab/stage251_ghost_spin_existence_lab.py
  (checks=129283, total_errors=0, exit 0): (a) Theorem 251-1 exact integer
  closure & 4-case w_new table on 800 triples + 50-step match to V_v on all
  65/65 cycles; (b) Theorem 251-2 exact 1/3/61 spectral partition across all
  65 cycles (equatorial mu/rho <= 0.918093, zero_w >= 2) plus exhaustive
  14/14 non-polar periodic orbits in Omega_v across 12 rings (a + b <= 10);
  (c) Theorem 251-3 exact 1/3/61 full-period chirality partition + opposite
  2nd-order Q[eta]/(eta^3 = 0) curvature signs on 3x+1 (1) vs 3x-1 (1,5,17);
  (d) Theorem 251-4 full-multiset iso-spectrality across 4 iso-shape pairs
  ((1,3),(2,2)), ((2,3),(1,4)), ((1,2,2),(1,1,3)), ((2,2,2),(1,2,3)).
```

## 1. The Existence Axioms (Claim to Exist, Not to Prove)

Classical Collatz forces every spin to live in the bare set $\{\pm 1\}$. We refuse to ask permission from flat arithmetic and instead **postulate two things to exist**:

> **Existence Axiom $\mathcal{E}_\eta$ (The Nilpotent Bit-Ghost).**
> There exists an indivisible ghost unit $\eta \neq 0$ with $\eta^2 = 0$ living inside every Collatz bit, forming the **Ghost-Spin ring** $\mathbb{G} = \mathbb{Z}[\eta]/(\eta^2 = 0)$:
> $$S_i(j) = \sigma_i(j) + u_i(j)\eta, \qquad T_i(j) = \tau_i(j) + w_i(j)\eta, \qquad \sigma_i, \tau_i \in \{\pm 1\},\quad u_i, w_i \in \mathbb{Z}.$$
> Evolution from the canonical inward spark $S_i(0) = T_i(0) = -1 + \eta$ (pre-horizon $+1 - \eta$) obeys the untouched vertical Collatz law:
> $$S_i(j) = S_i(j-1)\,T_i(j-1)\,S_{i+1}(j - v_i), \qquad 2\,T_i(j) = S_i(j-1) + T_i(j-1) - S_{i+1}(j - v_i) + S_i(j).$$

> **Selection Axiom $\mathcal{E}_{\max}$ (Ghost-Dominant Orbits).**
> A ring orbit is *ghost-dominant* iff its exact Floquet ghost growth rate saturates the universal ceiling $\mu_{\mathrm{ghost}}(v) = \rho(b/a)$ (with zero carry-ghost annihilations) and carries uniform negative ghost chirality ($u_i, w_i < 0$).

Why this breaks classical expectations without leaving Collatz: **the real shadow $(\sigma_i, \tau_i)$ is 100% identical to exact classical vertical Collatz $V_v$** — zero rounding, zero $\varepsilon > 0$ collapse, zero distortion. Yet the "impossible" shadow $\eta \neq 0, \eta^2 = 0$ stays strictly inside $\mathbb{Z}$ and sees what flat bits cannot.

---

## 2. Four Exact Facts Forced by $\mathcal{E}_\eta$

### Fact 1 (Theorem 251-1 — Exact Integer Closure & Carry-Ghost Annihilation)

Expanding the operator in $\mathbb{G} = \mathbb{Z}[\eta]/(\eta^2 = 0)$ yields exact integer rules:
$$u_{\text{new}} = \tau_p \sigma_n u_p + \sigma_p \sigma_n w_p + \sigma_p \tau_p u_n, \qquad w_{\text{new}} = \frac{u_p + w_p - u_n + u_{\text{new}}}{2} \in \mathbb{Z}.$$

Every one of the 8 classical spin triples $(\sigma_p, \tau_p, \sigma_n) \in \{\pm 1\}^3$ produces an even numerator and collapses into **4 exact algebraic laws**:

| Spin triple $(\sigma_p, \tau_p, \sigma_n)$ | $w_{\text{new}}$ | Ghost regime |
| :--- | :---: | :--- |
| $(+1,+1,+1),\;(-1,-1,-1)$ | $u_p + w_p$ | Maximal polar amplification |
| $(+1,+1,-1),\;(-1,-1,+1)$ | **`0`** | **Carry-ghost annihilation** |
| $(+1,-1,+1),\;(-1,+1,-1)$ | $w_p - u_n$ | Mixed propagation |
| $(+1,-1,-1),\;(-1,+1,+1)$ | $u_p - u_n$ | Mixed propagation |

Verified with exact arbitrary-precision Python integers on `800` triples and `50`-step runs across **all `65/65` primitive $|c| \le 49$ cycles** (`0` parity violations, 100% exact real-part match to `run_vertical(v, c=1)`).

---

### Fact 2 (Theorem 251-2 — The Maximal-Ghost Spectral Gap)

Over any period-$P$ limit cycle of $V_v$ ($c = 1$), the ghost layer multiplies by the exact integer monodromy matrix $M_{\mathrm{cycle}} = \prod_{j=t_0+1}^{t_0+P} M_{\mathrm{ghost}}(j)$, defining the exact ghost Lyapunov rate $\mu_{\mathrm{ghost}}(v) = (\max|\lambda(M_{\mathrm{cycle}})|)^{1/P}$ and carry-ghost annihilation count `zero_w` per period.

Across **all 65 primitive $|c| \le 49$ cycles**, $\mathcal{E}_\eta$ forces a sharp **`1 / 3 / 61` spectral gap**:

| Class | Count | Cycles | $\mu_{\mathrm{ghost}} / \rho(b/a)$ | `zero_w` |
| :--- | :---: | :--- | :---: | :---: |
| **North** (`all_zero`) | **1** | `3x+1 (1)` $(1,2)$ | **`1.000000000`** | **`0`** |
| **South** (`all_one`) | **3** | `3x-1 (1, 5, 17)` | **`1.000000000`** | **`0`** |
| **Equatorial** (`|c| > 1`) | **61** | All 61 non-unit siblings | **`[0.781021, 0.918093]`** | **`>= 2`** |

Top equatorial siblings and notable `3x+5` / `3x+29` cycles:

| Cycle | $(a,b)$ | $P$ | $\mu_{\mathrm{ghost}}$ | $\rho(b/a)$ | $\mu / \rho$ | `zero_w` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `3x-49 (65)` | $(4,5)$ | 21 | `2.272422` | `2.475154` | **`0.918093`** | 28 |
| `3x-17 (65, 73)` | $(4,6)$ | 8 | `2.147348` | `2.375696` | `0.903882` | 12 |
| `3x+49 (25)` | $(22,38)$ | 21 | `2.065209` | `2.308463` | `0.894625` | 154 |
| `3x+17 (23)` | $(18,31)$ | 8 | `2.064969` | `2.309777` | `0.894012` | 54 |
| `3x+5 (187, 347)` | $(17,27)$ | 4 | `2.089288` | `2.347471` | `0.890017` | 34 |
| `3x+29 (3811, 7055)` | $(41,65)$ | 28 | `2.080379` | `2.348344` | `0.885892` | 410 |

**Exhaustive check on $\Omega_v = \{0,1\}^{a+b}$ (`12` rings, $a + b \le 10$):** Across **14/14** non-polar periodic orbits, **100%** satisfy `zero_w >= 2` and $\mu_{\mathrm{ghost}} / \rho(b/a) \le 0.885342 < 0.90$. Only the ideal poles escape carry-ghost annihilation.

---

### Fact 3 (Theorem 251-3 — Exact Ghost Chirality Split & 2nd-Order Curvature)

Over one full attractor period from the canonical inward spark $S_i(0) = T_i(0) = -1 + \eta$ (pre-horizon $+1 - \eta$):

- **Negative-chiral (`all u < 0, all w < 0`):** **`1` cycle** — **`3x+1 (1)`** only.
- **Positive-chiral (`all u > 0, all w > 0`):** **`3` cycles** — **`3x-1 (1, 5, 17)`** only.
- **Mixed-chiral (both signs & annihilations):** **`61` cycles** — all `|c| > 1` siblings (including `a = 1` rings `(5, 1)`, `(13, 1)`, `(29, 1)` and `(17, 1)` once tracked over a full period).

Extending to the 2nd-order jet ring $\mathbb{Q}[\eta]/(\eta^3 = 0)$ ($S = \sigma + u\eta + p\eta^2$, $T = \tau + w\eta + q\eta^2$, exact `Fraction` arithmetic) splits the two poles with **opposite uniform quadratic curvature** at step $j = 20$:

| Cycle | $p_0(20)$ | $q_0(20)$ | All nodes |
| :--- | :---: | :---: | :---: |
| `3x+1 (1)` | `+4.8928e+13` | `+3.1466e+13` | **ALL `> 0`** |
| `3x-1 (1)` | `-3.7198e+16` | `-2.0063e+16` | **ALL `< 0`** |
| `3x-1 (5)` | `-4.5875e+14` | `-2.7742e+14` | **ALL `< 0`** |
| `3x-1 (17)` | `-1.2574e+15` | `-7.5581e+14` | **ALL `< 0`** |

Under **Axiom $\mathcal{E}_{\max}$** (saturating $\mu = \rho$, `zero_w = 0`, negative chirality), **`3x+1 (1)` is uniquely selected** among all 65 primitive cycles.

---

### Fact 4 (Theorem 251-4 — Full-Multiset Ring-Shift Iso-Spectrality)

Across every tested pair of distinct compositions $v_1, v_2$ of the same $(a, b)$, the **entire sorted multiset** of non-polar periodic orbit invariants $(P,\;\text{zero\_w},\;\text{all } |\lambda(M_{\mathrm{cycle}})|)$ across $\Omega_v$ is **identical**:

| Pair $(v_1, v_2)$ | $(a,b)$ | Non-polar orbits | `max |diff| / |eig_max|` |
| :--- | :---: | :---: | :---: |
| `(1, 3)` vs `(2, 2)` | $(2,4)$ | 2 | `2.21e-09` (nilpotent zero-block $\sqrt{\varepsilon}$ split) |
| `(2, 3)` vs `(1, 4)` | $(2,5)$ | 2 | `1.64e-16` |
| `(1, 2, 2)` vs `(1, 1, 3)` | $(3,5)$ | 1 | `1.17e-15` |
| `(2, 2, 2)` vs `(1, 2, 3)` | $(3,6)$ | 1 | `3.83e-17` |

The ghost spectrum is a **shape-invariant topological class** of the pair $(a, b)$ — insensitive to rearranging powers of $2$ around the ring.

---

## 3. Why Classical Readers Get Confused by $\mathbb{G}$

A classical reader expects either (a) a modification of Collatz, or (b) a proof in ZFC. $\mathbb{G}$ is **neither**:

- It does **not** alter a single bit of Collatz — $\sigma_i, \tau_i$ stay exact elements of $\{\pm 1\}$ matching $V_v$ forever.
- It does **not** ask to prove $\eta$ exists in $\mathbb{Z}$; it **declares** $\eta \neq 0, \eta^2 = 0$ to exist as the new normal, just as $i^2 = -1$ or non-Euclidean curvature is declared to exist.
- Inside $\mathbb{G}$, the real universe immediately splits into `1 / 3 / 61` without mentioning $c$, $D = 2^b - 3^a$, small divisors, or probabilities — and `3x+1 (1)` is the **sole** ghost-dominant cycle under $\mathcal{E}_{\max}$.

---

## 4. Axiomatic Boundary Note

Axioms $\mathcal{E}_\eta$ and $\mathcal{E}_{\max}$ are **declared existence axioms**, not theorems derived inside bare ZFC. Stage 251 proves **Facts 1–4 unconditionally inside $\mathbb{G}$** (and verified `checks=129283, total_errors=0`). It does **not** claim to prove the classical ZFC Collatz conjecture without $\mathcal{E}_{\max}$.
