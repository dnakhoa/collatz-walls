# Stage 211 (Route 1): Electrical Network, Critical $\theta^* = 1$ Harmonic Defect, & Martin Boundary

**The Collatz conjecture is not proved here.** Testing Route 1 (discrete potential theory, effective electrical resistance, and Martin multiplicity on the Collatz graph) across all four siblings (`3x+1`, `3x-1`, `3x+5`, `5x+1`) via [`stage211_electrical_martin_lab.py`](stage211_electrical_martin_lab.py) (`0.285s`, `exit 0`, zero errors):

---

## 1. Experiment 1 — Exact Deterministic vs Random-Walk Harmonic Defect ($\theta^* = 1$)

Under the geometric random-walk model $K \sim \mathrm{Geom}(1/2)$, $f(x) = x$ is harmonic up to a constant defect at $q = 3$:
$$\mathbb{E}_{\mathrm{rw}}[T_{q,c}(x) - x] = \left(\frac{q}{3} - 1\right) x + \frac{c}{3}.$$
Evaluating exact deterministic window averages on $x \in 2^{16} + \{1, 3, \dots, 2^m - 1\}$ (`m = 10, 12, 14`) reveals an exact systematic deviation from `c/3`:

| System | `rw` Expectation | Deterministic `m=10` | Deterministic `m=12` | Deterministic `m=14` | Exact Analytical Match Error |
| --- | ---: | ---: | ---: | ---: | ---: |
| `3x+1` | `+0.3333` (`+1/3`) | `+0.7930` | `+0.6748` | **`+0.6672`** (`-> +2/3`) | **`0` (`< 1e-9`)** |
| `3x-1` | `-0.3333` (`-1/3`) | `-0.7305` | `-0.6709` | **`-0.6670`** (`-> -2/3`) | **`0` (`< 1e-9`)** |
| `3x+5` | `+1.6667` (`+5/3`) | `+2.2695` | `+2.3291` | **`+2.3330`** (`-> +7/3`) | **`0` (`< 1e-9`)** |
| `5x+1` | `+49,152.3333` (`m=14`) | `+44,031.7344` | `+45,056.0137` | `+49,151.9983` | **`0` (`< 1e-9`)** |

**Exact Mechanism:** Every dyadic window decomposes into the `k < m` residue average, the `+1` finite-tail residual of $(3/4^k - 1/2^k)\bar{x}$, the $x$-to-trailing-bit covariance $\mathrm{Cov}_m(q,c)$, and the single $-O(2^m)$ Dirac point-mass drop at the 2-adic pole $r_0 \equiv -c/q \pmod{2^m}$. For $\pm 1$, this shifts the subharmonic/superharmonic defect by $+1/3$ (`+2/3`) and $-1/3$ (`-2/3`), reversing polarity cleanly between `+1` and `-1`.

---

## 2. Experiment 2 — Backward-Tree Branching Law & Kirchhoff Resistance

For primitive-root primes $q \in \{3, 5\}$, the mean backward edge weight per node at conductance $C_\alpha(u, v) = \max(u, v)^{-\alpha}$ is exactly:
$$\mu_q(\alpha) = \frac{q^{\alpha - 1}}{2^\alpha - 1}, \qquad \mu_q'(\alpha)\big|_{\alpha=1} = \ln\!\left(\frac{q}{4}\right).$$
- **`q = 3` (`ln(3/4) < 0`):** `(alpha = 0.5, 1.0, 1.5, 2.0) -> (1.3938, 1.0000, 0.9473, 1.0000)` — **dips strictly below `1` on `(1, 2)`**.
- **`q = 5` (`ln(5/4) > 0`):** `(alpha = 0.5, 1.0, 1.5, 2.0) -> (1.0797, 1.0000, 1.2229, 1.6667)` — **strictly `>= 1` everywhere**, crossing `1` upward at `alpha = 1`.

Solving exact series-parallel Kirchhoff resistance $R_{\mathrm{eff}}(\text{root} \leftrightarrow \partial_d)$ on truncated backward trees (`d = 2..7` for `3x+c`, `d = 2..5` for `5x+1`, `max_k = 10`):
- **`3x+1` (`cyc={1}`, `4,818` nodes):** transitions across $\alpha = 1$ from sub-linear saturation at $\alpha = 0.5$ (`2.44 -> 5.76 -> 6.75`, `R(7)/R(2) = 2.77x`) through `7.93x` ($\alpha = 1.0$) to geometric resistance growth at $\alpha = 1.5$ (`19.03x`) and $\alpha = 2.0$ (`43.63x`).
- **`3x-1` (`cyc={17..}`, `19,117` nodes) & `3x+5` (`cyc={19..}`, `8,860` nodes):** exhibit the **identical** qualitative $\alpha \in (1, 2)$ resistance transition (`3x-1`: `2.63x -> 8.74x -> 26.85x -> 73.99x`; `3x+5`: `2.33x -> 4.97x -> 11.57x -> 26.63x`), reflecting Wall `W2`.
- **`5x+1` (`cyc={1}`, `72` nodes):** tree starves sparsely (`R(5)/R(2) = 5.22x` at $\alpha=0.5$ to `369.15x` at $\alpha=2.0$) because forward orbits escape transiently.

---

## 3. Experiment 3 — Functional Graph Components, Martin Multiplicity, & Wall Audit

| Domain Size | `3x+1` (`#cyc`, `M-dim`, `bdry%`) | `3x-1` (`#cyc`, `M-dim`, `bdry%`) | `3x+5` (`#cyc`, `M-dim`, `bdry%`) | `5x+1` (`#cyc`, `M-dim`, `bdry%`) |
| --- | --- | --- | --- | --- |
| `[1, 1000]` (`500` odd) | `1`, `2`, `59.60%` | `3`, `4`, `34.40%` | `4`, `5`, `39.20%` | `3`, `4`, `94.60%` |
| `[1, 4000]` (`2,000` odd) | `1`, `2`, `37.35%` | `3`, `4`, `40.40%` | `6`, `7`, `41.15%` | `3`, `4`, `97.35%` |
| `[1, 16000]` (`8,000` odd) | `1`, `2`, `39.81%` | `3`, `4`, `40.02%` | `6`, `7`, `38.55%` | `3`, `4`, `98.24%` |

### Honest Wall `W2` / `W4` Verdict on Route 1
Every finite-[1, N] truncation cleanly exposes the bounded-harmonic-function dimension (`martin_dim = #interior_cycles + 1`), separating single-basin `3x+1` (`2`) from multi-basin `3x-1` (`4`) / `3x+5` (`7`) and `98.24%`-transient `5x+1`. However, inside any backward tree from a root cycle, `3x+1`, `3x-1`, and `3x+5` all share the identical branching conductance law $\mu_3(\alpha) < 1$ on $(1, 2)$ (`Wall W2`), and finite-tree recurrence around `{1}` cannot rule out a disconnected component or infinite end escaping outside `{1}`'s backward tree (`Wall W4`).
