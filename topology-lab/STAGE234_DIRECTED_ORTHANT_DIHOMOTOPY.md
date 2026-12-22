# Stage 234 — Directed Algebraic Topology (`d-space` / `Dihomotopy`) on $\mathcal{P}_{\ge 5}$ & 1-Stage Kill-Gate Verdict

CORE_AXES: Directed algebraic topology (d-space / dihomotopy) on the subtraction-free positive prime orthant P_{>=5}; Archimedean-divisibility metric; strict 1-stage kill gate against Wall W3.
KILL_GATE_1_STAGE: Stage 234 — if synthetic 40-bit adjacent-coprime cyclic surrogates reproduce the chord/2-simplex/Betti statistics of 40-bit open 3x+1 orbits, the small-cycle b_1=0 separation is a small-scale artifact collapsing to Wall W3 at large x.

> **1-Stage Kill-Gate Verdict — KILLED (`SMALL_SCALE_ARTIFACT`, Closed cleanly in 1 Stage):**
> We constructed the non-ring Grandis `d-space` geometry on Stage 229's subtraction-free Positive Prime Orthant $\mathcal{P}_{\ge 5} = \mathbb{Z}_{\ge 0}^{(\mathbb{P}_{\ge 5})}$, verified its exact Archimedean-divisibility metric and `100%` Collatz odd-step orthogonality, and immediately subjected it to the **1-Stage Kill Gate** against `50` synthetic 40-bit adjacent-coprime closed walks (`a = 41`).
> **Result:** Synthetic 40-bit cycles *automatically* produce `0 / 50` zero-Betti walks, `mean_b1 = 34.32`, `mean_E = 55.10`, and `mean_F2 = 74.70` (matching open 40-bit `3x+1` orbits: `0 / 100` zero-Betti, `mean_b1 = 50.16`, `mean_E = 72.70`, `mean_F2 = 139.56`). The `b_1 = 0` signal on the `62` small `3x+c` cycles (`49 / 62`, `mean_b1 = 0.76`) is purely a **small-integer / short-length artifact** colliding with **Wall W3** at large $x$, NOT a scale-invariant obstruction! **We close this route here and refuse to waste Stages 235+ pushing it.**

---

## 1. Non-Ring Construction Tested: $(\mathcal{P}_{\ge 5}, d_{\mathcal{P}})$

Strip factors of `2` and `3`: $u_x := x / (2^{v_2(x)} 3^{v_3(x)}) \in \mathcal{P}_{\ge 5}$. Equip $\mathcal{P}_{\ge 5}$ with the directed Archimedean-divisibility metric:
$$d_{\mathcal{P}}(u, v) := \sum_{p \ge 5} |v_p(u) - v_p(v)| \log p = \log u + \log v - 2 \log \gcd(u, v).$$
For every Collatz odd step $x \mapsto T(x) = (3x+1)/2^k$, since $\gcd(x, 3x+1) = 1$, we have $\gcd(u_x, u_{T(x)}) = 1$, so **every single directed step walks orthogonally on disjoint prime axes**: $d_{\mathcal{P}}(u_x, u_{T(x)}) = \log u_x + \log u_{T(x)}$.

On any finite orbit $\mathcal{O} = (u_0, \dots, u_{a-1})$ (`gcd(u_i, u_{i+1}) = 1`), we measured:
1. **Prime Chords `E_chord` (`1`-simplices):** non-adjacent pairs `(i < j)` with `gcd(u_i, u_j) > 1`.
2. **Triple-Return Triangles `F_2` (`2`-simplices):** ordered triples `(i < j < l)` with `gcd(u_i, u_j, u_l) > 1`.
3. **First Betti Number `b_1`:** `|E_chord| - a + c_comp` on the `a`-vertex chord graph.
4. **Chord-Excess Curvature $\Theta$ & Geodesic Distortion $R_{\mathrm{geo}}$:** $\frac{\sum_{i<j} 2\log\gcd(u_i,u_j)}{\sum_i \log u_i}$ and $\frac{\sum \text{step } d_{\mathcal{P}}}{\max_{i<j} d_{\mathcal{P}}}$.

---

## 2. Verified Experiments & Kill-Gate Output (`stage234_directed_orthant_dihomotopy_lab.py`)

Verified command: `python3 topology-lab/stage234_directed_orthant_dihomotopy_lab.py` — **`total_errors=0`**, **`elapsed=1.013s`**, exit `0`.

### Experiment 1 — Exact Metric & Step Orthogonality
- Metric identity `d_P(u, v) == log(u) + log(v) - 2*log(gcd(u, v))` and triangle inequality across `5,000` triples: **`5,000 / 5,000` passed** (`0` errors).
- Step orthogonality across all odd $x \in [1, 5001]$: **`2,501 / 2,501` (`100%`) orthogonal** (`gcd(u_x, u_{Tx}) = 1`).

### Experiments 2 & 3 — Small Cycles vs Open 40-Bit Orbits vs Synthetic 40-Bit Cycles (`Kill Gate`)

| Trajectory Family | `b_1 == 0` | `mean_b1` | `mean_E` | `mean_F2` | `Theta` | `R_geo` |
|---|---|---|---|---|---|---|
| `62` primitive `3x+c` cycles (small $x$) | `49 / 62` | `0.76` | `2.27` | `0.95` | `0.134` | `6.24` |
| `3` primitive `5x+1` cycles (`1, 13, 17`) | `3 / 3` | `0.00` | `0.00` | `0.00` | `0.000` | `1.90` |
| `100` open 40-bit `3x+1` orbits (`a = 41`) | `0 / 100` | `50.16` | `72.70` | `139.56` | `0.381` | `31.22` |
| **`50` synthetic 40-bit adjacent-coprime cycles (`a = 41`)** | **`0 / 50`** | **`34.32`** | **`55.10`** | **`74.70`** | **`0.235`** | **`39.91`** |

---

## 3. Why It Failed & What It Teaches for Custom Axiom Design (Option 3 Later)

Even though $(\mathcal{P}_{\ge 5}, d_{\mathcal{P}})$ is genuinely non-ring (no `-1`, no rational denominators), **flag-complex homology built purely from $\gcd(u_i, u_j) > 1$ chords cannot distinguish a large `a >= 41`, 40-bit hypothetical cycle from a random adjacent-coprime cyclic tuple**: random prime intersections $p \ge 5$ appear at density $1/p$ regardless of whether `+1` closed a true cycle!
- **Lesson preserved:** Any future non-ring axiom (when tackling Option 3 later) must NOT rely on generic pairwise `gcd` density or Betti numbers on $\mathcal{P}_{\ge 5}$, because those vanish as discriminators once `a >= 41` (`Wall W3`).
