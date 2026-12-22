# Stage 199: Wild-Axiom Stress Lab (Assume, Derive, Sibling-Test, Attack)

**Collatz conjecture status: NOT proved here.**  
**Companion Script:** [`wild_axioms_lab.py`](wild_axioms_lab.py) (Runtime: `1.005s`, `exit 0`, zero invariant errors)

Following the repo's standing sprint method (`Assume -> Derive -> Sibling-Test -> Attack`), Stage 199 formulates three concrete, non-parity-word axioms across distinct grounds—Route-4 first-dip affine cones (**Axiom FD**), 2-body kinetic coalescence (**Axiom 2B-Mid**), and multiplicative prime support (**Axiom PS**)—states what each implies, and stress-tests each against `3x + 1` and sibling maps `3x - 1`, `3x + 5`, and `5x + 1`.

---

## 1. Axiom FD (First-Dip Cone Avoidance) — **SURVIVES SIBLING TEST + `j* = 12, 13` EXTENSION**

- **Statement:** For every odd $x_0 \ge 3$ whose $T_{q, +1}$ orbit hits a finite first coefficient dip $j^*$ ($2^{S_{j^*}} > q^{j^*}$), its canonical representative exceeds the cone ceiling: $x_0^{(0)}(\mathbf{v}) > U_{j^*}(\mathbf{v})$ (equivalently $x_{j^*} < x_0$).
- **Implication:** **No nontrivial positive cycles.** When paired with *Axiom Finite-Dip* (every $3x+1$ orbit has $j^* < \infty$), well-founded descent yields the full Collatz conjecture.

### Verified Results (`3x+1` Extension & `5x+1` Sibling Falsification)
1. **Exhaustive `3x + 1` Tight First-Dip Ballot Extension (`1A`):**
   - **`j* = 12, S = 20`** (`D = 517,135`): `2,652` tight ballot words, `max U = 3`, **`Surv = 0`**, tightest near-miss ratio **`min(x0 / max(1, U)) = 755.50`**.
   - **`j* = 13, S = 21`** (`D = 502,829`): `8,045` tight ballot words, `max U = 10`, **`Surv = 0`**, tightest near-miss ratio **`min(x0 / max(1, U)) = 167.83`**.
   - Combined with Stage 198 (`j* = 1..11`, `1,768` words), all **`12,464` nontrivial tight first-dip ballot words across `j* = 2..13` have `0` survivors**.
2. **`5x + 1` Sibling Test (`1B`, odd `x0 in [3, 5001]`, 200-step cap):**
   Axiom FD is **explicitly violated** on `5x + 1`:
   - `min=1, L=2` (`[3, 1]`): violates at `j*=2, S=5` (`x_{2}=1 >= 1`, `U_5=1`).
   - `min=13, L=3` (`[13, 33, 83]`): violates at `j*=3, S=7` (`x_{3}=13 >= 13`, `U_5=13`).
   - `min=17, L=3` (`[17, 43, 27]`): violates at `j*=3, S=7` (`x_{3}=17 >= 17`, `U_5=17`).

---

## 2. Axiom 2B-Mid (Quantitative 2-Body Coalescence of `(x, x+2)`) — **SPLITS `3x-1`/`5x+1`, CONTAINS CYCLIC EQUIVALENCE CAVEAT**

- **Statement:** Every odd pair $(x, x+2)$ merges asynchronously ($\mathcal{O}(x) \cap \mathcal{O}(x+2) \ne \emptyset$), with a uniform mid-flight collision fraction at values $> 2^{20}$ within $O(\log^2 x)$ odd steps.
- **Implication:** Full Collatz conjecture by parity induction $x \to x + 2$ from $1$.

### Verified 64-bit Comparison (`2,000` random seeds, horizon = `300` odd steps, `mid_thresh = 2^20`)
| Map | Merged (`<= 300`) | Mid-Flight (`> 2^20`) | Quick (`<= 10` steps) | Mean Merge Step |
|:---|---:|---:|---:|---:|
| **`3x + 1`** | **`1997 / 2000`** (`99.85%`) | **`919 / 2000` (`45.95%`)** | `446 / 2000` | `103.73` |
| `3x - 1` | `1266 / 2000` (`63.30%`) | `859 / 2000` (`42.95%`) | `333 / 2000` | `70.32` |
| `5x + 1` | `29 / 2000` (`1.45%`) | `29 / 2000` (`1.45%`) | `24 / 2000` | `6.83` |

- **Audit of Sibling & Strength:** Axiom 2B fails cleanly on both `5x + 1` (`1.45%` merged due to expansion) and `3x - 1` (`~36.7%` unmerged when `x` and `x+2` land in distinct attractor basins `{1}, {5,7}, {17..91}`). However, on `3x - 1` pairs that *do* share a basin (`~46.7%`), mid-flight coalescence is nearly identical (`42.95%` vs `45.95%`), indicating mid-flight merges reflect local contracting mixing (`<= 10` algebraic identities + birthday collisions), while proving total coalescence reduces back to the global absence of separate basins/divergent orbits.

---

## 3. Axiom PS (Cycle Prime-Support Closure) — **DISCARDED (FAILS DISTINGUISHABILITY)**

- **Verified Coprimality (`3A`):** `gcd(x_j, x_{j+1}) == 1` across all `177` tested `3x + 1` odd steps (`x_0 = 27, 703, 10087`) and `|c| = 1` cycles (`0` errors).
- **Prime-Support-to-Length Ratio `|P(A)| / |A|` (`3B`):**
  - Closed sibling cycles: `3x-1` (`{5,7}`: `1.0000`, `{17..91}`: `1.1429`), `3x+5` (`{19,31,49}`: `1.0000`, `{187..}`: `1.2353`, `{347..}`: `1.3529`), `5x+1` (`{13,33,83}`: `1.3333`, `{17,43,27}`: `1.0000`).
  - Open `3x + 1` climbing segments: `x0=27 (T=20)`: `1.0000`, `x0=27 (T=37)`: `0.9459`, `x0=703 (T=40)`: `1.2000`, `x0=10087 (T=60)`: `1.2667`.
- **Verdict:** Closed cycles and open `3x + 1` climbs share the exact same `~0.95–1.35` prime-support-per-element density. **Axiom PS cannot separate cycles from open ascents and is retired.**

---

## Summary Standing
**Axiom FD** (`j* = 1..13`, `0` nontrivial tight-dip survivors, `min(x0/U) = 755.50` at `j*=12` and `167.83` at `j*=13`, directly violated by `5x + 1` cycles `13` and `17`) is the sharpest surviving target of the three axioms, isolating the cycle-prevention gap cleanly to proving $x_0^{(0)}(\mathbf{v}) > U_{j^*}(\mathbf{v})$ beyond exhaustive depth while leaving `j* = \infty` divergence as the paired sub-problem.
