# Stage 204 — Swing B: Exact 2-Adic LTE Resonance Classification of Crash States ($2^m \cdot 3^k - c_{\text{cyc}}$), Adversarial 6,500-Bit Spike Stress-Test, & Lean 4 Core Certification

**Verification script:** [`crash_resonance_lab.py`](crash_resonance_lab.py) (`0.042s`, `exit 0`, zero discrepancies)  
**Lean 4 Core proof:** [`CrashResonance.lean`](lean/CollatzCore/CollatzCore/CrashResonance.lean) (`lean` `exit 0`, zero `Mathlib`, zero warnings, zero `sorryAx`)

> **Executive Verdict:**  
> Pulling Stage 202's open thread breaks the entire `3x-1` crash-state family $x_0 = 2^m \cdot 3^k - c_{\text{cyc}}$ into exact 2-adic classes via $c - 1 = 2^{e(c)} 3^{f(c)} u(c)$: three elements (`41, 61, 91`, $u = 5$) are **permanently capped** at $v_2(x_0+1) \le e(c) + 2 \in \{3, 4, 5\}$ for all $k$, while the six $3$-smooth+$1$ elements (`5, 7, 17, 25, 37, 55`, $u = 1$) admit unbounded LTE spikes **only on the single resonant slice $m = e(c)$**, where $L = e + 2 + v_2(k - f)$. Even when adversarially pushed to **$k = 4099$ (~6,500-bit integers)** with maximal LTE climbing spikes ($L = 4..18$), **72/72 adversarial spikes dip cleanly in $O(L)$ steps** ($\mathrm{avg}(j^*/L) = 2.29$ at $t=12$), completely separating `3x+1` (`48/48` dip, `0` escapes) from `5x+1` (`10/48` escape on the identical lattice) because the 2-adic climbing pole $x_* = -c/(q-2)$ sits at $-1 \in \mathbb{Z}$ with contracting $v_2 = 2$ step (`3/4 < 1`) rather than $-1/3 \in \mathbb{Z}_2 \setminus \mathbb{Z}$ with expanding `5/4 > 1`. **Honest Wall Audit:** while infinite families (`m = 1, 2` and Class I caps) are now machine-checked in Lean 4 for *all* $k \to \infty$, arbitrary unstructured $w \to \infty$ NAF integers still evade a deterministic bound on post-spike residues (Walls W4/W5).

---

## 1. Exact 2-Adic Classification of $x_0 = 2^m \cdot 3^k - c_{\text{cyc}}$ (Experiment 1)

Factor $c_{\text{cyc}} - 1 = 2^{e(c)} 3^{f(c)} u(c)$ with $\gcd(u(c), 6) = 1$ across all 10 `3x-1` cycle elements:

- **Class 0 (`c = 1`):** Pure Mersenne-3 crash $2^m \cdot 3^k - 1$; initial streak $L = v_2(x_0 + 1) = m$ independent of $k$.
- **Class I (`c in {41, 61, 91}`, non-resonant $u = 5 \notin \langle 3 \rangle \pmod 8$):**
  - $(e, f, u) = (3,0,5)$ for `41`, $(2,1,5)$ for `61`, $(1,2,5)$ for `91`.
  - **Universal Cap:** For all $m \ge 1$ and $k \ge f$, $v_2(x_0 + 1) \le e(c) + 2$, with $v_2 = \min(m, e)$ for $m \ne e$ and $v_2 = e + 2$ ($k-f$ even) or $e + 1$ ($k-f$ odd) at $m = e$.
  - Whenever `c = 91` ($m \ge 2$) or `c in {41, 61}` ($m = 1$), $L = 1$ forces $j^* = 1$ identically.
- **Class II (`c in {5, 7, 17, 25, 37, 55}`, 3-smooth+$1$ resonant $u = 1$, $c = 2^e 3^f + 1$):**
  - $(e, f) = (2,0), (1,1), (4,0), (3,1), (2,2), (1,3)$.
  - For $m \ne e$, $L = \min(m, e)$.
  - At the **unique resonant slice $m = e$**, $x_0 + 1 = 2^e 3^f (3^{k-f} - 1)$ triggers Lifting-The-Exponent (LTE):
    $$L = v_2(x_0 + 1) = \begin{cases} e + 1, & k - f \text{ odd}, \\ e + 2 + v_2(k - f), & k - f \text{ even}. \end{cases}$$
  - Writing $3^{k-f} - 1 = 2^{L - e} w$ ($w$ odd), the exact post-spike exit state is $x_L = (3^{f+L} w - 1) / 2^{v_2(3^{f+L} w - 1)}$.

### Experiment 1 Sweep (`m = 1..8`, `k = 3..200` / `4..200`: `14,206` seeds, `0` errors)

| Class & `c` | `(e, f, u)` | Seeds Tested | Universal Cap / Formula | Mean $j^*$ | Max $j^*$ | Dip Rate |
| :--- | :---: | :---: | :--- | :---: | :---: | :---: |
| Class I `41` | `(3, 0, 5)` | `1,584` | $v_2 \le 5$ (`errs = 0`) | `4.74` | `92` | `100%` (`0` survivors) |
| Class I `61` | `(2, 1, 5)` | `1,583` | $v_2 \le 4$ (`errs = 0`) | `3.31` | `63` | `100%` (`0` survivors) |
| Class I `91` | `(1, 2, 5)` | `1,583` | $v_2 \le 3$ (`errs = 0`) | `1.62` | `58` | `100%` (`0` survivors) |
| Class II `5` | `(2, 0, 1)` | `1,576` | LTE + $x_L$ (`post_err = 0`) | `6.80` | `75` | `100%` (`0` survivors) |
| Class II `7` | `(1, 1, 1)` | `1,576` | LTE + $x_L$ (`post_err = 0`) | `1.89` | `67` | `100%` (`0` survivors) |
| Class II `17` | `(4, 0, 1)` | `1,576` | LTE + $x_L$ (`post_err = 0`) | `8.54` | `88` | `100%` (`0` survivors) |
| Class II `25` | `(3, 1, 1)` | `1,576` | LTE + $x_L$ (`post_err = 0`) | `8.21` | `95` | `100%` (`0` survivors) |
| Class II `37` | `(2, 2, 1)` | `1,576` | LTE + $x_L$ (`post_err = 0`) | `6.73` | `94` | `100%` (`0` survivors) |
| Class II `55` | `(1, 3, 1)` | `1,576` | LTE + $x_L$ (`post_err = 0`) | `1.85` | `51` | `100%` (`0` survivors) |

---

## 2. Pure Mersenne-3 Crash Laws $2^m \cdot 3^k - 1$ (Experiment 2)

Across `1,000` seeds (`m = 1..5`, `k = 1..200`), `1000/1000` dip with `0` survivors and exact closed-form laws (`0` errors):
- **$m = 1$:** $j^*(2 \cdot 3^k - 1) = 1$ for all $k \ge 1$ (`mean = 1.00`, `max = 1`).
- **$m = 2$:** $j^*(4 \cdot 3^k - 1) = 2$ for all even $k \ge 2$, and $j^* = 3$ for all odd $k \ge 1$ (`mean = 2.50`, `max = 3`).
- **$m = 3$:** $j^* = 3$ (all odd $k$), $j^* = 4$ ($k \equiv 0 \pmod 4$), $j^* = 5$ ($k \equiv 6 \pmod 8$), leaving only the single 1/8 residue $k \equiv 2 \pmod 8$ (`j*` in `[6..32]`, `mean = 4.39`).
- **$m = 4, 5$:** `200/200` dip (`mean = 5.77, max = 34` for $m=4$; `mean = 7.83, max = 28` for $m=5$; `mean / m = 1.44–1.56`).

---

## 3. Adversarial 6,500-Bit LTE Spike Stress-Test & Wild Axiom CR-1 (Experiment 3)

**Wild Axiom CR-1 (Log-Log Spike Dissipation — Hypothesis):**
> On resonant crash seeds $x_0 = 2^e \cdot 3^k - c_{\text{cyc}}$ with $k = 2^t + f(c)$ maximizing initial climb length $L = e + 2 + t = O(\log\log x_0)$, the post-spike odd factor $w$ dissipates the climb in $j^* = O(L)$ steps without trapping on $v_2$-resonant paths.

Sweeping all `72` adversarial LTE spikes across Class II (`t = 1..12`, reaching $k = 4099$, **`6,498`-bit** integers with $L$ up to `18`):
- **Dips:** **`72 / 72` dip** (`0` escapes, `0` errors).
- **Scale invariance of $j^* / L$:**
  - `t = 1` (`<= 9` bits, `avg_L = 5.17`): `avg_j* = 16.17`, `max_j* = 35`, `avg(j*/L) = 3.43`
  - `t = 4` (`<= 32` bits, `avg_L = 8.17`): `avg_j* = 16.50`, `max_j* = 22`, `avg(j*/L) = 2.05`
  - `t = 8` (`<= 412` bits, `avg_L = 12.17`): `avg_j* = 25.83`, `max_j* = 42`, `avg(j*/L) = 2.16`
  - `t = 12` (`<= 6498` bits, `avg_L = 16.17`): `avg_j* = 37.00`, `max_j* = 44`, `avg(j*/L) = 2.29`
- **Global worst ratio:** `max(j*/L) = 8.50` occurred only at tiny `t=1, c=7` (`x0 = 47`, `L=4`, `j*=34`), confirming zero super-linear growth up to 6,500 bits.

---

## 4. Sibling Test via the 2-Adic Climbing Pole $x_* = -c/(q-2)$ (Experiment 4)

Testing all `48` resonant spikes ($t = 1..8$, Class II) across `3x+1`, `3x-1`, `3x+5`, and `5x+1` cleanly separates the maps:

| Map | 2-Adic Pole $x_* = -c/(q-2)$ | Spikes Dipping | Escapes (`>400 steps`) | Mean Dip $j^*$ | Max $j^*$ | Mechanism |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| `3x+1` | `-1` ($\in \mathbb{Z}$, $v_2=2 \implies 3/4<1$) | `48 / 48` | `0` | `18.56` | `42` | Resonates then contracts & dips |
| `3x-1` | `+1` ($\in \mathbb{Z}_{>0}$ cycle) | `48 / 48` | `0` | `1.00` | `1` | Immediate `j*=1` sign drop |
| `3x+5` | `-5` ($\in \mathbb{Z}$, shifted) | `48 / 48` | `0` | `2.00` | `2` | `-c_cyc` clashes with `+5`, drops fast |
| `5x+1` | `-1/3` ($\in \mathbb{Z}_2 \setminus \mathbb{Z}$, $5/4>1$) | `38 / 48` | **`10`** | `3.45` | `18` | `10` resonant spikes diverge past 4,000 bits |

---

## 5. Pure Lean 4 Core Formal Certification (`CrashResonance.lean`)

Compiled standalone via `lean topology-lab/lean/CollatzCore/CollatzCore/CrashResonance.lean` (`exit 0`, zero `Mathlib`, zero warnings, zero `sorryAx`):
- `pow3_even_mod8`, `pow3_odd_mod8`, `pow3_mod8_cases`: exact period-2 mod-8 laws for $3^k$.
- `crash_91_v2_cap` ($k \ge 4$), `crash_61_v2_cap` ($k \ge 3$), `crash_41_v2_cap` ($k \ge 2$): universal 2-adic ceiling caps ($v_2 \le 3, 4, 5$) for all infinite $k$.
- `mersenne3_m1_dip` ($k \ge 1$), `mersenne3_m2_even_dip` ($r \ge 1$), `mersenne3_m2_odd_dip` (all $r$): complete machine-checked unconditional proof that $j^*(2 \cdot 3^k - 1) = 1$, $j^*(4 \cdot 3^{2r} - 1) = 2$, and $j^*(4 \cdot 3^{2r+1} - 1) = 3$ for **every** $k \ge 1$.

## 6. Honest Wall Audit

While Stage 204 turns whole infinite families of crash states into proved theorems (settling `m = 1, 2` and all Class I 2-adic caps for all $k \to \infty$, plus surviving `6,498`-bit resonant spikes in `O(L)` steps), **post-spike relaxation $x_L \mapsto$ first dip for arbitrary $m \ge 3$ and unstructured NAF weights $w \to \infty$ still reduces to the generic Syracuse mixing barrier (Walls W4/W5)**: the post-spike multiplier $3^L w - 1$ carries no deterministic upper bound on total stopping time beyond the same equidistribution / Diophantine obstruction.
