# Stage 202: Crash-State Relaxation, NAF Weight-4 Cascade, & Lean 4 Machine-Checked Theorems

**Collatz conjecture status: NOT proved here.**  
**Option 1 Script:** [`stage202_crash_naf4_lab.py`](stage202_crash_naf4_lab.py) (Runtime: `0.108s`, `exit 0`, zero assertion errors)  
**Option 2 Lean Module:** [`CollatzCore/SolitonSurplus.lean`](lean/CollatzCore/CollatzCore/SolitonSurplus.lean) (Pure Lean 4 Core, `lean` `exit 0`, zero `sorryAx`)

---

## Part I (Option 1): Crash-State Relaxation & NAF Weight-4 Cascade

### 1. Crash-State Family $x_{\text{crash}} = 2 \cdot q^k - c_{\text{cyc}}$ (`c_cyc` across all 10 `3x-1` cycle elements)
- **`3x + 1` (`k in [5, 200]`, `1,960` total integers):** **`1960 / 1960` (`100%`)** dip with **`Survivors = 0`**:
  - **Mod-4 Parity Lock (`c_cyc ≡ 1 mod 4`: `1, 5, 17, 25, 37, 41, 61`):** Because $2 \cdot 3^k \equiv 2 \pmod 4$, $2 \cdot 3^k - c_{\text{cyc}} \equiv 1 \pmod 4 \implies v_1 \ge 2 \implies$ **`j* == 1` identically (`196/196`, `Max_j* = 1`)** across all $k \ge 5$.
  - **Active Branch (`c_cyc ≡ 3 mod 4`: `7, 55, 91`):** $x_{\text{crash}} \equiv 3 \pmod 4$, requiring multi-step relaxation yet still dipping 100% (`c_cyc=7`: mean `8.04`, max `67`; `c_cyc=55`: mean `7.81`, max `51`; `c_cyc=91`: mean `5.82`, max `58`, `Max_v2(x+1) = 3`).
- **`5x + 1` Sibling (`k in [5, 80]`, cap `300` steps / `800` bits):**
  Notice $2 \cdot 5^k \equiv 2 \pmod 8$, inverting the congruence filter: only `c_cyc in {7, 55}` ($\equiv 7 \pmod 8$, giving $x_{\text{crash}} \equiv 3 \pmod 8 \implies 8 \mid 5x + 1$) dip `76/76` at `j* = 1`, while the remaining 8 `c_cyc` (including `91 ≡ 3 mod 8`) escape **`22–57 / 76`** times.

### 2. NAF Weight-4 Soliton Cascade (`x0 = 2^a + s2*2^b + s1*2^c + s0`, `c >= 2, b >= c+2, a >= b+2, 8 <= a <= 18`)
- **Sector `s0 = +1` (`1,804` canonical NAF `w=4` integers):** **`j* == 1` (`0` errors)**.
- **Sectors `s0 = -1` (`451` integers per `(s2, s1)` sector):**
  - Under **`3x + 1`**, **`451 / 451` (`100%`)** dip in every sector (`1,804 / 1,804`, **`0` survivors**):
    - `(+1, +1)`: `mean j* = 9.94`, `max j* = 76` (`max(j*/a) = 4.222`)
    - `(+1, -1)`: `mean j* = 12.87`, `max j* = 103` (`max(j*/a) = 5.722`)
    - `(-1, +1)`: `mean j* = 8.83`, `max j* = 48` (`max(j*/a) = 2.824`)
    - `(-1, -1)`: `mean j* = 11.68`, `max j* = 75` (`max(j*/a) = 5.100`)
  - Under **`5x + 1`**, every `s0 = -1` sector escapes **`99–178 / 451`** times (`326, 273, 352, 300 / 451` dipped).

### 3. Adversarial Double-Negative Shadow (`2^90 - 2^45 - 2^c - 1`, `c = 2..12`)
All `11 / 11` double-negative cases dip early (`j* in [3, 44]`, `j*/90 in [0.033, 0.489]`, `x_{j*} < x_0`) because the middle negative soliton `-2^{45}` crashes into and breaks the inner `3x - 1` shadow well before `j = 90`.

---

## Part II (Option 2): Pure Lean 4 Core Formalization ([`SolitonSurplus.lean`](lean/CollatzCore/CollatzCore/SolitonSurplus.lean))

Verified directly via `lean topology-lab/lean/CollatzCore/CollatzCore/SolitonSurplus.lean` (`exit 0`, zero warnings, zero `Mathlib` imports, zero `sorryAx`):

| Lean Theorem | Proved Statement | `#print axioms` |
|---|---|---|
| `first_dip_surplus_identity` | `(2^S - q^j)*x0 + 2^(S+1)*((xj - x0)/2) = W ∧ xj = x0 + 2*((xj - x0)/2)` | `[propext, Quot.sound]` |
| `first_dip_cycle_forced` | `W < 2^(S+1) → xj = x0` | `[propext, Quot.sound]` |
| `first_dip_cycle_forced_small_j` | `1 ≤ j ∧ j ≤ 2*q ∧ W ≤ j*q^(j-1) → xj = x0` | `[propext, Quot.sound]` |
| `naf_sector_A_pos` / `naf_sector_A_neg` | `x = 2^a ± 2^b + 1` (`b ≥ 2, a ≥ b+2`) satisfies `x % 4 = 1`, `(3*x+1)/4 < x` | `[propext, Classical.choice, Quot.sound]` |
| `iterT_periodic` | `iterT k (2^k*u + r) = 3^(oddCount r k)*u + iterT k r` & parity-count invariance | `[propext, Quot.sound]` |
| `naf_sector_B1_decoupling` | `oddCount (2^a + 2^b - 1) S = oddCount (2^b - 1) S` for all `S ≤ a`, `b ≥ 1` | `[propext, Quot.sound]` |
