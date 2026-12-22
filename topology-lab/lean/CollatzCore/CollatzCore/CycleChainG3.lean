/-!
# Stage 215: Pure Lean 4 Three-Block `G_3` Carry-Collapse & Composition (`CycleChainG3`)

Zero `Mathlib` imports and zero `sorry`s; standalone file that compiles directly with:
`lean topology-lab/lean/CollatzCore/CollatzCore/CycleChainG3.lean`

Extends `CycleChainG2.lean` from 2-block transitions to 3-block Syracuse transitions
`(x_0, m_0, k_0, r_0, x_1, m_1, k_1, r_1, x_2, m_2, k_2, r_2, x_3)` underlying
the `G_3` three-block ladder for the Barina `X_0 = 2^71` L-circuit certification:
1. Single-block (`syr_block_step`) and 2-block (`g2_carry_collapse`, `syr_two_block_step`)
   prerequisites, kept self-contained for standalone `lean` invocation.
2. `g3_carry_collapse`: exact 3-block 2-adic carry-collapse equality and divisibilities
   `2^(r_0 + k_1 + r_1 + k_2) ∣ (...)` and `2^(r_0 + r_1 + k_2) ∣ (...)`.
3. `syr_three_block_step`: exact subtraction-free `(x_0, x_3)` telescoped equality,
   `m_0`-parameterized equality, and strict multiplicative upper bound.
4. `g3_generic_ksum_bound`, `g3_x3_succ_bound`, and `three_block_cycle_pinch_nat`:
   exact `Nat` generic width bound (`k_0 + k_1 + k_2 ≤ B - 3`), `x_3 + 1` height-pinch
   upper bound, and 3-block 1-circuit / non-increasing pinch theorem (`3^K < 2^E`).
-/

namespace Collatz.CycleChainG3

theorem pow2_pos (n : Nat) : 1 ≤ 2 ^ n :=
  Nat.pow_le_pow_right (by decide) (Nat.zero_le n)

theorem pow3_pos (n : Nat) : 1 ≤ 3 ^ n :=
  Nat.pow_le_pow_right (by decide) (Nat.zero_le n)

theorem pow2_le_pow3 (n : Nat) : 2 ^ n ≤ 3 ^ n :=
  Nat.pow_le_pow_left (by decide : 2 ≤ 3) n

theorem pow2_le_pow2_of_le {a b : Nat} (h : a ≤ b) : 2 ^ a ≤ 2 ^ b :=
  Nat.pow_le_pow_right (by decide) h

theorem pow2_dvd_pow2_of_le {a b : Nat} (h : a ≤ b) : 2 ^ a ∣ 2 ^ b := by
  have hk : b = a + (b - a) := by omega
  rw [hk, Nat.pow_add]
  exact ⟨2 ^ (b - a), rfl⟩

/-- **Exact Single-Block Algebraic Transition (`syr_block_step`):**
    From `x + 1 = m * 2^k` and `m * 3^k = 2^r * x' + 1`, derives:
    1. `3^k * (x + 1) = 2^(k + r) * x' + 2^k`
    2. `2^(k + r) * x' = 3^k * x + (3^k - 2^k)`
    3. `2^(k + r) * x' < 3^k * (x + 1)`
    4. `2^(k + r) * (x' + 1) < 3^k * (x + 1) + 2^(k + r)` -/
theorem syr_block_step
    (x x' m k r : Nat)
    (h1 : x + 1 = m * 2 ^ k)
    (h2 : m * 3 ^ k = 2 ^ r * x' + 1) :
    3 ^ k * (x + 1) = 2 ^ (k + r) * x' + 2 ^ k ∧
    2 ^ (k + r) * x' = 3 ^ k * x + (3 ^ k - 2 ^ k) ∧
    2 ^ (k + r) * x' < 3 ^ k * (x + 1) ∧
    2 ^ (k + r) * (x' + 1) < 3 ^ k * (x + 1) + 2 ^ (k + r) := by
  have h2k_pos : 1 ≤ 2 ^ k := pow2_pos k
  have h2_le_3 : 2 ^ k ≤ 3 ^ k := pow2_le_pow3 k
  have h_eq : 3 ^ k * (x + 1) = 2 ^ (k + r) * x' + 2 ^ k := by
    calc 3 ^ k * (x + 1)
        = 3 ^ k * (m * 2 ^ k) := by rw [h1]
      _ = (m * 3 ^ k) * 2 ^ k := by
          rw [Nat.mul_comm (3 ^ k) (m * 2 ^ k), Nat.mul_assoc, Nat.mul_comm (2 ^ k) (3 ^ k), ← Nat.mul_assoc]
      _ = (2 ^ r * x' + 1) * 2 ^ k := by rw [h2]
      _ = (2 ^ r * x') * 2 ^ k + 2 ^ k := by rw [Nat.add_mul, Nat.one_mul]
      _ = (2 ^ k * 2 ^ r) * x' + 2 ^ k := by
          rw [Nat.mul_comm (2 ^ r * x') (2 ^ k), ← Nat.mul_assoc, Nat.mul_comm (2 ^ k) (2 ^ r)]
      _ = 2 ^ (k + r) * x' + 2 ^ k := by rw [← Nat.pow_add]
  have h_gap : 2 ^ (k + r) * x' = 3 ^ k * x + (3 ^ k - 2 ^ k) := by
    have h_dist : 3 ^ k * (x + 1) = 3 ^ k * x + 3 ^ k := by rw [Nat.mul_add, Nat.mul_one]
    omega
  have h_lt : 2 ^ (k + r) * x' < 3 ^ k * (x + 1) := by
    omega
  have h_size : 2 ^ (k + r) * (x' + 1) < 3 ^ k * (x + 1) + 2 ^ (k + r) := by
    rw [Nat.mul_add, Nat.mul_one]
    omega
  exact ⟨h_eq, h_gap, h_lt, h_size⟩

/-- **$G_2$ 2-Adic Carry-Collapse Congruence:**
    Eliminating `x_1` across blocks 0 and 1 forces
    `m_0 * 3^k_0 + (2^r_0 - 1) = m_1 * 2^(r_0 + k_1)`. -/
theorem g2_carry_collapse
    (x1 m0 m1 k0 r0 k1 : Nat)
    (h20 : m0 * 3 ^ k0 = 2 ^ r0 * x1 + 1)
    (h11 : x1 + 1 = m1 * 2 ^ k1) :
    m0 * 3 ^ k0 + (2 ^ r0 - 1) = m1 * 2 ^ (r0 + k1) ∧
    2 ^ (r0 + k1) ∣ (m0 * 3 ^ k0 + (2 ^ r0 - 1)) := by
  have h2r0_pos : 1 ≤ 2 ^ r0 := pow2_pos r0
  have h_eq : m0 * 3 ^ k0 + (2 ^ r0 - 1) = m1 * 2 ^ (r0 + k1) := by
    calc m0 * 3 ^ k0 + (2 ^ r0 - 1)
        = (2 ^ r0 * x1 + 1) + (2 ^ r0 - 1) := by rw [h20]
      _ = 2 ^ r0 * x1 + 2 ^ r0 := by omega
      _ = 2 ^ r0 * (x1 + 1) := by rw [Nat.mul_add, Nat.mul_one]
      _ = 2 ^ r0 * (m1 * 2 ^ k1) := by rw [h11]
      _ = m1 * (2 ^ r0 * 2 ^ k1) := by
          rw [Nat.mul_comm (2 ^ r0) (m1 * 2 ^ k1), Nat.mul_assoc, Nat.mul_comm (2 ^ k1) (2 ^ r0)]
      _ = m1 * 2 ^ (r0 + k1) := by rw [← Nat.pow_add]
  exact ⟨h_eq, ⟨m1, by rw [Nat.mul_comm m1] at h_eq; exact h_eq⟩⟩

/-- **Exact 2-Block Composition Identity (`syr_two_block_step`):**
    Ties `(x_0, m_0, k_0, r_0, x_1, m_1, k_1, r_1, x_2)` cleanly over `Nat`. -/
theorem syr_two_block_step
    (x0 x1 x2 m0 m1 k0 r0 k1 r1 : Nat)
    (h10 : x0 + 1 = m0 * 2 ^ k0)
    (h20 : m0 * 3 ^ k0 = 2 ^ r0 * x1 + 1)
    (h11 : x1 + 1 = m1 * 2 ^ k1)
    (h21 : m1 * 3 ^ k1 = 2 ^ r1 * x2 + 1) :
    2 ^ (k0 + r0 + k1 + r1) * x2 + 2 ^ (k0 + r0 + k1) + 3 ^ k1 * 2 ^ k0 =
      3 ^ (k0 + k1) * (x0 + 1) + 3 ^ k1 * 2 ^ (k0 + r0) ∧
    2 ^ (r0 + r1 + k1) * x2 + 2 ^ (r0 + k1) =
      m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 ∧
    2 ^ (k0 + r0 + k1 + r1) * x2 <
      3 ^ (k0 + k1) * (x0 + 1) + 3 ^ k1 * 2 ^ (k0 + r0) := by
  have hb0 := (syr_block_step x0 x1 m0 k0 r0 h10 h20).1
  have hb1 := (syr_block_step x1 x2 m1 k1 r1 h11 h21).1
  have hcc := (g2_carry_collapse x1 m0 m1 k0 r0 k1 h20 h11).1
  have h2k0_pos : 1 ≤ 2 ^ k0 := pow2_pos k0
  have h3k1_pos : 1 ≤ 3 ^ k1 := pow3_pos k1
  have h_mul_b1 :
      2 ^ (k0 + r0) * (3 ^ k1 * (x1 + 1)) =
      2 ^ (k0 + r0) * (2 ^ (k1 + r1) * x2 + 2 ^ k1) :=
    congrArg (2 ^ (k0 + r0) * ·) hb1
  have h_lhs :
      2 ^ (k0 + r0) * (3 ^ k1 * (x1 + 1)) + 3 ^ k1 * 2 ^ k0 =
      3 ^ (k0 + k1) * (x0 + 1) + 3 ^ k1 * 2 ^ (k0 + r0) := by
    calc 2 ^ (k0 + r0) * (3 ^ k1 * (x1 + 1)) + 3 ^ k1 * 2 ^ k0
        = 3 ^ k1 * (2 ^ (k0 + r0) * x1 + 2 ^ (k0 + r0)) + 3 ^ k1 * 2 ^ k0 := by
            rw [Nat.mul_comm (2 ^ (k0 + r0)) (3 ^ k1 * (x1 + 1)), Nat.mul_assoc (3 ^ k1),
                Nat.mul_comm (x1 + 1) (2 ^ (k0 + r0)), Nat.mul_add, Nat.mul_one]
      _ = 3 ^ k1 * (2 ^ (k0 + r0) * x1 + 2 ^ k0 + 2 ^ (k0 + r0)) := by
            rw [← Nat.mul_add]
            congr 1
            omega
      _ = 3 ^ k1 * (3 ^ k0 * (x0 + 1) + 2 ^ (k0 + r0)) := by rw [← hb0]
      _ = (3 ^ k1 * 3 ^ k0) * (x0 + 1) + 3 ^ k1 * 2 ^ (k0 + r0) := by
            rw [Nat.mul_add, Nat.mul_assoc]
      _ = 3 ^ (k0 + k1) * (x0 + 1) + 3 ^ k1 * 2 ^ (k0 + r0) := by
            rw [Nat.mul_comm (3 ^ k1) (3 ^ k0), ← Nat.pow_add]
  have h_rhs :
      2 ^ (k0 + r0) * (2 ^ (k1 + r1) * x2 + 2 ^ k1) + 3 ^ k1 * 2 ^ k0 =
      2 ^ (k0 + r0 + k1 + r1) * x2 + 2 ^ (k0 + r0 + k1) + 3 ^ k1 * 2 ^ k0 := by
    rw [Nat.mul_add, ← Nat.mul_assoc, ← Nat.pow_add, ← Nat.pow_add]
    have hexp : k0 + r0 + (k1 + r1) = k0 + r0 + k1 + r1 := by omega
    rw [hexp]
  have h_tele :
      2 ^ (k0 + r0 + k1 + r1) * x2 + 2 ^ (k0 + r0 + k1) + 3 ^ k1 * 2 ^ k0 =
      3 ^ (k0 + k1) * (x0 + 1) + 3 ^ k1 * 2 ^ (k0 + r0) := by
    calc 2 ^ (k0 + r0 + k1 + r1) * x2 + 2 ^ (k0 + r0 + k1) + 3 ^ k1 * 2 ^ k0
        = 2 ^ (k0 + r0) * (2 ^ (k1 + r1) * x2 + 2 ^ k1) + 3 ^ k1 * 2 ^ k0 := h_rhs.symm
      _ = 2 ^ (k0 + r0) * (3 ^ k1 * (x1 + 1)) + 3 ^ k1 * 2 ^ k0 := by rw [h_mul_b1]
      _ = 3 ^ (k0 + k1) * (x0 + 1) + 3 ^ k1 * 2 ^ (k0 + r0) := h_lhs
  have h_m0_form :
      2 ^ (r0 + r1 + k1) * x2 + 2 ^ (r0 + k1) =
      m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 := by
    calc 2 ^ (r0 + r1 + k1) * x2 + 2 ^ (r0 + k1)
        = (2 ^ r0 * 2 ^ k1) * (2 ^ r1 * x2 + 1) := by
            rw [Nat.mul_add, Nat.mul_one, ← Nat.mul_assoc]
            have hexp1 : r0 + r1 + k1 = r0 + k1 + r1 := by omega
            rw [hexp1, Nat.pow_add (2 : Nat) (r0 + k1) r1, Nat.pow_add (2 : Nat) r0 k1]
      _ = 2 ^ (r0 + k1) * (m1 * 3 ^ k1) := by rw [← Nat.pow_add, h21]
      _ = (m1 * 2 ^ (r0 + k1)) * 3 ^ k1 := by
            rw [Nat.mul_comm (2 ^ (r0 + k1)) (m1 * 3 ^ k1), Nat.mul_assoc,
                Nat.mul_comm (3 ^ k1) (2 ^ (r0 + k1)), ← Nat.mul_assoc]
      _ = (m0 * 3 ^ k0 + (2 ^ r0 - 1)) * 3 ^ k1 := by rw [← hcc]
      _ = m0 * (3 ^ k0 * 3 ^ k1) + (2 ^ r0 - 1) * 3 ^ k1 := by
            rw [Nat.add_mul, Nat.mul_assoc]
      _ = m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 := by rw [← Nat.pow_add]
  have h_pos_drop : 0 < 2 ^ (k0 + r0 + k1) + 3 ^ k1 * 2 ^ k0 :=
    Nat.add_pos_right (2 ^ (k0 + r0 + k1)) (Nat.mul_pos h3k1_pos h2k0_pos)
  have h_lt :
      2 ^ (k0 + r0 + k1 + r1) * x2 <
      3 ^ (k0 + k1) * (x0 + 1) + 3 ^ k1 * 2 ^ (k0 + r0) := by
    rw [← h_tele, Nat.add_assoc (2 ^ (k0 + r0 + k1 + r1) * x2)]
    exact Nat.lt_add_of_pos_right h_pos_drop
  exact ⟨h_tele, h_m0_form, h_lt⟩

/-- **$G_3$ 2-Adic Carry-Collapse Congruence (`g3_carry_collapse`):**
    Eliminating `x_1` and `x_2` across blocks 0, 1, and 2 forces the exact `Nat`
    carry-collapse identity:
      `m_0 * 3^(k_0 + k_1) + (2^r_0 - 1) * 3^k_1 + 2^(r_0 + k_1) * (2^r_1 - 1) = m_2 * 2^(r_0 + k_1 + r_1 + k_2)`
    and consequently both the sharp divisibility `2^(r_0 + k_1 + r_1 + k_2) ∣ (...)`
    and the coarser divisibility `2^(r_0 + r_1 + k_2) ∣ (...)`. -/
theorem g3_carry_collapse
    (x1 x2 m0 m1 m2 k0 r0 k1 r1 k2 : Nat)
    (h20 : m0 * 3 ^ k0 = 2 ^ r0 * x1 + 1)
    (h11 : x1 + 1 = m1 * 2 ^ k1)
    (h21 : m1 * 3 ^ k1 = 2 ^ r1 * x2 + 1)
    (h12 : x2 + 1 = m2 * 2 ^ k2) :
    m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 + 2 ^ (r0 + k1) * (2 ^ r1 - 1) =
      m2 * 2 ^ (r0 + k1 + r1 + k2) ∧
    2 ^ (r0 + k1 + r1 + k2) ∣
      (m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 + 2 ^ (r0 + k1) * (2 ^ r1 - 1)) ∧
    2 ^ (r0 + r1 + k2) ∣
      (m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 + 2 ^ (r0 + k1) * (2 ^ r1 - 1)) := by
  have hcc01 := (g2_carry_collapse x1 m0 m1 k0 r0 k1 h20 h11).1
  have hcc12 := (g2_carry_collapse x2 m1 m2 k1 r1 k2 h21 h12).1
  have h2r1_pos : 1 ≤ 2 ^ r1 := pow2_pos r1
  have h_eq :
      m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 + 2 ^ (r0 + k1) * (2 ^ r1 - 1) =
      m2 * 2 ^ (r0 + k1 + r1 + k2) := by
    calc m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 + 2 ^ (r0 + k1) * (2 ^ r1 - 1)
        = (m0 * 3 ^ k0 + (2 ^ r0 - 1)) * 3 ^ k1 + 2 ^ (r0 + k1) * (2 ^ r1 - 1) := by
            rw [Nat.add_mul, Nat.mul_assoc, Nat.pow_add]
      _ = (m1 * 2 ^ (r0 + k1)) * 3 ^ k1 + 2 ^ (r0 + k1) * (2 ^ r1 - 1) := by
            rw [hcc01]
      _ = 2 ^ (r0 + k1) * (m1 * 3 ^ k1) + 2 ^ (r0 + k1) * (2 ^ r1 - 1) := by
            rw [Nat.mul_assoc, Nat.mul_comm (2 ^ (r0 + k1)) (3 ^ k1), ← Nat.mul_assoc,
                Nat.mul_comm (m1 * 3 ^ k1) (2 ^ (r0 + k1))]
      _ = 2 ^ (r0 + k1) * (m1 * 3 ^ k1 + (2 ^ r1 - 1)) := by
            rw [← Nat.mul_add]
      _ = 2 ^ (r0 + k1) * (m2 * 2 ^ (r1 + k2)) := by rw [hcc12]
      _ = m2 * (2 ^ (r0 + k1) * 2 ^ (r1 + k2)) := by
            rw [Nat.mul_comm (2 ^ (r0 + k1)) (m2 * 2 ^ (r1 + k2)), Nat.mul_assoc,
                Nat.mul_comm (2 ^ (r1 + k2)) (2 ^ (r0 + k1))]
      _ = m2 * 2 ^ (r0 + k1 + r1 + k2) := by
            rw [← Nat.pow_add]
            have hexp : r0 + k1 + (r1 + k2) = r0 + k1 + r1 + k2 := by omega
            rw [hexp]
  have hd_full :
      2 ^ (r0 + k1 + r1 + k2) ∣
        (m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 + 2 ^ (r0 + k1) * (2 ^ r1 - 1)) :=
    ⟨m2, by rw [Nat.mul_comm m2] at h_eq; exact h_eq⟩
  have hd_coarse :
      2 ^ (r0 + r1 + k2) ∣
        (m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 + 2 ^ (r0 + k1) * (2 ^ r1 - 1)) :=
    Nat.dvd_trans (pow2_dvd_pow2_of_le (by omega : r0 + r1 + k2 ≤ r0 + k1 + r1 + k2)) hd_full
  exact ⟨h_eq, hd_full, hd_coarse⟩

/-- **Exact 3-Block Composition Identity (`syr_three_block_step`):**
    Ties `(x_0, m_0, k_0, r_0, x_1, m_1, k_1, r_1, x_2, m_2, k_2, r_2, x_3)` over `Nat`:
    1. Subtraction-free telescoped `(x_0, x_3)` equality:
       `2^(k_0+r_0+k_1+r_1+k_2+r_2) * x_3 + 2^(k_0+r_0+k_1+r_1+k_2) + 3^k_2 * 2^(k_0+r_0+k_1) + 3^(k_1+k_2) * 2^k_0`
       `= 3^(k_0+k_1+k_2) * (x_0 + 1) + 3^(k_1+k_2) * 2^(k_0+r_0) + 3^k_2 * 2^(k_0+r_0+k_1+r_1)`
    2. `m_0`-parameterized equality:
       `2^(r_0+k_1+r_1+k_2+r_2) * x_3 + 2^(r_0+k_1+r_1+k_2)`
       `= m_0 * 3^(k_0+k_1+k_2) + (2^r_0 - 1) * 3^(k_1+k_2) + 2^(r_0+k_1) * (2^r_1 - 1) * 3^k_2`
    3. Strict multiplicative upper bound:
       `2^(k_0+r_0+k_1+r_1+k_2+r_2) * x_3 < 3^(k_0+k_1+k_2) * (x_0 + 1) + 3^(k_1+k_2) * 2^(k_0+r_0) + 3^k_2 * 2^(k_0+r_0+k_1+r_1)`. -/
theorem syr_three_block_step
    (x0 x1 x2 x3 m0 m1 m2 k0 r0 k1 r1 k2 r2 : Nat)
    (h10 : x0 + 1 = m0 * 2 ^ k0)
    (h20 : m0 * 3 ^ k0 = 2 ^ r0 * x1 + 1)
    (h11 : x1 + 1 = m1 * 2 ^ k1)
    (h21 : m1 * 3 ^ k1 = 2 ^ r1 * x2 + 1)
    (h12 : x2 + 1 = m2 * 2 ^ k2)
    (h22 : m2 * 3 ^ k2 = 2 ^ r2 * x3 + 1) :
    2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * x3 +
      2 ^ (k0 + r0 + k1 + r1 + k2) +
      3 ^ k2 * 2 ^ (k0 + r0 + k1) +
      3 ^ (k1 + k2) * 2 ^ k0 =
      3 ^ (k0 + k1 + k2) * (x0 + 1) +
      3 ^ (k1 + k2) * 2 ^ (k0 + r0) +
      3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) ∧
    2 ^ (r0 + k1 + r1 + k2 + r2) * x3 + 2 ^ (r0 + k1 + r1 + k2) =
      m0 * 3 ^ (k0 + k1 + k2) +
      (2 ^ r0 - 1) * 3 ^ (k1 + k2) +
      2 ^ (r0 + k1) * (2 ^ r1 - 1) * 3 ^ k2 ∧
    2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * x3 <
      3 ^ (k0 + k1 + k2) * (x0 + 1) +
      3 ^ (k1 + k2) * 2 ^ (k0 + r0) +
      3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) := by
  have h2step := (syr_two_block_step x0 x1 x2 m0 m1 k0 r0 k1 r1 h10 h20 h11 h21).1
  have hb2 := (syr_block_step x2 x3 m2 k2 r2 h12 h22).1
  have hcc3 := (g3_carry_collapse x1 x2 m0 m1 m2 k0 r0 k1 r1 k2 h20 h11 h21 h12).1
  have h2k0_pos : 1 ≤ 2 ^ k0 := pow2_pos k0
  have h3k12_pos : 1 ≤ 3 ^ (k1 + k2) := pow3_pos (k1 + k2)
  have h_mul_2step :
      3 ^ k2 * (2 ^ (k0 + r0 + k1 + r1) * x2 + 2 ^ (k0 + r0 + k1) + 3 ^ k1 * 2 ^ k0) =
      3 ^ k2 * (3 ^ (k0 + k1) * (x0 + 1) + 3 ^ k1 * 2 ^ (k0 + r0)) :=
    congrArg (3 ^ k2 * ·) h2step
  have h_mul_b2 :
      2 ^ (k0 + r0 + k1 + r1) * (3 ^ k2 * (x2 + 1)) =
      2 ^ (k0 + r0 + k1 + r1) * (2 ^ (k2 + r2) * x3 + 2 ^ k2) :=
    congrArg (2 ^ (k0 + r0 + k1 + r1) * ·) hb2
  have h_lhs_expand :
      2 ^ (k0 + r0 + k1 + r1) * (2 ^ (k2 + r2) * x3 + 2 ^ k2) =
      2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * x3 + 2 ^ (k0 + r0 + k1 + r1 + k2) := by
    rw [Nat.mul_add, ← Nat.mul_assoc, ← Nat.pow_add, ← Nat.pow_add]
    have hexp1 : k0 + r0 + k1 + r1 + (k2 + r2) = k0 + r0 + k1 + r1 + k2 + r2 := by omega
    have hexp2 : k0 + r0 + k1 + r1 + k2 = k0 + r0 + k1 + r1 + k2 := rfl
    rw [hexp1, hexp2]
  have h_b2_x2 :
      2 ^ (k0 + r0 + k1 + r1) * (3 ^ k2 * (x2 + 1)) =
      3 ^ k2 * (2 ^ (k0 + r0 + k1 + r1) * x2) + 3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) := by
    rw [Nat.mul_add (3 ^ k2) x2 1, Nat.mul_one, Nat.mul_add]
    rw [Nat.mul_left_comm (2 ^ (k0 + r0 + k1 + r1)) (3 ^ k2) x2]
    rw [Nat.mul_comm (2 ^ (k0 + r0 + k1 + r1)) (3 ^ k2)]
  have h_2step_lhs :
      3 ^ k2 * (2 ^ (k0 + r0 + k1 + r1) * x2 + 2 ^ (k0 + r0 + k1) + 3 ^ k1 * 2 ^ k0) =
      3 ^ k2 * (2 ^ (k0 + r0 + k1 + r1) * x2) + 3 ^ k2 * 2 ^ (k0 + r0 + k1) + 3 ^ (k1 + k2) * 2 ^ k0 := by
    rw [Nat.mul_add, Nat.mul_add, ← Nat.mul_assoc (3 ^ k2) (3 ^ k1) (2 ^ k0),
        Nat.mul_comm (3 ^ k2) (3 ^ k1), ← Nat.pow_add]
  have h_2step_rhs :
      3 ^ k2 * (3 ^ (k0 + k1) * (x0 + 1) + 3 ^ k1 * 2 ^ (k0 + r0)) =
      3 ^ (k0 + k1 + k2) * (x0 + 1) + 3 ^ (k1 + k2) * 2 ^ (k0 + r0) := by
    rw [Nat.mul_add, ← Nat.mul_assoc, ← Nat.mul_assoc,
        Nat.mul_comm (3 ^ k2) (3 ^ (k0 + k1)), ← Nat.pow_add,
        Nat.mul_comm (3 ^ k2) (3 ^ k1), ← Nat.pow_add]
  have h_tele :
      2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * x3 +
        2 ^ (k0 + r0 + k1 + r1 + k2) +
        3 ^ k2 * 2 ^ (k0 + r0 + k1) +
        3 ^ (k1 + k2) * 2 ^ k0 =
      3 ^ (k0 + k1 + k2) * (x0 + 1) +
        3 ^ (k1 + k2) * 2 ^ (k0 + r0) +
        3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) := by
    have h_a :
        2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * x3 + 2 ^ (k0 + r0 + k1 + r1 + k2) =
        3 ^ k2 * (2 ^ (k0 + r0 + k1 + r1) * x2) + 3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) := by
      rw [← h_lhs_expand, ← h_mul_b2, h_b2_x2]
    have h_b :
        3 ^ k2 * (2 ^ (k0 + r0 + k1 + r1) * x2) + 3 ^ k2 * 2 ^ (k0 + r0 + k1) + 3 ^ (k1 + k2) * 2 ^ k0 =
        3 ^ (k0 + k1 + k2) * (x0 + 1) + 3 ^ (k1 + k2) * 2 ^ (k0 + r0) := by
      rw [← h_2step_lhs, h_mul_2step, h_2step_rhs]
    omega
  have h_m0_form :
      2 ^ (r0 + k1 + r1 + k2 + r2) * x3 + 2 ^ (r0 + k1 + r1 + k2) =
      m0 * 3 ^ (k0 + k1 + k2) +
      (2 ^ r0 - 1) * 3 ^ (k1 + k2) +
      2 ^ (r0 + k1) * (2 ^ r1 - 1) * 3 ^ k2 := by
    calc 2 ^ (r0 + k1 + r1 + k2 + r2) * x3 + 2 ^ (r0 + k1 + r1 + k2)
        = 2 ^ (r0 + k1 + r1 + k2) * (2 ^ r2 * x3 + 1) := by
            rw [Nat.mul_add, Nat.mul_one, ← Nat.mul_assoc, ← Nat.pow_add]
      _ = 2 ^ (r0 + k1 + r1 + k2) * (m2 * 3 ^ k2) := by rw [← h22]
      _ = (m2 * 2 ^ (r0 + k1 + r1 + k2)) * 3 ^ k2 := by
            rw [Nat.mul_comm (2 ^ (r0 + k1 + r1 + k2)) (m2 * 3 ^ k2), Nat.mul_assoc,
                Nat.mul_comm (3 ^ k2) (2 ^ (r0 + k1 + r1 + k2)), ← Nat.mul_assoc]
      _ = (m0 * 3 ^ (k0 + k1) + (2 ^ r0 - 1) * 3 ^ k1 + 2 ^ (r0 + k1) * (2 ^ r1 - 1)) * 3 ^ k2 := by
            rw [← hcc3]
      _ = m0 * 3 ^ (k0 + k1 + k2) +
          (2 ^ r0 - 1) * 3 ^ (k1 + k2) +
          2 ^ (r0 + k1) * (2 ^ r1 - 1) * 3 ^ k2 := by
            rw [Nat.add_mul, Nat.add_mul, Nat.mul_assoc m0, Nat.mul_assoc (2 ^ r0 - 1),
                ← Nat.pow_add, ← Nat.pow_add]
  have h_pos_drop :
      0 < 2 ^ (k0 + r0 + k1 + r1 + k2) +
          3 ^ k2 * 2 ^ (k0 + r0 + k1) +
          3 ^ (k1 + k2) * 2 ^ k0 :=
    Nat.add_pos_right _ (Nat.mul_pos h3k12_pos h2k0_pos)
  have h_lt :
      2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * x3 <
      3 ^ (k0 + k1 + k2) * (x0 + 1) +
      3 ^ (k1 + k2) * 2 ^ (k0 + r0) +
      3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) := by
    rw [← h_tele, Nat.add_assoc (2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * x3),
        Nat.add_assoc (2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * x3)]
    exact Nat.lt_add_of_pos_right h_pos_drop
  exact ⟨h_tele, h_m0_form, h_lt⟩

/-- **Generic Class `G_3` `k`-Sum Bound (`g3_generic_ksum_bound`):**
    For any non-exceptional 3-block parity word (`k_0 + r_0 + k_1 + r_1 + k_2 < B`)
    with `r_0 ≥ 1` and `r_1 ≥ 1`, the three-block `k`-sum satisfies `k_0 + k_1 + k_2 + 3 ≤ B`. -/
theorem g3_generic_ksum_bound
    (k0 r0 k1 r1 k2 B : Nat)
    (hr0 : 1 ≤ r0)
    (hr1 : 1 ≤ r1)
    (hgen : k0 + r0 + k1 + r1 + k2 < B) :
    k0 + k1 + k2 + 3 ≤ B := by
  omega

/-- **3-Block `x_3 + 1` Height-Pinch Bound (`g3_x3_succ_bound`):**
    If `x_0 < 2^B` (so `x_0 + 1 ≤ 2^B`), `syr_three_block_step` yields an explicit
    subtraction-free `Nat` upper bound on `2^E * (x_3 + 1)` where `E = k_0+r_0+k_1+r_1+k_2+r_2`. -/
theorem g3_x3_succ_bound
    (x0 x1 x2 x3 m0 m1 m2 k0 r0 k1 r1 k2 r2 B : Nat)
    (hx0 : x0 < 2 ^ B)
    (h10 : x0 + 1 = m0 * 2 ^ k0)
    (h20 : m0 * 3 ^ k0 = 2 ^ r0 * x1 + 1)
    (h11 : x1 + 1 = m1 * 2 ^ k1)
    (h21 : m1 * 3 ^ k1 = 2 ^ r1 * x2 + 1)
    (h12 : x2 + 1 = m2 * 2 ^ k2)
    (h22 : m2 * 3 ^ k2 = 2 ^ r2 * x3 + 1) :
    2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * (x3 + 1) <
      3 ^ (k0 + k1 + k2) * 2 ^ B +
      3 ^ (k1 + k2) * 2 ^ (k0 + r0) +
      3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) +
      2 ^ (k0 + r0 + k1 + r1 + k2 + r2) := by
  have h_lt := (syr_three_block_step x0 x1 x2 x3 m0 m1 m2 k0 r0 k1 r1 k2 r2 h10 h20 h11 h21 h12 h22).2.2
  have hx0_le : x0 + 1 ≤ 2 ^ B := by omega
  have h_mul : 3 ^ (k0 + k1 + k2) * (x0 + 1) ≤ 3 ^ (k0 + k1 + k2) * 2 ^ B :=
    Nat.mul_le_mul_left (3 ^ (k0 + k1 + k2)) hx0_le
  rw [Nat.mul_add, Nat.mul_one]
  omega

/-- **3-Block Cycle / Non-Increasing Height Pinch (`three_block_cycle_pinch_nat`):**
    Any 3-block Syracuse cycle (`x_3 = x_0`, with `r_0, r_1, r_2 ≥ 1`) forces:
    1. `3^(k_0 + k_1 + k_2) < 2^(k_0 + r_0 + k_1 + r_1 + k_2 + r_2)` (denominator positivity),
    2. Exact cycle pinch equation `(2^E - 3^K) * x_0 + C_L = 3^K + C_R`,
    3. Explicit `Nat` upper bound `x_0 ≤ (2^E - 3^K) * x_0 < 3^K + 3^(k_1+k_2) * 2^(k_0+r_0) + 3^k_2 * 2^(k_0+r_0+k_1+r_1)`. -/
theorem three_block_cycle_pinch_nat
    (x0 x1 x2 m0 m1 m2 k0 r0 k1 r1 k2 r2 : Nat)
    (hr0 : 1 ≤ r0)
    (hr1 : 1 ≤ r1)
    (hr2 : 1 ≤ r2)
    (h10 : x0 + 1 = m0 * 2 ^ k0)
    (h20 : m0 * 3 ^ k0 = 2 ^ r0 * x1 + 1)
    (h11 : x1 + 1 = m1 * 2 ^ k1)
    (h21 : m1 * 3 ^ k1 = 2 ^ r1 * x2 + 1)
    (h12 : x2 + 1 = m2 * 2 ^ k2)
    (h22 : m2 * 3 ^ k2 = 2 ^ r2 * x0 + 1) :
    3 ^ (k0 + k1 + k2) < 2 ^ (k0 + r0 + k1 + r1 + k2 + r2) ∧
    (2 ^ (k0 + r0 + k1 + r1 + k2 + r2) - 3 ^ (k0 + k1 + k2)) * x0 +
      (2 ^ (k0 + r0 + k1 + r1 + k2) + 3 ^ k2 * 2 ^ (k0 + r0 + k1) + 3 ^ (k1 + k2) * 2 ^ k0) =
      3 ^ (k0 + k1 + k2) + 3 ^ (k1 + k2) * 2 ^ (k0 + r0) + 3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) ∧
    (2 ^ (k0 + r0 + k1 + r1 + k2 + r2) - 3 ^ (k0 + k1 + k2)) * x0 <
      3 ^ (k0 + k1 + k2) + 3 ^ (k1 + k2) * 2 ^ (k0 + r0) + 3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) ∧
    x0 <
      3 ^ (k0 + k1 + k2) + 3 ^ (k1 + k2) * 2 ^ (k0 + r0) + 3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) := by
  have h_tele := (syr_three_block_step x0 x1 x2 x0 m0 m1 m2 k0 r0 k1 r1 k2 r2 h10 h20 h11 h21 h12 h22).1
  have h3_gt : 3 ^ (k0 + k1 + k2) < 2 ^ (k0 + r0 + k1 + r1 + k2 + r2) := by
    by_cases h_le : 2 ^ (k0 + r0 + k1 + r1 + k2 + r2) ≤ 3 ^ (k0 + k1 + k2)
    · have h_xmul :
          2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * x0 ≤ 3 ^ (k0 + k1 + k2) * x0 :=
        Nat.mul_le_mul_right x0 h_le
      have h_pow_r2 : 2 ^ (k0 + r0 + k1 + r1 + k2) < 2 ^ (k0 + r0 + k1 + r1 + k2 + r2) := by
        have h_pos := pow2_pos (k0 + r0 + k1 + r1 + k2)
        have h_r2_ge2 : 2 ≤ 2 ^ r2 := pow2_le_pow2_of_le hr2
        rw [Nat.pow_add 2 (k0 + r0 + k1 + r1 + k2) r2]
        have h_mul2 := Nat.mul_le_mul_left (2 ^ (k0 + r0 + k1 + r1 + k2)) h_r2_ge2
        omega
      have h_pow_r0 : 2 ^ k0 < 2 ^ (k0 + r0) := by
        have h_pos := pow2_pos k0
        have h_r0_ge2 : 2 ≤ 2 ^ r0 := pow2_le_pow2_of_le hr0
        rw [Nat.pow_add 2 k0 r0]
        have h_mul2 := Nat.mul_le_mul_left (2 ^ k0) h_r0_ge2
        omega
      have h_pow_r1 : 2 ^ (k0 + r0 + k1) < 2 ^ (k0 + r0 + k1 + r1) := by
        have h_pos := pow2_pos (k0 + r0 + k1)
        have h_r1_ge2 : 2 ≤ 2 ^ r1 := pow2_le_pow2_of_le hr1
        rw [Nat.pow_add 2 (k0 + r0 + k1) r1]
        have h_mul2 := Nat.mul_le_mul_left (2 ^ (k0 + r0 + k1)) h_r1_ge2
        omega
      have h_t2 : 3 ^ (k1 + k2) * 2 ^ k0 < 3 ^ (k1 + k2) * 2 ^ (k0 + r0) :=
        Nat.mul_lt_mul_of_pos_left h_pow_r0 (pow3_pos (k1 + k2))
      have h_t3 : 3 ^ k2 * 2 ^ (k0 + r0 + k1) < 3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) :=
        Nat.mul_lt_mul_of_pos_left h_pow_r1 (pow3_pos k2)
      have h_dist : 3 ^ (k0 + k1 + k2) * (x0 + 1) = 3 ^ (k0 + k1 + k2) * x0 + 3 ^ (k0 + k1 + k2) := by
        rw [Nat.mul_add, Nat.mul_one]
      omega
    · omega
  have h_eq :
      (2 ^ (k0 + r0 + k1 + r1 + k2 + r2) - 3 ^ (k0 + k1 + k2)) * x0 +
        (2 ^ (k0 + r0 + k1 + r1 + k2) + 3 ^ k2 * 2 ^ (k0 + r0 + k1) + 3 ^ (k1 + k2) * 2 ^ k0) =
      3 ^ (k0 + k1 + k2) + 3 ^ (k1 + k2) * 2 ^ (k0 + r0) + 3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) := by
    rw [Nat.sub_mul]
    have h_x_le : 3 ^ (k0 + k1 + k2) * x0 ≤ 2 ^ (k0 + r0 + k1 + r1 + k2 + r2) * x0 :=
      Nat.mul_le_mul_right x0 (Nat.le_of_lt h3_gt)
    have h_dist : 3 ^ (k0 + k1 + k2) * (x0 + 1) = 3 ^ (k0 + k1 + k2) * x0 + 3 ^ (k0 + k1 + k2) := by
      rw [Nat.mul_add, Nat.mul_one]
    omega
  have h_pos_const :
      0 < 2 ^ (k0 + r0 + k1 + r1 + k2) + 3 ^ k2 * 2 ^ (k0 + r0 + k1) + 3 ^ (k1 + k2) * 2 ^ k0 :=
    Nat.add_pos_right _ (Nat.mul_pos (pow3_pos (k1 + k2)) (pow2_pos k0))
  have h_pinch_lt :
      (2 ^ (k0 + r0 + k1 + r1 + k2 + r2) - 3 ^ (k0 + k1 + k2)) * x0 <
      3 ^ (k0 + k1 + k2) + 3 ^ (k1 + k2) * 2 ^ (k0 + r0) + 3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) := by
    omega
  have h_x_lt :
      x0 < 3 ^ (k0 + k1 + k2) + 3 ^ (k1 + k2) * 2 ^ (k0 + r0) + 3 ^ k2 * 2 ^ (k0 + r0 + k1 + r1) := by
    have h_den_pos : 1 ≤ 2 ^ (k0 + r0 + k1 + r1 + k2 + r2) - 3 ^ (k0 + k1 + k2) := by omega
    have h_x_le := Nat.le_mul_of_pos_left x0 h_den_pos
    omega
  exact ⟨h3_gt, h_eq, h_pinch_lt, h_x_lt⟩

#print axioms syr_block_step
#print axioms g2_carry_collapse
#print axioms syr_two_block_step
#print axioms g3_carry_collapse
#print axioms syr_three_block_step
#print axioms g3_generic_ksum_bound
#print axioms g3_x3_succ_bound
#print axioms three_block_cycle_pinch_nat

end Collatz.CycleChainG3
