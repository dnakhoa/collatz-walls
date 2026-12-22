/-!
# Stage 213: Pure Lean 4 Algebraic Block Chain & Pigeonhole Pin Bounds (`CycleChainG2`)

Zero `Mathlib` imports and zero `sorry`s; compiles directly with:
`lean topology-lab/lean/CollatzCore/CollatzCore/CycleChainG2.lean`

Formalizes the exact `Nat` algebraic transitions, 2-block carry-collapse
identities, discrete pigeonhole pin bounds, and 1-circuit pinch helpers
underlying the Barina `X_0 = 2^71` L-circuit certification (`G_2` / `G_3`).
-/

namespace Collatz.CycleChainG2

theorem pow2_pos (n : Nat) : 1 ≤ 2 ^ n :=
  Nat.pow_le_pow_right (by decide) (Nat.zero_le n)

theorem pow3_pos (n : Nat) : 1 ≤ 3 ^ n :=
  Nat.pow_le_pow_right (by decide) (Nat.zero_le n)

theorem pow2_le_pow3 (n : Nat) : 2 ^ n ≤ 3 ^ n :=
  Nat.pow_le_pow_left (by decide : 2 ≤ 3) n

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

/-- **Single-Block Divisibility:** `2^r ∣ (m * 3^k - 1)` and `2^(k + r) ∣ (3^k * (x + 1) - 2^k)`. -/
theorem syr_block_divisibility
    (x x' m k r : Nat)
    (h1 : x + 1 = m * 2 ^ k)
    (h2 : m * 3 ^ k = 2 ^ r * x' + 1) :
    2 ^ r ∣ (m * 3 ^ k - 1) ∧ 2 ^ (k + r) ∣ (3 ^ k * (x + 1) - 2 ^ k) := by
  have h_step := (syr_block_step x x' m k r h1 h2).1
  have hd1 : 2 ^ r ∣ (m * 3 ^ k - 1) := ⟨x', by omega⟩
  have hd2 : 2 ^ (k + r) ∣ (3 ^ k * (x + 1) - 2 ^ k) := ⟨x', by omega⟩
  exact ⟨hd1, hd2⟩

/-- **$G_2$ 2-Adic Carry-Collapse Congruence:**
    Eliminating `x_1` across blocks 0 and 1 forces the exact divisibility
    `2^(r_0 + k_1) ∣ (m_0 * 3^k_0 + (2^r_0 - 1))` with quotient `m_1`. -/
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
    Ties `(x_0, m_0, k_0, r_0, x_1, m_1, k_1, r_1, x_2)` cleanly over `Nat`:
    1. Telescoped `x_0 -> x_2` identity (subtraction-free over `Nat`).
    2. `m_0`-parameterized `2^(r_0 + r_1 + k_1) * x_2` identity.
    3. Multiplicative height bound `2^(k_0 + r_0 + k_1 + r_1) * x_2 < ...`. -/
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

/-- Sum of `f : Fin n → Nat`. -/
def finSum : (n : Nat) → (Fin n → Nat) → Nat
  | 0, _ => 0
  | n + 1, f => finSum n (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩) + f ⟨n, Nat.lt_succ_self n⟩

/-- Count of indices `i : Fin n` with `f i < T`. -/
def countLt : (n : Nat) → (Fin n → Nat) → Nat → Nat
  | 0, _, _ => 0
  | n + 1, f, T =>
      countLt n (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩) T +
      (if f ⟨n, Nat.lt_succ_self n⟩ < T then 1 else 0)

theorem countLt_le (n : Nat) (f : Fin n → Nat) (T : Nat) : countLt n f T ≤ n := by
  induction n with
  | zero => simp [countLt]
  | succ n ih =>
      unfold countLt
      have h_ih := ih (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩)
      split <;> omega

theorem finSum_ge_of_forall (L : Nat) (f : Fin L → Nat) (B : Nat) (h : ∀ i : Fin L, B ≤ f i) :
    L * B ≤ finSum L f := by
  induction L with
  | zero => simp [finSum]
  | succ n ih =>
      unfold finSum
      have h_ih := ih (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩) (fun i => h ⟨i.1, Nat.lt_succ_of_lt i.2⟩)
      have h_last := h ⟨n, Nat.lt_succ_self n⟩
      rw [Nat.succ_mul]
      omega

/-- **Pigeonhole Minimum Step Bound:** If `L ≥ 1` and `finSum L f < L * T`, then some `f i < T`. -/
theorem pigeonhole_min_lt (L : Nat) (f : Fin L → Nat) (T : Nat) (_hL : 1 ≤ L)
    (h_sum : finSum L f < L * T) :
    ∃ i : Fin L, f i < T := by
  induction L with
  | zero => omega
  | succ n ih =>
      unfold finSum at h_sum
      by_cases h_last : f ⟨n, Nat.lt_succ_self n⟩ < T
      · exact ⟨⟨n, Nat.lt_succ_self n⟩, h_last⟩
      · have hn : 1 ≤ n := by
          cases n with
          | zero =>
              simp only [finSum, Nat.zero_add, Nat.one_mul] at h_sum
              exact absurd h_sum h_last
          | succ m => omega
        have h_sub : finSum n (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩) < n * T := by
          rw [Nat.succ_mul] at h_sum
          omega
        obtain ⟨j, hj⟩ := ih (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩) hn h_sub
        exact ⟨⟨j.1, Nat.lt_succ_of_lt j.2⟩, hj⟩

/-- Every index not counted in `countLt L f T` contributes at least `T` to `finSum L f`. -/
theorem finSum_ge_compl_mul (L : Nat) (f : Fin L → Nat) (T : Nat) :
    (L - countLt L f T) * T ≤ finSum L f := by
  induction L with
  | zero => simp [finSum, countLt]
  | succ n ih =>
      unfold finSum countLt
      have h_le := countLt_le n (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩) T
      have h_ih := ih (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩)
      split
      · have h_sub : n + 1 - (countLt n (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩) T + 1) =
            n - countLt n (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩) T := by omega
        rw [h_sub]
        omega
      · next h_ge =>
        have h_not : T ≤ f ⟨n, Nat.lt_succ_self n⟩ := Nat.le_of_not_lt h_ge
        have h_sub : n + 1 - (countLt n (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩) T + 0) =
            (n - countLt n (fun i => f ⟨i.1, Nat.lt_succ_of_lt i.2⟩) T) + 1 := by omega
        rw [h_sub, Nat.add_mul, Nat.one_mul]
        omega

/-- **Exact Pigeonhole Pin-Count Lemma (`pigeonhole_pin_count`):**
    If `p < L` and `finSum L f < (L - p) * T`, then at least `p + 1` indices satisfy `f i < T`. -/
theorem pigeonhole_pin_count (L p : Nat) (f : Fin L → Nat) (T : Nat)
    (_hp : p < L) (h_sum : finSum L f < (L - p) * T) :
    p + 1 ≤ countLt L f T := by
  have h_comp := finSum_ge_compl_mul L f T
  have h_le := countLt_le L f T
  have h_mul : (L - countLt L f T) * T < (L - p) * T := Nat.lt_of_le_of_lt h_comp h_sum
  by_cases h_bad : countLt L f T ≤ p
  · have h_mon : (L - p) * T ≤ (L - countLt L f T) * T :=
      Nat.mul_le_mul_right T (by omega)
    omega
  · omega

/-- **1-Circuit Divisibility Pinch (`one_circuit_pinch_nat`):**
    Any 1-circuit with `x + 1 = m * 2^k`, `m * 3^k = 2^r * x + 1`, `k ≥ 1`, `x ≥ 1`
    forces `3^k < 2^(k + r)`, `(2^(k + r) - 3^k) * x = 3^k - 2^k`,
    `(2^(k + r) - 3^k) ∣ (3^k - 2^k)`, and `x ≤ 3^k - 2^k`. -/
theorem one_circuit_pinch_nat
    (x m k r : Nat)
    (hk : 1 ≤ k)
    (_hx : 1 ≤ x)
    (h1 : x + 1 = m * 2 ^ k)
    (h2 : m * 3 ^ k = 2 ^ r * x + 1) :
    3 ^ k < 2 ^ (k + r) ∧
    (2 ^ (k + r) - 3 ^ k) * x = 3 ^ k - 2 ^ k ∧
    (2 ^ (k + r) - 3 ^ k) ∣ (3 ^ k - 2 ^ k) ∧
    x ≤ 3 ^ k - 2 ^ k := by
  have h_step := (syr_block_step x x m k r h1 h2).2.1
  have h2_lt_3 : 2 ^ k < 3 ^ k := by
    cases k with
    | zero => omega
    | succ k' =>
        have h_pow : 2 ^ k' ≤ 3 ^ k' := pow2_le_pow3 k'
        have h2p : 1 ≤ 2 ^ k' := pow2_pos k'
        rw [Nat.pow_succ, Nat.pow_succ]
        omega
  have h_gap_pos : 1 ≤ 3 ^ k - 2 ^ k := by omega
  have h_lt_rhs : 3 ^ k * x < 2 ^ (k + r) * x := by omega
  have h_den_lt : 3 ^ k < 2 ^ (k + r) := by
    by_cases h_le : 2 ^ (k + r) ≤ 3 ^ k
    · have h_mul_le := Nat.mul_le_mul_right x h_le
      omega
    · omega
  have h_eq : (2 ^ (k + r) - 3 ^ k) * x = 3 ^ k - 2 ^ k := by
    rw [Nat.sub_mul]
    omega
  have h_dvd : (2 ^ (k + r) - 3 ^ k) ∣ (3 ^ k - 2 ^ k) := ⟨x, h_eq.symm⟩
  have h_x_le : x ≤ 3 ^ k - 2 ^ k := by
    have hD_pos : 1 ≤ 2 ^ (k + r) - 3 ^ k := by omega
    have h_le := Nat.le_mul_of_pos_left x hD_pos
    omega
  exact ⟨h_den_lt, h_eq, h_dvd, h_x_le⟩

/-- **1-Circuit `k = 1` Kill Helper (`one_circuit_k1_unique`):**
    Any 1-circuit with `k = 1` and `x ≥ 1` must be the trivial cycle `r = 1, x = 1`. -/
theorem one_circuit_k1_unique
    (x m r : Nat)
    (hx : 1 ≤ x)
    (h1 : x + 1 = m * 2 ^ 1)
    (h2 : m * 3 ^ 1 = 2 ^ r * x + 1) :
    r = 1 ∧ x = 1 := by
  have hp := one_circuit_pinch_nat x m 1 r (by decide) hx h1 h2
  have hx_le : x ≤ 1 := by
    have h_bound := hp.2.2.2
    have h32 : 3 ^ 1 - 2 ^ 1 = 1 := by decide
    omega
  have hx_eq : x = 1 := by omega
  have h_eq := hp.2.1
  rw [hx_eq] at h_eq
  have h_pow : 2 ^ (1 + r) = 4 := by
    have : 3 ^ 1 - 2 ^ 1 = 1 := by decide
    have : 3 ^ 1 = 3 := by decide
    omega
  have hr_eq : r = 1 := by
    cases r with
    | zero => simp at h_pow
    | succ r' =>
        cases r' with
        | zero => rfl
        | succ r'' =>
            have h_ge : 8 ≤ 2 ^ (1 + (r'' + 2)) := by
              have h_exp : 1 + (r'' + 2) = r'' + 3 := by omega
              rw [h_exp, Nat.pow_add]
              have hp2 : 1 ≤ 2 ^ r'' := pow2_pos r''
              have : 2 ^ 3 = 8 := by decide
              omega
            have h_eq4 : 2 ^ (1 + (r'' + 2)) = 4 := h_pow
            omega
  exact ⟨hr_eq, hx_eq⟩

#print axioms syr_block_step
#print axioms syr_block_divisibility
#print axioms g2_carry_collapse
#print axioms syr_two_block_step
#print axioms finSum_ge_of_forall
#print axioms pigeonhole_min_lt
#print axioms pigeonhole_pin_count
#print axioms one_circuit_pinch_nat
#print axioms one_circuit_k1_unique

end Collatz.CycleChainG2
