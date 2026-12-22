/-!
# Stage 202: First-Dip Surplus Identity & NAF Soliton Decoupling (Pure Lean 4 Core)

Zero `Mathlib` imports and zero `sorry`s; checks in < 1s via
`lean topology-lab/lean/CollatzCore/CollatzCore/SolitonSurplus.lean`
(run directly with `lean` to avoid fetching/building Mathlib via `lake`).

Proves unconditionally:
  1. `first_dip_surplus_identity`       : `(2^S - q^j) * x0 + 2^(S+1) * ((xj - x0)/2) = W`
  2. `first_dip_cycle_forced`           : `W < 2^(S+1) → xj = x0` (`m = 0` exact cycle)
  3. `first_dip_cycle_forced_small_j`   : `j ≤ 2*q ∧ W ≤ j * q^(j-1) → xj = x0`
  4. `naf_sector_A_pos` / `naf_sector_A_neg` : `j*(2^a ± 2^b + 1) = 1` for `b ≥ 2, a ≥ b + 2`
  5. `iterT_periodic` & `naf_sector_B1_decoupling` :
     `oddCount (2^a + 2^b - 1) S = oddCount (2^b - 1) S` for all `a ≥ S, b ≥ 1`.
-/

namespace Collatz.SolitonSurplus

/-- Accelerated Collatz map on `Nat` (matches `CollatzCore.Basic.T`). -/
def T (n : Nat) : Nat :=
  if n % 2 = 0 then n / 2 else (3 * n + 1) / 2

/-- `k`-fold iterate of `T`. -/
def iterT : Nat → Nat → Nat
  | 0, n => n
  | k + 1, n => T (iterT k n)

/-- Number of odd iterates among `n, T n, ..., T^[k-1] n`. -/
def oddCount (n : Nat) : Nat → Nat
  | 0 => 0
  | k + 1 => oddCount n k + (iterT k n) % 2

theorem T_even {x : Nat} (h : x % 2 = 0) : T x = x / 2 := by
  simp [T, h]

theorem T_odd {x : Nat} (h : x % 2 = 1) : T x = (3 * x + 1) / 2 := by
  have hne : x % 2 ≠ 0 := by omega
  simp [T, hne]

/-! ## Part 1: First-Dip Surplus Identity & Cycle-Forcing Law -/

/-- Exact first-dip surplus identity: setting `m = (xj - x0) / 2`,
    `2^S * xj = q^j * x0 + W` with odd `x0 ≤ xj` and `q^j < 2^S` gives
    `(2^S - q^j) * x0 + 2^(S+1) * m = W`. -/
theorem first_dip_surplus_identity
    (q j S x0 xj W : Nat)
    (h_dip : q ^ j < 2 ^ S)
    (h_eq : 2 ^ S * xj = q ^ j * x0 + W)
    (hx0_odd : x0 % 2 = 1)
    (hxj_odd : xj % 2 = 1)
    (hle : x0 ≤ xj) :
    (2 ^ S - q ^ j) * x0 + 2 ^ (S + 1) * ((xj - x0) / 2) = W ∧
    xj = x0 + 2 * ((xj - x0) / 2) := by
  have hxj_eq : xj = x0 + 2 * ((xj - x0) / 2) := by omega
  refine ⟨?_, hxj_eq⟩
  have hpow : 2 ^ (S + 1) = 2 ^ S * 2 := Nat.pow_succ 2 S
  have hle_pow : q ^ j ≤ 2 ^ S := Nat.le_of_lt h_dip
  have hsplit : 2 ^ S * x0 = (2 ^ S - q ^ j) * x0 + q ^ j * x0 := by
    calc 2 ^ S * x0
        = ((2 ^ S - q ^ j) + q ^ j) * x0 := by rw [Nat.sub_add_cancel hle_pow]
      _ = (2 ^ S - q ^ j) * x0 + q ^ j * x0 := Nat.add_mul _ _ _
  have h_lhs : 2 ^ S * xj = ((2 ^ S - q ^ j) * x0 + 2 ^ (S + 1) * ((xj - x0) / 2)) + q ^ j * x0 := by
    calc 2 ^ S * xj
        = 2 ^ S * (x0 + 2 * ((xj - x0) / 2)) := by rw [← hxj_eq]
      _ = 2 ^ S * x0 + 2 ^ S * (2 * ((xj - x0) / 2)) := Nat.mul_add _ _ _
      _ = ((2 ^ S - q ^ j) * x0 + q ^ j * x0) + (2 ^ S * 2) * ((xj - x0) / 2) := by
            rw [hsplit, Nat.mul_assoc]
      _ = ((2 ^ S - q ^ j) * x0 + 2 ^ (S + 1) * ((xj - x0) / 2)) + q ^ j * x0 := by
            rw [← hpow]; omega
  rw [h_lhs, Nat.add_comm (q ^ j * x0) W] at h_eq
  exact Nat.add_right_cancel h_eq

/-- Whenever `W < 2^(S+1)`, any odd survivor `xj ≥ x0` at first dip `2^S > q^j`
    is forced to have `m = 0`, i.e., `xj = x0` (exact cycle). -/
theorem first_dip_cycle_forced
    (q j S x0 xj W : Nat)
    (h_dip : q ^ j < 2 ^ S)
    (h_eq : 2 ^ S * xj = q ^ j * x0 + W)
    (hx0_odd : x0 % 2 = 1)
    (hxj_odd : xj % 2 = 1)
    (hle : x0 ≤ xj)
    (hW : W < 2 ^ (S + 1)) :
    xj = x0 := by
  have ⟨h_id, h_xj⟩ := first_dip_surplus_identity q j S x0 xj W h_dip h_eq hx0_odd hxj_odd hle
  by_cases hm : (xj - x0) / 2 = 0
  · rw [h_xj, hm]; omega
  · have hm_pos : 1 ≤ (xj - x0) / 2 := by omega
    have hmul : 2 ^ (S + 1) * 1 ≤ 2 ^ (S + 1) * ((xj - x0) / 2) :=
      Nat.mul_le_mul_left (2 ^ (S + 1)) hm_pos
    omega

/-- Unconditional cycle-forcing corollary for `j ≤ 2*q` (`j ≤ 6` for `q=3`, `j ≤ 10` for `q=5`):
    ballot bound `W ≤ j * q^(j-1)` already implies `W < 2^(S+1)` and hence `xj = x0`. -/
theorem first_dip_cycle_forced_small_j
    (q j S x0 xj W : Nat)
    (hj : 1 ≤ j)
    (hj_le : j ≤ 2 * q)
    (h_dip : q ^ j < 2 ^ S)
    (h_eq : 2 ^ S * xj = q ^ j * x0 + W)
    (hx0_odd : x0 % 2 = 1)
    (hxj_odd : xj % 2 = 1)
    (hle : x0 ≤ xj)
    (hW_bound : W ≤ j * q ^ (j - 1)) :
    xj = x0 := by
  have h1 : j * q ^ (j - 1) ≤ (2 * q) * q ^ (j - 1) :=
    Nat.mul_le_mul_right (q ^ (j - 1)) hj_le
  have hqpow : q * q ^ (j - 1) = q ^ j := by
    have hj_succ : (j - 1) + 1 = j := by omega
    calc q * q ^ (j - 1)
        = q ^ (j - 1) * q := Nat.mul_comm _ _
      _ = q ^ ((j - 1) + 1) := (Nat.pow_succ q (j - 1)).symm
      _ = q ^ j := by rw [hj_succ]
  have h2 : (2 * q) * q ^ (j - 1) = 2 * q ^ j := by
    rw [Nat.mul_assoc, hqpow]
  have h3 : 2 * q ^ j < 2 * 2 ^ S := Nat.mul_lt_mul_of_pos_left h_dip (by omega)
  have hpow : 2 ^ (S + 1) = 2 * 2 ^ S := by rw [Nat.pow_succ, Nat.mul_comm]
  have hW : W < 2 ^ (S + 1) := by omega
  exact first_dip_cycle_forced q j S x0 xj W h_dip h_eq hx0_odd hxj_odd hle hW

/-! ## Part 2: NAF Weight-3 Sector A Instant Dip (`s0 = +1`) -/

private theorem two_pow_mul4 (k : Nat) (hk : 2 ≤ k) : ∃ m, 2 ^ k = 4 * m ∧ m ≥ 1 := by
  have hk_eq : (k - 2) + 2 = k := by omega
  refine ⟨2 ^ (k - 2), ?_, Nat.one_le_pow (k - 2) 2 (by omega)⟩
  calc 2 ^ k
      = 2 ^ ((k - 2) + 2) := by rw [hk_eq]
    _ = 2 ^ (k - 2) * 2 ^ 2 := Nat.pow_add 2 (k - 2) 2
    _ = 4 * 2 ^ (k - 2) := by rw [Nat.mul_comm]

/-- Sector A (+): `x = 2^a + 2^b + 1` satisfies `x % 4 = 1` and `(3*x + 1)/4 < x`. -/
theorem naf_sector_A_pos (a b : Nat) (hb : 2 ≤ b) (hab : b + 2 ≤ a) :
    let x := 2 ^ a + 2 ^ b + 1
    x % 4 = 1 ∧ (3 * x + 1) % 4 = 0 ∧ (3 * x + 1) / 4 < x := by
  have ⟨ma, ha, hma⟩ := two_pow_mul4 a (by omega)
  have ⟨mb, hb4, hmb⟩ := two_pow_mul4 b hb
  dsimp only
  rw [ha, hb4]
  omega

/-- Sector A (-): `x = 2^a - 2^b + 1` satisfies `x % 4 = 1` and `(3*x + 1)/4 < x`. -/
theorem naf_sector_A_neg (a b : Nat) (hb : 2 ≤ b) (hab : b + 2 ≤ a) :
    let x := 2 ^ a - 2 ^ b + 1
    x % 4 = 1 ∧ (3 * x + 1) % 4 = 0 ∧ (3 * x + 1) / 4 < x := by
  have ha_sub : (a - 2) + 2 = a := by omega
  have hb_sub : (b - 2) + 2 = b := by omega
  have hle_exp : b - 2 + 2 ≤ a - 2 := by omega
  have hle_m : 4 * 2 ^ (b - 2) ≤ 2 ^ (a - 2) := by
    have hp := Nat.pow_le_pow_right (n := 2) (by omega : 0 < 2) hle_exp
    simpa [Nat.pow_add, Nat.mul_comm] using hp
  have ⟨ma, ha, hma⟩ := two_pow_mul4 a (by omega)
  have ⟨mb, hb4, hmb⟩ := two_pow_mul4 b hb
  have h_gap : 2 ^ b + 4 ≤ 2 ^ a := by
    have h4 : 2 ^ b ≤ 2 ^ (a - 2) := by
      calc 2 ^ b = 2 ^ ((b - 2) + 2) := by rw [hb_sub]
        _ = 4 * 2 ^ (b - 2) := by rw [Nat.pow_add, Nat.mul_comm]
        _ ≤ 2 ^ (a - 2) := hle_m
    have h_a : 2 ^ a = 4 * 2 ^ (a - 2) := by
      calc 2 ^ a = 2 ^ ((a - 2) + 2) := by rw [ha_sub]
        _ = 4 * 2 ^ (a - 2) := by rw [Nat.pow_add, Nat.mul_comm]
    have h_m_pos : 1 ≤ 2 ^ (a - 2) := Nat.one_le_pow _ 2 (by omega)
    have h_b_pos : 4 ≤ 2 ^ b := by rw [hb4]; omega
    omega
  dsimp only
  have h_diff_4 : (2 ^ a - 2 ^ b) = 4 * (ma - mb) := by omega
  have h_ma_mb : 1 ≤ ma - mb := by omega
  omega

/-! ## Part 3: Periodic Translation & NAF Weight-3 Sector B1 Decoupling -/

private theorem oddCount_succ_mod {n k : Nat} :
    oddCount n (k + 1) = oddCount n k + (iterT k n) % 2 := rfl

private theorem iterT_step_periodic (k u r : Nat) :
    T (2 ^ (k + 1) * u + r) = 2 ^ k * (if r % 2 = 0 then u else 3 * u) + T r ∧
    (2 ^ (k + 1) * u + r) % 2 = r % 2 := by
  have hpow : 2 ^ (k + 1) * u = 2 * (2 ^ k * u) := by
    rw [Nat.pow_succ, Nat.mul_comm (2 ^ k) 2, Nat.mul_assoc]
  rw [hpow]
  have hmod : (2 * (2 ^ k * u) + r) % 2 = r % 2 := by omega
  refine ⟨?_, hmod⟩
  rcases Nat.mod_two_eq_zero_or_one r with hr | hr
  · have h_ev : (2 * (2 ^ k * u) + r) % 2 = 0 := by omega
    have h_if : (if r % 2 = 0 then u else 3 * u) = u := by simp [hr]
    rw [T_even h_ev, T_even hr, h_if]
    omega
  · have h_odd : (2 * (2 ^ k * u) + r) % 2 = 1 := by omega
    have h_if : (if r % 2 = 0 then u else 3 * u) = 3 * u := by simp [hr]
    have hm_mul : 2 ^ k * (3 * u) = 3 * (2 ^ k * u) := by
      rw [← Nat.mul_assoc, Nat.mul_comm (2 ^ k) 3, Nat.mul_assoc]
    rw [T_odd h_odd, T_odd hr, h_if, hm_mul]
    omega

/-- Exact periodic translation of `iterT` and `oddCount` modulo `2^k`:
    holds for EVERY integer `u, r` without assuming any hypothesis on `r`. -/
theorem iterT_periodic (k u r : Nat) :
    iterT k (2 ^ k * u + r) = 3 ^ (oddCount r k) * u + iterT k r ∧
    oddCount (2 ^ k * u + r) k = oddCount r k := by
  induction k generalizing u r with
  | zero => simp [iterT, oddCount]
  | succ k ih =>
    have ⟨hT_step, h_mod⟩ := iterT_step_periodic k u r
    have h_shift : ∀ m n, iterT (m + 1) n = iterT m (T n) := by
      intro m
      induction m with
      | zero => intro n; rfl
      | succ m ihm =>
        intro n
        change T (iterT (m + 1) n) = T (iterT m (T n))
        rw [ihm n]
    have h_oc_shift : ∀ m n, oddCount n (m + 1) = n % 2 + oddCount (T n) m := by
      intro m
      induction m with
      | zero => intro n; simp [oddCount, iterT]
      | succ m ihm =>
        intro n
        have h1 : oddCount n (m + 2) = oddCount n (m + 1) + (iterT (m + 1) n) % 2 := rfl
        have h2 : oddCount (T n) (m + 1) = oddCount (T n) m + (iterT m (T n)) % 2 := rfl
        rw [h1, ihm n, h2, h_shift m n]
        omega
    have ⟨ih_iter, ih_oc⟩ := ih (if r % 2 = 0 then u else 3 * u) (T r)
    rw [h_shift k (2 ^ (k + 1) * u + r), h_shift k r, hT_step, ih_iter]
    rw [h_oc_shift k (2 ^ (k + 1) * u + r), h_oc_shift k r, h_mod, hT_step, ih_oc]
    refine ⟨?_, rfl⟩
    rcases Nat.mod_two_eq_zero_or_one r with hr | hr
    · have h_if : (if r % 2 = 0 then u else 3 * u) = u := by simp [hr]
      rw [h_if, hr, Nat.zero_add]
    · have h_if : (if r % 2 = 0 then u else 3 * u) = 3 * u := by simp [hr]
      rw [h_if, hr, Nat.add_comm 1 (oddCount (T r) k)]
      rw [Nat.pow_succ, Nat.mul_assoc, Nat.mul_comm 3 u]

/-- NAF Weight-3 Sector B1 Decoupling (`x0 = 2^a + 2^b - 1`):
    for ANY `S ≤ a` and `b ≥ 1`, the first `S` parity counts equal those of `2^b - 1`. -/
theorem naf_sector_B1_decoupling (a b S : Nat) (_hb : 1 ≤ b) (hSa : S ≤ a) :
    let x0 := 2 ^ a + 2 ^ b - 1
    let r := 2 ^ b - 1
    oddCount x0 S = oddCount r S ∧
    iterT S x0 = 3 ^ (oddCount r S) * 2 ^ (a - S) + iterT S r := by
  have ha_ge1 : 1 ≤ 2 ^ a := Nat.one_le_pow a 2 (by omega)
  have hb_ge1 : 1 ≤ 2 ^ b := Nat.one_le_pow b 2 (by omega)
  have hS_sub : S + (a - S) = a := by omega
  have hx0_eq : 2 ^ a + 2 ^ b - 1 = 2 ^ S * 2 ^ (a - S) + (2 ^ b - 1) := by
    have h2a : 2 ^ a = 2 ^ S * 2 ^ (a - S) := by
      calc 2 ^ a = 2 ^ (S + (a - S)) := by rw [hS_sub]
        _ = 2 ^ S * 2 ^ (a - S) := Nat.pow_add 2 S (a - S)
    omega
  dsimp only
  rw [hx0_eq]
  have ⟨h1, h2⟩ := iterT_periodic S (2 ^ (a - S)) (2 ^ b - 1)
  exact ⟨h2, h1⟩

#print axioms first_dip_surplus_identity
#print axioms first_dip_cycle_forced
#print axioms first_dip_cycle_forced_small_j
#print axioms naf_sector_A_pos
#print axioms naf_sector_A_neg
#print axioms iterT_periodic
#print axioms naf_sector_B1_decoupling

end Collatz.SolitonSurplus
