/-!
# Stage 204: Exact 2-Adic Class I Caps & Pure Mersenne-3 Universal Dip Theorems (Pure Lean 4 Core)

Zero `Mathlib` imports and zero `sorry`s; checks in < 1s via
`lean topology-lab/lean/CollatzCore/CollatzCore/CrashResonance.lean`
(run directly with `lean` to avoid fetching/building Mathlib via `lake`).

Proves unconditionally for all `k` / `r`:
  1. `pow3_even_mod8`, `pow3_odd_mod8`   : exact period-2 mod-8 orbit of `3^k`.
  2. `crash_91_v2_cap` (`k ≥ 4`)        : `¬ (16 ∣ (2 * 3^k - 90))` (`v2 ≤ 3`).
  3. `crash_61_v2_cap` (`k ≥ 3`)        : `¬ (32 ∣ (4 * 3^k - 60))` (`v2 ≤ 4`).
  4. `crash_41_v2_cap` (`k ≥ 2`)        : `¬ (64 ∣ (8 * 3^k - 40))` (`v2 ≤ 5`).
  5. `mersenne3_m1_dip` (`k ≥ 1`)       : `j*(2 * 3^k - 1) = 1` unconditionally.
  6. `mersenne3_m2_even_dip` (`r ≥ 1`)  : `j*(4 * 3^(2*r) - 1) = 2` unconditionally.
  7. `mersenne3_m2_odd_dip` (all `r`)   : `j*(4 * 3^(2*r+1) - 1) = 3` unconditionally.
-/

namespace Collatz.CrashResonance

/-! ## 1. Mod-2 and Mod-8 Laws for `3^k` -/

theorem pow3_pos (k : Nat) : 1 ≤ 3 ^ k := by
  induction k with
  | zero => decide
  | succ k ih =>
    rw [Nat.pow_succ]
    omega

theorem pow3_odd (k : Nat) : 3 ^ k % 2 = 1 := by
  induction k with
  | zero => decide
  | succ k ih =>
    rw [Nat.pow_succ, Nat.mul_mod, ih]

theorem pow3_even_mod8 (r : Nat) : 3 ^ (2 * r) % 8 = 1 := by
  induction r with
  | zero => decide
  | succ r ih =>
    have hexp : 2 * (r + 1) = 2 * r + 2 := by omega
    rw [hexp, Nat.pow_add, Nat.mul_mod, ih]

theorem pow3_odd_mod8 (r : Nat) : 3 ^ (2 * r + 1) % 8 = 3 := by
  rw [Nat.pow_succ, Nat.mul_mod, pow3_even_mod8 r]

theorem pow3_mod8_cases (k : Nat) : 3 ^ k % 8 = 1 ∨ 3 ^ k % 8 = 3 := by
  by_cases h : k % 2 = 0
  · have hk : k = 2 * (k / 2) := by omega
    rw [hk]
    exact Or.inl (pow3_even_mod8 (k / 2))
  · have hk : k = 2 * (k / 2) + 1 := by omega
    rw [hk]
    exact Or.inr (pow3_odd_mod8 (k / 2))

theorem pow3_ge_pow_base {a b : Nat} (h : a ≤ b) : 3 ^ a ≤ 3 ^ b :=
  Nat.pow_le_pow_right (by decide) h

/-! ## 2. Class I Universal 2-Adic Resonance Caps (`u = 5`) -/

theorem crash_91_v2_cap (k : Nat) (hk : k ≥ 4) :
    2 * 3 ^ k ≥ 91 ∧ ¬ (16 ∣ (2 * 3 ^ k - 90)) := by
  have hpow : 3 ^ 4 ≤ 3 ^ k := pow3_ge_pow_base hk
  have h34 : 3 ^ 4 = 81 := by decide
  have hge90 : 3 ^ k ≥ 45 := by omega
  refine ⟨by omega, ?_⟩
  have hfac : 2 * 3 ^ k - 90 = 2 * (3 ^ k - 45) := by omega
  rw [hfac]
  intro hdvd
  rcases hdvd with ⟨q, hq⟩
  have h8 : (3 ^ k - 45) % 8 = 0 := by omega
  rcases pow3_mod8_cases k with hm | hm <;> omega

theorem crash_61_v2_cap (k : Nat) (hk : k ≥ 3) :
    4 * 3 ^ k ≥ 61 ∧ ¬ (32 ∣ (4 * 3 ^ k - 60)) := by
  have hpow : 3 ^ 3 ≤ 3 ^ k := pow3_ge_pow_base hk
  have h33 : 3 ^ 3 = 27 := by decide
  have hge15 : 3 ^ k ≥ 15 := by omega
  refine ⟨by omega, ?_⟩
  have hfac : 4 * 3 ^ k - 60 = 4 * (3 ^ k - 15) := by omega
  rw [hfac]
  intro hdvd
  rcases hdvd with ⟨q, hq⟩
  have h8 : (3 ^ k - 15) % 8 = 0 := by omega
  rcases pow3_mod8_cases k with hm | hm <;> omega

theorem crash_41_v2_cap (k : Nat) (hk : k ≥ 2) :
    8 * 3 ^ k ≥ 41 ∧ ¬ (64 ∣ (8 * 3 ^ k - 40)) := by
  have hpow : 3 ^ 2 ≤ 3 ^ k := pow3_ge_pow_base hk
  have h32 : 3 ^ 2 = 9 := by decide
  have hge5 : 3 ^ k ≥ 5 := by omega
  refine ⟨by omega, ?_⟩
  have hfac : 8 * 3 ^ k - 40 = 8 * (3 ^ k - 5) := by omega
  rw [hfac]
  intro hdvd
  rcases hdvd with ⟨q, hq⟩
  have h8 : (3 ^ k - 5) % 8 = 0 := by omega
  rcases pow3_mod8_cases k with hm | hm <;> omega

/-! ## 3. Pure Mersenne-3 Universal First-Dip Theorems (`2^m * 3^k - 1`) -/

/-- For all `k ≥ 1`, `x0 = 2 * 3^k - 1` dips on step `j* = 1`. -/
theorem mersenne3_m1_dip (k : Nat) (hk : k ≥ 1) :
    4 ∣ (3 * (2 * 3 ^ k - 1) + 1) ∧
    (3 * (2 * 3 ^ k - 1) + 1) / 4 < 2 * 3 ^ k - 1 := by
  have hpow : 3 ^ 1 ≤ 3 ^ k := pow3_ge_pow_base hk
  have h31 : 3 ^ 1 = 3 := by decide
  have hx0_ge : 2 * 3 ^ k - 1 ≥ 5 := by omega
  have hnext : 3 * (2 * 3 ^ k - 1) + 1 = 2 * (3 ^ (k + 1) - 1) := by
    rw [Nat.pow_succ]
    have hp := pow3_pos k
    omega
  have hodd := pow3_odd (k + 1)
  have hp1 := pow3_pos (k + 1)
  refine ⟨?_, ?_⟩
  · refine ⟨(3 ^ (k + 1) - 1) / 2, ?_⟩
    rw [hnext]
    omega
  · exact Nat.div_lt_of_lt_mul (by omega)

/-- For all `r ≥ 1`, `x0 = 4 * 3^(2*r) - 1` dips on step `j* = 2`. -/
theorem mersenne3_m2_even_dip (r : Nat) (hr : r ≥ 1) :
    let x0 := 4 * 3 ^ (2 * r) - 1
    let x1 := (3 * x0 + 1) / 2
    x0 < x1 ∧
    16 ∣ (3 * x1 + 1) ∧
    (3 * x1 + 1) / 16 < x0 := by
  have hpow : 3 ^ 2 ≤ 3 ^ (2 * r) := pow3_ge_pow_base (by omega)
  have h32 : 3 ^ 2 = 9 := by decide
  have hx0_ge : 4 * 3 ^ (2 * r) - 1 ≥ 35 := by omega
  have hx1_eq : (3 * (4 * 3 ^ (2 * r) - 1) + 1) / 2 = 2 * 3 ^ (2 * r + 1) - 1 := by
    rw [Nat.pow_succ]
    have hp := pow3_pos (2 * r)
    omega
  have hx1_gt : 4 * 3 ^ (2 * r) - 1 < (3 * (4 * 3 ^ (2 * r) - 1) + 1) / 2 := by
    rw [hx1_eq, Nat.pow_succ]
    have hp := pow3_pos (2 * r)
    omega
  have h3x1_eq : 3 * ((3 * (4 * 3 ^ (2 * r) - 1) + 1) / 2) + 1 = 2 * (3 ^ (2 * (r + 1)) - 1) := by
    rw [hx1_eq]
    have hexp : 2 * (r + 1) = (2 * r + 1) + 1 := by omega
    rw [hexp, Nat.pow_succ]
    have hp := pow3_pos (2 * r + 1)
    omega
  have hmod8 := pow3_even_mod8 (r + 1)
  have hp2 := pow3_pos (2 * (r + 1))
  refine ⟨hx1_gt, ?_, ?_⟩
  · refine ⟨(3 ^ (2 * (r + 1)) - 1) / 8, ?_⟩
    rw [h3x1_eq]
    omega
  · apply Nat.div_lt_of_lt_mul
    rw [h3x1_eq]
    have hexp : 2 * (r + 1) = 2 * r + 2 := by omega
    rw [hexp, Nat.pow_add]
    have h9 : 3 ^ 2 = 9 := by decide
    rw [h9]
    omega

/-- For all `r`, `x0 = 4 * 3^(2*r+1) - 1` climbs once (`v2=2` on step 2), then dips at `j* = 3`. -/
theorem mersenne3_m2_odd_dip (r : Nat) :
    let x0 := 4 * 3 ^ (2 * r + 1) - 1
    let x1 := (3 * x0 + 1) / 2
    let x2 := (3 * x1 + 1) / 4
    x0 < x1 ∧
    (4 ∣ (3 * x1 + 1) ∧ ¬ (8 ∣ (3 * x1 + 1))) ∧
    x0 < x2 ∧
    x2 % 4 = 1 ∧
    4 ∣ (3 * x2 + 1) ∧
    (3 * x2 + 1) / 4 < x0 := by
  have hp0 : 1 ≤ 3 ^ (2 * r + 1) := pow3_pos (2 * r + 1)
  have hx1_eq : (3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2 = 2 * 3 ^ (2 * r + 2) - 1 := by
    have hexp : 2 * r + 2 = (2 * r + 1) + 1 := by omega
    rw [hexp, Nat.pow_succ]
    omega
  have hx1_gt : 4 * 3 ^ (2 * r + 1) - 1 < (3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2 := by
    rw [hx1_eq]
    have hexp : 2 * r + 2 = (2 * r + 1) + 1 := by omega
    rw [hexp, Nat.pow_succ]
    omega
  have h3x1_eq :
      3 * ((3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2) + 1 = 2 * (3 ^ (2 * (r + 1) + 1) - 1) := by
    rw [hx1_eq]
    have hexp : 2 * (r + 1) + 1 = (2 * r + 2) + 1 := by omega
    rw [hexp, Nat.pow_succ]
    have hp := pow3_pos (2 * r + 2)
    omega
  have hmod8 := pow3_odd_mod8 (r + 1)
  have hp3 : 1 ≤ 3 ^ (2 * (r + 1) + 1) := pow3_pos (2 * (r + 1) + 1)
  have hdvd4 : 4 ∣ (3 * ((3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2) + 1) := by
    rw [h3x1_eq]
    refine ⟨(3 ^ (2 * (r + 1) + 1) - 1) / 2, ?_⟩
    omega
  have hndvd8 : ¬ (8 ∣ (3 * ((3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2) + 1)) := by
    rw [h3x1_eq]
    intro h
    rcases h with ⟨q, hq⟩
    omega
  have hx2_eq :
      (3 * ((3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2) + 1) / 4 =
      (3 ^ (2 * (r + 1) + 1) - 1) / 2 := by
    rw [h3x1_eq]
    omega
  have hpow3_rel : 3 ^ (2 * (r + 1) + 1) = 9 * 3 ^ (2 * r + 1) := by
    have hexp : 2 * (r + 1) + 1 = (2 * r + 1) + 2 := by omega
    rw [hexp, Nat.pow_add]
    have h9 : 3 ^ 2 = 9 := by decide
    omega
  have hx2_gt :
      4 * 3 ^ (2 * r + 1) - 1 <
      (3 * ((3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2) + 1) / 4 := by
    rw [hx2_eq, hpow3_rel]
    omega
  have hx2_mod4 :
      ((3 * ((3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2) + 1) / 4) % 4 = 1 := by
    rw [hx2_eq]
    omega
  have hdvd_x2 :
      4 ∣ (3 * ((3 * ((3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2) + 1) / 4) + 1) := by
    refine ⟨(3 * ((3 * ((3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2) + 1) / 4) + 1) / 4, ?_⟩
    omega
  have hdip3 :
      (3 * ((3 * ((3 * (4 * 3 ^ (2 * r + 1) - 1) + 1) / 2) + 1) / 4) + 1) / 4 <
      4 * 3 ^ (2 * r + 1) - 1 := by
    apply Nat.div_lt_of_lt_mul
    rw [hx2_eq, hpow3_rel]
    omega
  exact ⟨hx1_gt, ⟨hdvd4, hndvd8⟩, hx2_gt, hx2_mod4, hdvd_x2, hdip3⟩

#print axioms pow3_even_mod8
#print axioms crash_91_v2_cap
#print axioms crash_61_v2_cap
#print axioms crash_41_v2_cap
#print axioms mersenne3_m1_dip
#print axioms mersenne3_m2_even_dip
#print axioms mersenne3_m2_odd_dip

end Collatz.CrashResonance
