/-!
# Stage 206: Exact 2-Adic Capacitor Potential `Psi(x) = (x+1)^5 * 2^(3*v2(x+1))` (Pure Lean 4 Core)

Zero `Mathlib` imports and zero `sorry`s; checks in < 1s via
`lean topology-lab/lean/CollatzCore/CollatzCore/CapacitorPotential.lean`
(run directly with `lean` to avoid fetching/building Mathlib via `lake`).

Equivalent integer form of `Phi_{3/5}(x) = log2(x+1) + (3/5)*v2(x+1)` (`3/5 = 0.6 > log2(3/2)`).
Proves unconditionally for all odd `Nat`:
  1. `capacitor_climb_exact` (`x % 4 = 3`): `256 * Psi (syr x) = 243 * Psi x`.
  2. `capacitor_climb_lt`    (`x % 4 = 3`): `Psi (syr x) < Psi x` (**Theorem C1**).
  3. `capacitor_no_two_ups`  (`x % 2 = 1`, `x ≥ 3`, `Psi x ≤ Psi (syr x)`):
     `x % 4 = 1 ∧ syr x % 4 = 3 ∧ Psi (syr (syr x)) < Psi (syr x)` (**Theorem C2**).
-/

namespace Collatz.CapacitorPotential

/-- Recursive 2-adic valuation on `Nat` (`v2 0 = 0`). -/
def v2 (n : Nat) : Nat :=
  if h : n = 0 then 0
  else if n % 2 = 0 then 1 + v2 (n / 2)
  else 0
termination_by n
decreasing_by
  omega

/-- Syracuse map `S(x) = (3*x + 1) / 2^v2(3*x + 1)`. -/
def syr (x : Nat) : Nat :=
  (3 * x + 1) / 2 ^ v2 (3 * x + 1)

/-- Exact integer capacitor potential `Psi(x) = (x + 1)^5 * 2^(3 * v2(x + 1))`. -/
def Psi (x : Nat) : Nat :=
  (x + 1) ^ 5 * 2 ^ (3 * v2 (x + 1))

/-! ## 1. Elementary Valuation & Exponent Lemmas -/

theorem v2_odd {n : Nat} (h : n % 2 = 1) : v2 n = 0 := by
  unfold v2
  have h0 : n ≠ 0 := by omega
  have h2 : n % 2 ≠ 0 := by omega
  simp [h0, h2]

theorem v2_even {n : Nat} (h0 : n ≠ 0) (he : n % 2 = 0) : v2 n = 1 + v2 (n / 2) := by
  rw [v2]
  simp [h0, he]

theorem v2_two_mul {n : Nat} (hn : n ≥ 1) : v2 (2 * n) = 1 + v2 n := by
  have h0 : 2 * n ≠ 0 := by omega
  have he : (2 * n) % 2 = 0 := by omega
  have hd : (2 * n) / 2 = n := by omega
  rw [v2_even h0 he, hd]

theorem v2_three_mul (m : Nat) : v2 (3 * m) = v2 m := by
  by_cases hm0 : m = 0
  · subst hm0; simp
  · by_cases hm2 : m % 2 = 0
    · have _hm_lt : m / 2 < m := by omega
      have h30 : 3 * m ≠ 0 := by omega
      have h32 : (3 * m) % 2 = 0 := by omega
      have hd : (3 * m) / 2 = 3 * (m / 2) := by omega
      rw [v2_even h30 h32, hd, v2_three_mul (m / 2), v2_even hm0 hm2]
    · have hm_odd : m % 2 = 1 := by omega
      have h3_odd : (3 * m) % 2 = 1 := by omega
      rw [v2_odd h3_odd, v2_odd hm_odd]
termination_by m
decreasing_by
  omega

theorem div_pow_v2_spec (n : Nat) (hn : n ≥ 1) :
    2 ^ v2 n ∣ n ∧ (n / 2 ^ v2 n) % 2 = 1 ∧ n / 2 ^ v2 n ≥ 1 := by
  by_cases h2 : n % 2 = 0
  · have hhalf_pos : n / 2 ≥ 1 := by omega
    have _hhalf_lt : n / 2 < n := by omega
    have hrec := div_pow_v2_spec (n / 2) hhalf_pos
    rcases hrec with ⟨⟨q, hq⟩, hodd, hq_pos⟩
    have hv : v2 n = 1 + v2 (n / 2) := v2_even (by omega) h2
    have hpow : 2 ^ v2 n = 2 * 2 ^ v2 (n / 2) := by
      rw [hv, Nat.pow_add, Nat.pow_one]
    have hdvd : 2 ^ v2 n ∣ n := by
      refine ⟨q, ?_⟩
      rw [hpow, Nat.mul_assoc]
      omega
    have hdiv_eq : n / 2 ^ v2 n = (n / 2) / 2 ^ v2 (n / 2) := by
      have hn_eq : n = 2 * (n / 2) := by omega
      have h1 : n / (2 * 2 ^ v2 (n / 2)) = (2 * (n / 2)) / (2 * 2 ^ v2 (n / 2)) :=
        congrArg (fun t => t / (2 * 2 ^ v2 (n / 2))) hn_eq
      rw [hpow, h1]
      exact Nat.mul_div_mul_left (n / 2) (2 ^ v2 (n / 2)) (by decide)
    rw [hdiv_eq]
    exact ⟨hdvd, hodd, hq_pos⟩
  · have hodd : n % 2 = 1 := by omega
    have hv : v2 n = 0 := v2_odd hodd
    rw [hv, Nat.pow_zero, Nat.div_one]
    exact ⟨Nat.one_dvd n, hodd, hn⟩
termination_by n
decreasing_by
  omega

theorem syr_odd (x : Nat) : syr x % 2 = 1 :=
  (div_pow_v2_spec (3 * x + 1) (by omega)).2.1

theorem v2_eq_one_of_mod4_two {n : Nat} (_hn : n ≥ 1) (h4 : n % 4 = 2) : v2 n = 1 := by
  have h0 : n ≠ 0 := by omega
  have he : n % 2 = 0 := by omega
  have hhalf_odd : (n / 2) % 2 = 1 := by omega
  rw [v2_even h0 he, v2_odd hhalf_odd]

theorem v2_ge_two_of_mod4_zero {n : Nat} (_hn : n ≥ 1) (h4 : n % 4 = 0) : 2 ≤ v2 n := by
  have h0 : n ≠ 0 := by omega
  have he : n % 2 = 0 := by omega
  have hhalf_ne : n / 2 ≠ 0 := by omega
  have hhalf_even : (n / 2) % 2 = 0 := by omega
  rw [v2_even h0 he, v2_even hhalf_ne hhalf_even]
  omega

theorem pow2_ge_four_of_ge_two {k : Nat} (hk : 2 ≤ k) : 4 ≤ 2 ^ k := by
  have h := Nat.pow_le_pow_right (by decide : 1 ≤ 2) hk
  have h22 : 2 ^ 2 = 4 := by decide
  omega

theorem syr_lt_of_mod4_one {x : Nat} (hx3 : x ≥ 3) (h4 : x % 4 = 1) : syr x < x := by
  have h3x_mod : (3 * x + 1) % 4 = 0 := by omega
  have hv : 2 ≤ v2 (3 * x + 1) := v2_ge_two_of_mod4_zero (by omega) h3x_mod
  have hpow : 4 ≤ 2 ^ v2 (3 * x + 1) := pow2_ge_four_of_ge_two hv
  have hdiv_le : syr x ≤ (3 * x + 1) / 4 := Nat.div_le_div_left hpow (by decide)
  omega

theorem pow5_pos (a : Nat) (ha : a ≥ 1) : 1 ≤ a ^ 5 :=
  Nat.pow_le_pow_left ha 5

theorem pow2_pos (k : Nat) : 1 ≤ 2 ^ k :=
  Nat.pow_le_pow_right (by decide) (Nat.zero_le k)

theorem pow5_le_rev {a b : Nat} (h : a ^ 5 ≤ b ^ 5) : a ≤ b := by
  by_cases hab : a ≤ b
  · exact hab
  · have hlt : b < a := by omega
    have hpow : b ^ 5 < a ^ 5 := Nat.pow_lt_pow_left hlt (by decide)
    omega

/-! ## 2. Theorem C1: Exact Climbing Contraction (`x % 4 = 3`) -/

theorem syr_of_mod4_three {x : Nat} (h4 : x % 4 = 3) : syr x = (3 * x + 1) / 2 := by
  have hmod4 : (3 * x + 1) % 4 = 2 := by omega
  have hv : v2 (3 * x + 1) = 1 := v2_eq_one_of_mod4_two (by omega) hmod4
  simp [syr, hv]

/-- **Theorem C1 (Exact algebraic law):** For every `x ≡ 3 (mod 4)`,
    `256 * Psi (syr x) = 243 * Psi x`. -/
theorem capacitor_climb_exact {x : Nat} (h4 : x % 4 = 3) :
    256 * Psi (syr x) = 243 * Psi x := by
  have hsyr : syr x = (3 * x + 1) / 2 := syr_of_mod4_three h4
  have hmul : 2 * (syr x + 1) = 3 * (x + 1) := by
    rw [hsyr]
    omega
  have hv_rel : 1 + v2 (syr x + 1) = v2 (x + 1) := by
    calc 1 + v2 (syr x + 1)
        = v2 (2 * (syr x + 1)) := (v2_two_mul (by omega)).symm
      _ = v2 (3 * (x + 1)) := by rw [hmul]
      _ = v2 (x + 1) := v2_three_mul (x + 1)
  have h256 : (256 : Nat) = 2 ^ 5 * 2 ^ 3 := by decide
  have h243 : (243 : Nat) = 3 ^ 5 := by decide
  unfold Psi
  calc 256 * ((syr x + 1) ^ 5 * 2 ^ (3 * v2 (syr x + 1)))
      = (2 ^ 5 * 2 ^ 3) * ((syr x + 1) ^ 5 * 2 ^ (3 * v2 (syr x + 1))) := by rw [h256]
    _ = (2 ^ 5 * (syr x + 1) ^ 5) * (2 ^ 3 * 2 ^ (3 * v2 (syr x + 1))) := by
        ac_rfl
    _ = (2 * (syr x + 1)) ^ 5 * 2 ^ (3 + 3 * v2 (syr x + 1)) := by
        rw [Nat.mul_pow, ← Nat.pow_add]
    _ = (3 * (x + 1)) ^ 5 * 2 ^ (3 * v2 (x + 1)) := by
        have hexp : 3 + 3 * v2 (syr x + 1) = 3 * v2 (x + 1) := by omega
        rw [hmul, hexp]
    _ = 3 ^ 5 * (x + 1) ^ 5 * 2 ^ (3 * v2 (x + 1)) := by rw [Nat.mul_pow]
    _ = 243 * ((x + 1) ^ 5 * 2 ^ (3 * v2 (x + 1))) := by
        rw [← h243]
        ac_rfl

/-- **Theorem C1 (Strict decrease):** `Psi (syr x) < Psi x` for all `x ≡ 3 (mod 4)`. -/
theorem capacitor_climb_lt {x : Nat} (h4 : x % 4 = 3) : Psi (syr x) < Psi x := by
  have hex := capacitor_climb_exact h4
  have hpos : 1 ≤ Psi x := by
    unfold Psi
    have ha := pow5_pos (x + 1) (by omega)
    have hb := pow2_pos (3 * v2 (x + 1))
    exact Nat.mul_pos ha hb
  omega

/-! ## 3. Theorem C2: No Two Consecutive Non-Decreases (`x ≥ 3`) -/

/-- **Theorem C2:** For every odd `x ≥ 3`, if `Psi x ≤ Psi (syr x)`, then
    `x ≡ 1 (mod 4)`, `syr x ≡ 3 (mod 4)`, and `Psi (syr (syr x)) < Psi (syr x)`. -/
theorem capacitor_no_two_ups {x : Nat} (hx_odd : x % 2 = 1) (hx3 : x ≥ 3)
    (h_up : Psi x ≤ Psi (syr x)) :
    x % 4 = 1 ∧ syr x % 4 = 3 ∧ Psi (syr (syr x)) < Psi (syr x) := by
  have hx_mod4 : x % 4 = 1 := by
    by_cases h1 : x % 4 = 1
    · exact h1
    · have h3 : x % 4 = 3 := by omega
      have hlt := capacitor_climb_lt h3
      omega
  have hsyr_mod4 : syr x % 4 = 3 := by
    by_cases h3 : syr x % 4 = 3
    · exact h3
    · have hsodd : syr x % 2 = 1 := syr_odd x
      have hs1 : syr x % 4 = 1 := by omega
      have hvx : v2 (x + 1) = 1 := v2_eq_one_of_mod4_two (by omega) (by omega)
      have hvs : v2 (syr x + 1) = 1 := v2_eq_one_of_mod4_two (by omega) (by omega)
      have hpx : Psi x = (x + 1) ^ 5 * 8 := by
        unfold Psi; rw [hvx]
      have hps : Psi (syr x) = (syr x + 1) ^ 5 * 8 := by
        unfold Psi; rw [hvs]
      rw [hpx, hps] at h_up
      have h5le : (x + 1) ^ 5 ≤ (syr x + 1) ^ 5 := by omega
      have hle : x + 1 ≤ syr x + 1 := pow5_le_rev h5le
      have hlt : syr x < x := syr_lt_of_mod4_one hx3 hx_mod4
      omega
  exact ⟨hx_mod4, hsyr_mod4, capacitor_climb_lt hsyr_mod4⟩

#print axioms capacitor_climb_exact
#print axioms capacitor_climb_lt
#print axioms capacitor_no_two_ups

end Collatz.CapacitorPotential
