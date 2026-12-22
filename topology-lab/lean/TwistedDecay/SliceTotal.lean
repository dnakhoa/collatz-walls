import TwistedDecay.SliceBlocks

/-!
# The law of the total of `r` letters

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with the lab's `TwistedDecay` and `CollatzCore` files.

Part of stage (iv). The total of `r + 1` independent letters of law `2 ^ -j` has the negative
binomial law: `totLaw (r + 1) s = C(s - 1, r) / 2 ^ s` for `s ≥ 1` (`totLaw_succ_formula`).
From the lab's `CentralBinom`:

* `totLaw_sq_mul_le`: `totLaw r s ^ 2 · 4 r ≤ 1` for `r ≥ 1` (smoothing, from `C(n,k)^2 (n+1) ≤ 4^n`);
* `totLaw_mul_sqrt_le`: `totLaw r s · √(r + Q) ≤ 1 + Q` for all `r, Q`;
* `totLaw_lower`: `e ^ (-2 J) ≤ 2 √(2 s) · totLaw r s` when `(s - 2 r + 1) ^ 2 ≤ J (s - 1)` and
  `16 J ≤ s - 1` (the main term).
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao Collatz Collatz.Atoms
open Classical

noncomputable section

/-- The law of the total of `r` letters. -/
def wl (r : ℕ) : PMF ℕ := (geom2PNatListPMF r).map taoTupleWeight

theorem totLaw_eq_wl (r s : ℕ) : totLaw r s = (wl r s).toReal := rfl

theorem map_add_apply (p : PMF ℕ) (a s : ℕ) :
    (p.map (fun t => a + t)) s = if a ≤ s then p (s - a) else 0 := by
  rw [PMF.map_apply]
  by_cases h : a ≤ s
  · rw [if_pos h, tsum_eq_single (s - a)]
    · rw [if_pos (by omega)]
    · intro t ht
      rw [if_neg (by omega)]
  · rw [if_neg h]
    apply ENNReal.tsum_eq_zero.mpr
    intro t
    rw [if_neg (by omega)]

theorem wl_zero (s : ℕ) : wl 0 s = if s = 0 then 1 else 0 := by
  unfold wl
  show ((PMF.pure ([] : List ℕ+)).map taoTupleWeight) s = _
  rw [PMF.pure_map, PMF.pure_apply]
  have : taoTupleWeight ([] : List ℕ+) = 0 := rfl
  rw [this]
  by_cases h : s = 0 <;> simp [h]

theorem wl_succ (r s : ℕ) :
    wl (r + 1) s = ∑' a : ℕ+, geom2PNat a * (if (a : ℕ) ≤ s then wl r (s - a) else 0) := by
  unfold wl
  show ((geom2PNat.bind fun a => (geom2PNatListPMF r).map fun as => a :: as).map
    taoTupleWeight) s = _
  rw [PMF.map_bind, PMF.bind_apply]
  apply tsum_congr
  intro a
  congr 1
  rw [PMF.map_comp]
  have : (taoTupleWeight ∘ fun as : List ℕ+ => a :: as) =
      (fun t => (a : ℕ) + t) ∘ taoTupleWeight := by
    funext as
    simp [Function.comp]
  rw [this, ← PMF.map_comp, map_add_apply]

theorem totLaw_zero (s : ℕ) : totLaw 0 s = if s = 0 then 1 else 0 := by
  rw [totLaw_eq_wl, wl_zero]
  split_ifs <;> simp

theorem totLaw_succ (r s : ℕ) :
    totLaw (r + 1) s = ∑ n ∈ Finset.range s, (1 / 2 : ℝ) ^ (n + 1) * totLaw r (s - (n + 1)) := by
  rw [totLaw_eq_wl, wl_succ]
  rw [← Equiv.tsum_eq Equiv.pnatEquivNat.symm]
  rw [tsum_eq_sum (s := Finset.range s)]
  · rw [ENNReal.toReal_sum]
    · apply Finset.sum_congr rfl
      intro n hn
      have hn' : n + 1 ≤ s := by
        rw [Finset.mem_range] at hn
        omega
      have hc : ((Equiv.pnatEquivNat.symm n : ℕ+) : ℕ) = n + 1 := by
        simp [Equiv.pnatEquivNat]
      rw [hc, if_pos hn', ENNReal.toReal_mul, geom2PNat_apply_toReal, hc, totLaw_eq_wl]
    · intro n _
      exact ENNReal.mul_ne_top (PMF.apply_ne_top _ _) (by split_ifs <;> simp [PMF.apply_ne_top])
  · intro n hn
    have hc : ((Equiv.pnatEquivNat.symm n : ℕ+) : ℕ) = n + 1 := by
      simp [Equiv.pnatEquivNat]
    rw [Finset.mem_range] at hn
    rw [hc, if_neg (by omega), mul_zero]

/-- The hockey stick identity, in the form used here. -/
theorem sum_range_choose_hockey (t r : ℕ) :
    ∑ m ∈ Finset.range t, m.choose r = t.choose (r + 1) := by
  induction t with
  | zero => simp
  | succ t ih =>
    rw [Finset.sum_range_succ, ih, Nat.choose_succ_succ', add_comm]

/-- **The negative binomial law of the total.** -/
theorem totLaw_succ_formula (r s : ℕ) :
    totLaw (r + 1) s = if s = 0 then 0 else ((s - 1).choose r : ℝ) * (1 / 2 : ℝ) ^ s := by
  induction r generalizing s with
  | zero =>
    rw [totLaw_succ]
    rcases Nat.eq_zero_or_pos s with hs | hs
    · subst hs
      simp
    · obtain ⟨t, rfl⟩ : ∃ t, s = t + 1 := ⟨s - 1, by omega⟩
      rw [if_neg (by omega), Finset.sum_range_succ]
      rw [Finset.sum_eq_zero]
      · rw [totLaw_zero, if_pos (by omega)]
        simp
      · intro n hn
        rw [Finset.mem_range] at hn
        rw [totLaw_zero, if_neg (by omega), mul_zero]
  | succ r ih =>
    rw [totLaw_succ]
    rcases Nat.eq_zero_or_pos s with hs | hs
    · subst hs
      simp
    · obtain ⟨t, rfl⟩ : ∃ t, s = t + 1 := ⟨s - 1, by omega⟩
      rw [if_neg (by omega), Finset.sum_range_succ]
      have hlast : (1 / 2 : ℝ) ^ (t + 1) * totLaw (r + 1) (t + 1 - (t + 1)) = 0 := by
        rw [Nat.sub_self, ih, if_pos rfl, mul_zero]
      rw [hlast, add_zero]
      have hterm : ∀ n ∈ Finset.range t, (1 / 2 : ℝ) ^ (n + 1) * totLaw (r + 1) (t + 1 - (n + 1)) =
          (1 / 2 : ℝ) ^ (t + 1) * ((t - 1 - n).choose r : ℝ) := by
        intro n hn
        rw [Finset.mem_range] at hn
        rw [ih, if_neg (by omega)]
        have e1 : t + 1 - (n + 1) - 1 = t - 1 - n := by omega
        have e2 : t + 1 - (n + 1) = t - n := by omega
        rw [e1, e2]
        have e3 : (1 / 2 : ℝ) ^ (n + 1) * (1 / 2 : ℝ) ^ (t - n) = (1 / 2 : ℝ) ^ (t + 1) := by
          rw [← pow_add]
          congr 1
          omega
        calc (1 / 2 : ℝ) ^ (n + 1) * (((t - 1 - n).choose r : ℝ) * (1 / 2 : ℝ) ^ (t - n))
            = ((1 / 2 : ℝ) ^ (n + 1) * (1 / 2 : ℝ) ^ (t - n)) * ((t - 1 - n).choose r : ℝ) := by
              ring
          _ = _ := by rw [e3]
      rw [Finset.sum_congr rfl hterm, ← Finset.mul_sum]
      have hrefl : ∑ n ∈ Finset.range t, ((t - 1 - n).choose r : ℝ) =
          ∑ n ∈ Finset.range t, (n.choose r : ℝ) :=
        Finset.sum_range_reflect (fun n => (n.choose r : ℝ)) t
      rw [hrefl]
      have hh : ∑ n ∈ Finset.range t, (n.choose r : ℝ) = ((t.choose (r + 1) : ℕ) : ℝ) := by
        rw [← sum_range_choose_hockey]
        push_cast
        rfl
      rw [hh, Nat.add_sub_cancel]
      ring

theorem totLaw_le_one (r s : ℕ) : totLaw r s ≤ 1 := by
  rw [totLaw_eq_wl]
  exact ENNReal.toReal_le_of_le_ofReal (by norm_num)
    ((PMF.coe_le_one _ _).trans_eq ENNReal.ofReal_one.symm)

/-- **Smoothing**: the law of the total of `r ≥ 1` letters is at most `1 / (2 √r)` pointwise. -/
theorem totLaw_sq_mul_le (r s : ℕ) (hr : 1 ≤ r) : totLaw r s ^ 2 * (4 * r) ≤ 1 := by
  obtain ⟨r', rfl⟩ : ∃ r', r = r' + 1 := ⟨r - 1, by omega⟩
  rw [totLaw_succ_formula]
  split_ifs with hs
  · simp
  · obtain ⟨n, rfl⟩ : ∃ n, s = n + 1 := ⟨s - 1, by omega⟩
    rw [Nat.add_sub_cancel]
    by_cases hc : n.choose r' = 0
    · rw [hc]
      simp
    · have hle : r' ≤ n := by
        by_contra h
        exact hc (Nat.choose_eq_zero_of_lt (by omega))
      have hcs := Collatz.Binom.choose_sq_mul_le n r'
      have hcs' : ((n.choose r' : ℝ)) ^ 2 * ((n : ℝ) + 1) ≤ (4 : ℝ) ^ n := by
        exact_mod_cast hcs
      have hrn : ((r' + 1 : ℕ) : ℝ) ≤ (n : ℝ) + 1 := by
        push_cast
        exact_mod_cast Nat.succ_le_succ hle
      have h4 : (4 : ℝ) ^ n * ((1 / 2 : ℝ) ^ (n + 1)) ^ 2 * 4 = 1 := by
        have e1 : ((1 / 2 : ℝ) ^ (n + 1)) ^ 2 = (1 / 4 : ℝ) ^ n * (1 / 4) := by
          rw [← pow_mul, show (n + 1) * 2 = 2 * n + 2 by ring, pow_add, pow_mul]
          norm_num
        have e2 : (4 : ℝ) ^ n * (1 / 4 : ℝ) ^ n = 1 := by
          rw [← mul_pow]
          norm_num
        rw [e1]
        linear_combination e2
      have hp : (0 : ℝ) ≤ ((1 / 2 : ℝ) ^ (n + 1)) ^ 2 := by positivity
      calc (((n.choose r' : ℕ) : ℝ) * (1 / 2 : ℝ) ^ (n + 1)) ^ 2 * (4 * ((r' + 1 : ℕ) : ℝ))
          = ((n.choose r' : ℝ)) ^ 2 * ((r' + 1 : ℕ) : ℝ) * (((1 / 2 : ℝ) ^ (n + 1)) ^ 2 * 4) := by
            ring
        _ ≤ ((n.choose r' : ℝ)) ^ 2 * ((n : ℝ) + 1) * (((1 / 2 : ℝ) ^ (n + 1)) ^ 2 * 4) := by
            gcongr
        _ ≤ (4 : ℝ) ^ n * (((1 / 2 : ℝ) ^ (n + 1)) ^ 2 * 4) := by
            gcongr
        _ = 1 := by linear_combination h4

/-- Smoothing in the form used for the stage errors: `totLaw r s · √(r + Q) ≤ 1 + Q`. -/
theorem totLaw_mul_sqrt_le (r Q s : ℕ) :
    totLaw r s * Real.sqrt ((r : ℝ) + Q) ≤ 1 + Q := by
  have hT := totLaw_nonneg r s
  have hR := Real.sqrt_nonneg ((r : ℝ) + Q)
  have hR2 : Real.sqrt ((r : ℝ) + Q) ^ 2 = (r : ℝ) + Q := Real.sq_sqrt (by positivity)
  have hQ : (0 : ℝ) ≤ Q := Nat.cast_nonneg Q
  have hsq : (totLaw r s * Real.sqrt ((r : ℝ) + Q)) ^ 2 ≤ (1 + (Q : ℝ)) ^ 2 := by
    rw [mul_pow, hR2]
    rcases Nat.eq_zero_or_pos r with hr | hr
    · subst hr
      have h1 := totLaw_le_one 0 s
      have : totLaw 0 s ^ 2 ≤ 1 := by nlinarith
      push_cast
      nlinarith
    · have h := totLaw_sq_mul_le r s hr
      have hr' : (1 : ℝ) ≤ r := by exact_mod_cast hr
      -- `T² (r + Q) ≤ T² r (1 + Q) ≤ (1 + Q) / 4`
      have h2 : totLaw r s ^ 2 * ((r : ℝ) + Q) ≤ totLaw r s ^ 2 * ((r : ℝ) * (1 + Q)) := by
        apply mul_le_mul_of_nonneg_left _ (by positivity)
        nlinarith
      nlinarith
  nlinarith [mul_nonneg hT hR]

/-- **The main-term lower bound for the law of the total.** -/
theorem totLaw_lower (r s J : ℕ) (hr : 1 ≤ r) (hs : 1 ≤ s)
    (hJ : (((s : ℤ) - 2 * r + 1)) ^ 2 ≤ (J : ℤ) * ((s : ℤ) - 1)) (hn : 16 * J ≤ s - 1)
    (hn0 : 0 < s - 1) :
    Real.exp (-(2 * (J : ℝ))) ≤ 2 * Real.sqrt (2 * (s : ℝ)) * totLaw r s := by
  obtain ⟨r', rfl⟩ : ∃ r', r = r' + 1 := ⟨r - 1, by omega⟩
  obtain ⟨n, rfl⟩ : ∃ n, s = n + 1 := ⟨s - 1, by omega⟩
  rw [totLaw_succ_formula, if_neg (by omega), Nat.add_sub_cancel]
  rw [Nat.add_sub_cancel] at hn hn0
  have hJ' : ((n : ℤ) - 2 * r') ^ 2 ≤ (J : ℤ) * n := by
    push_cast at hJ
    linarith [hJ]
  have hnJ : (16 : ℤ) * J ≤ n := by exact_mod_cast hn
  -- the binomial coefficient is at least `e^{-2J}` times the middle one
  have hmid : Real.exp (-(2 * (J : ℝ))) * (n.choose (n / 2) : ℝ) ≤ (n.choose r' : ℝ) := by
    by_cases hk : r' ≤ n / 2
    · apply Collatz.Binom.exp_mul_middle_le_choose n r' J hk _ hn hn0
      have : (((n - 2 * r' : ℕ) : ℤ)) ^ 2 ≤ (J : ℤ) * (n : ℤ) := by
        have e : ((n - 2 * r' : ℕ) : ℤ) = (n : ℤ) - 2 * r' := by omega
        rw [e]
        exact hJ'
      exact_mod_cast this
    · have hle : r' ≤ n := by
        by_contra hc
        have hr'n : (n : ℤ) < r' := by omega
        have h1 : (n : ℤ) ^ 2 < ((n : ℤ) - 2 * r') ^ 2 := by
          nlinarith [mul_pos (by omega : (0 : ℤ) < r') (by omega : (0 : ℤ) < (r' : ℤ) - n)]
        have hn0' : (0 : ℤ) ≤ n := by omega
        have hJ0 : (0 : ℤ) ≤ J := by omega
        have h2 : (J : ℤ) * n ≤ (n : ℤ) ^ 2 := by nlinarith
        linarith
      have hk' : n - r' ≤ n / 2 := by omega
      rw [← Nat.choose_symm hle]
      apply Collatz.Binom.exp_mul_middle_le_choose n (n - r') J hk' _ hn hn0
      have : (((n - 2 * (n - r') : ℕ) : ℤ)) ^ 2 ≤ (J : ℤ) * (n : ℤ) := by
        have e : ((n - 2 * (n - r') : ℕ) : ℤ) = -((n : ℤ) - 2 * r') := by omega
        rw [e, neg_sq]
        exact hJ'
      exact_mod_cast this
  -- the middle coefficient is at least `2^n / √(2n+2)`
  have h4 := Collatz.Binom.four_pow_le_middle n
  have h4' : ((2 : ℝ) ^ n) ^ 2 ≤ ((n.choose (n / 2) : ℝ)) ^ 2 * (2 * (n : ℝ) + 2) := by
    rw [← pow_mul, mul_comm n 2, pow_mul]
    norm_num
    exact_mod_cast h4
  have hS : (2 : ℝ) ^ n ≤ (n.choose (n / 2) : ℝ) * Real.sqrt (2 * (n : ℝ) + 2) := by
    have := Real.sqrt_le_sqrt h4'
    rwa [Real.sqrt_sq (by positivity), Real.sqrt_mul' _ (by positivity),
      Real.sqrt_sq (by positivity)] at this
  have hsqrt : Real.sqrt (2 * ((n + 1 : ℕ) : ℝ)) = Real.sqrt (2 * (n : ℝ) + 2) := by
    push_cast
    ring_nf
  rw [hsqrt]
  have hhalf : (1 / 2 : ℝ) ^ (n + 1) * 2 ^ n = 1 / 2 := by
    rw [pow_succ, mul_comm ((1 / 2 : ℝ) ^ n), mul_assoc, ← mul_pow]
    norm_num
  have hE := Real.exp_pos (-(2 * (J : ℝ)))
  have hsq0 := Real.sqrt_nonneg (2 * (n : ℝ) + 2)
  have hp : (0 : ℝ) < (1 / 2 : ℝ) ^ (n + 1) := by positivity
  calc Real.exp (-(2 * (J : ℝ))) = Real.exp (-(2 * (J : ℝ))) * (2 * ((1 / 2 : ℝ) ^ (n + 1) * 2 ^ n)) := by
        rw [hhalf]; ring
    _ ≤ Real.exp (-(2 * (J : ℝ))) * (2 * ((1 / 2 : ℝ) ^ (n + 1) *
          ((n.choose (n / 2) : ℝ) * Real.sqrt (2 * (n : ℝ) + 2)))) := by
        gcongr
    _ = 2 * Real.sqrt (2 * (n : ℝ) + 2) * ((Real.exp (-(2 * (J : ℝ))) * (n.choose (n / 2) : ℝ)) *
          (1 / 2 : ℝ) ^ (n + 1)) := by ring
    _ ≤ 2 * Real.sqrt (2 * (n : ℝ) + 2) * ((n.choose r' : ℝ) * (1 / 2 : ℝ) ^ (n + 1)) := by
        gcongr

end

end Erdos1135.ND.PositiveDensity
