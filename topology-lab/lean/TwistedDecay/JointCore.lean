import TwistedDecay.JointSlice

/-!
# The joint estimate between adjacent levels

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports.

For `n = m + 1 ≥ 2 ^ 80` the law of the offset at a fixed total `a` is cut, as in the development's
`explicitSection6_aggregate`, along Tao's slices `(k, l)`, and further by the residue of the total
modulo `M = n ^ 2`. Each piece is a convolution (`jointSliceMass_eq_rawConvolution`) whose tail DFT
is bounded by the twisted decay (`norm_dft_jointTailMass_le`); the development's collision lemma
and head bounds then give `C · 20 ^ 6409 / n ^ 12` per piece. On Tao's global typical event the total
is below `n ^ 2`, so for `a < n ^ 2` the residue cut and the exact total agree there; the rest is
bounded by the development's failure mass.
-/

open scoped BigOperators

namespace Erdos1135

namespace Tao

noncomputable section

/-! ### Gated masses: monotonicity and subadditivity in the gate -/

theorem taoGatedSubmass_summable_indicator {α : Type*} (p : PMF α) (P : α → Prop)
    [DecidablePred P] :
    Summable fun a => if P a then (p a).toReal else 0 := by
  refine Summable.of_nonneg_of_le (fun a => ?_) (fun a => ?_) (pmf_summable_toReal p)
  · split_ifs
    · exact ENNReal.toReal_nonneg
    · exact le_refl 0
  · split_ifs
    · exact le_refl _
    · exact ENNReal.toReal_nonneg

theorem taoGatedSubmass_le_add {α β : Type*} (p : PMF α) {E G H : α → Prop} (f : α → β)
    (hEGH : ∀ a, E a → G a ∨ H a) (y : β) :
    taoGatedSubmass p E f y ≤ taoGatedSubmass p G f y + taoGatedSubmass p H f y := by
  classical
  rw [taoGatedSubmass_eq_tsum, taoGatedSubmass_eq_tsum, taoGatedSubmass_eq_tsum,
    ← Summable.tsum_add (taoGatedSubmass_summable_indicator p _)
      (taoGatedSubmass_summable_indicator p _)]
  refine Summable.tsum_le_tsum (fun a => ?_) (taoGatedSubmass_summable_indicator p _)
    ((taoGatedSubmass_summable_indicator p _).add (taoGatedSubmass_summable_indicator p _))
  have h0 : (0 : ℝ) ≤ (p a).toReal := ENNReal.toReal_nonneg
  by_cases hE : E a ∧ f a = y
  · rw [if_pos hE]
    rcases hEGH a hE.1 with hG | hH
    · rw [if_pos (show G a ∧ f a = y from ⟨hG, hE.2⟩)]
      split_ifs <;> linarith
    · rw [if_pos (show H a ∧ f a = y from ⟨hH, hE.2⟩)]
      split_ifs <;> linarith
  · rw [if_neg hE]
    split_ifs <;> linarith

theorem taoGatedSubmass_mono {α β : Type*} (p : PMF α) {E G : α → Prop} (f : α → β)
    (hEG : ∀ a, E a → G a) (y : β) :
    taoGatedSubmass p E f y ≤ taoGatedSubmass p G f y := by
  have h := taoGatedSubmass_le_add p (E := E) (G := G) (H := fun _ => False) f
    (fun a ha => Or.inl (hEG a ha)) y
  rwa [taoGatedSubmass_false_eq_zero, add_zero] at h

/-- Disjoint gates inside `¬ G`: their masses add up to at most the rejected mass. -/
theorem sum_taoGatedSubmass_le_rejected {ι α β : Type*} [DecidableEq ι] [Fintype β]
    (p : PMF α) (I : Finset ι) (E : ι → α → Prop) (G : α → Prop) (f : α → β)
    (hdisj : ∀ i ∈ I, ∀ j ∈ I, i ≠ j → ∀ a, E i a → E j a → False)
    (hout : ∀ i ∈ I, ∀ a, E i a → ¬ G a) :
    (∑ i ∈ I, ∑ y, taoGatedSubmass p (E i) f y) ≤ taoGatedRejectedMass p G f := by
  rw [Finset.sum_comm, ← taoGatedSubmass_complement_sum_eq_rejectedMass]
  apply Finset.sum_le_sum
  intro y _
  rw [← taoGatedSubmass_finset_union_eq_sum p I E f hdisj y]
  apply taoGatedSubmass_mono
  rintro a ⟨i, hi, ha⟩
  exact hout i hi a ha

end

end Tao

end Erdos1135

namespace Erdos1135.ND.PositiveDensity

open Tao

noncomputable section

/-- The constant of one slice: the development's Fourier constant times `20 ^ 6409`. -/
noncomputable def jointSliceConstant : ℝ :=
  (explicitRenewalPrimitiveCoefficient : ℝ) * 20 ^ 6409

theorem jointSliceConstant_nonneg : 0 ≤ jointSliceConstant := by
  unfold jointSliceConstant
  positivity

private theorem sq_div_mul_le {Y t s : ℝ} (ht : 0 < t) (hs : 0 ≤ s) (hst : s ≤ t ^ 2) :
    (Y / t) ^ 2 * s ≤ Y ^ 2 := by
  have _hs := hs
  calc
    (Y / t) ^ 2 * s ≤ (Y / t) ^ 2 * t ^ 2 := mul_le_mul_of_nonneg_left hst (sq_nonneg _)
    _ = Y ^ 2 := by field_simp

/-- **One slice.** For `n = T + (k + 1) = m + 1 ≥ 2 ^ 80`, the oscillation of the slice with head
total `l` and total `≡ c (mod M)` is at most `jointSliceConstant / n ^ 12`. -/
theorem joint_fixed_slice {T k l m M : ℕ} (hM : 0 < M) (c : ℤ)
    (hn : 2 ^ 80 ≤ T + (k + 1)) (hmn : m + 1 = T + (k + 1)) :
    taoZModPowOscillation m (T + (k + 1)) (jointSliceMass 80 T k l M c) ≤
      jointSliceConstant / ((T + (k + 1) : ℕ) : ℝ) ^ 12 := by
  set n := T + (k + 1) with hndef
  have hn1 : 1 ≤ n := by omega
  have hnR : (1 : ℝ) ≤ n := by exact_mod_cast hn1
  have hnpos : (0 : ℝ) < n := by linarith
  have hR0 : 0 ≤ jointSliceConstant / (n : ℝ) ^ 12 := by
    have := jointSliceConstant_nonneg
    positivity
  have hsource : jointSliceMass 80 T k l M c =
      taoZModRawConvolution (taoSection6HeadSubmass 80 n k l) (jointTailMass k T l M (c - l)) := by
    funext x
    exact jointSliceMass_eq_rawConvolution 80 T k l M c x
  by_cases hgate : ∃ head : List ℕ+, taoSection6HeadGate 80 n k l head
  · obtain ⟨head, hhead⟩ := hgate
    have hk := explicitSection6_head_index hn hhead
    have hT1 : 1 ≤ T := by omega
    have hTn : n ≤ 20 * T := by omega
    set delta : ℝ := jointSliceConstant / (n : ℝ) ^ 6409 with hdelta
    have hdelta0 : 0 ≤ delta := by
      have := jointSliceConstant_nonneg
      positivity
    have htail : ∀ xi : ZMod (3 ^ n), ¬zmodThreePowMultiple n (n - m) xi →
        ‖ZMod.dft (fun x => ((jointTailMass k T l M (c - l) x : ℝ) : ℂ)) xi‖ ≤ delta := by
      intro xi hxi
      have hq : n - m = 1 := by omega
      rw [hq] at hxi
      have hscaled := taoSection6TailScaledFrequency_not_pow_multiple (q := 1) (l := l) hT1
        (Nat.le_add_right T (k + 1)) hxi
      have hprim : zmodThreePrimitive T
          (taoSection6TailScaledFrequency (Nat.le_add_right T (k + 1)) l xi) := by
        rintro ⟨eta, heta⟩
        exact hscaled ⟨eta, by rw [pow_one]; exact heta⟩
      have hb := norm_dft_jointTailMass_le k T l M hM (c - l) hT1 xi hprim
      refine hb.trans ?_
      have hTpos : (0 : ℝ) < T := by exact_mod_cast hT1
      have hTnR : (n : ℝ) ≤ 20 * (T : ℝ) := by exact_mod_cast hTn
      have hpow : (n : ℝ) ^ 6409 ≤ (20 : ℝ) ^ 6409 * (T : ℝ) ^ 6409 := by
        rw [← mul_pow]
        exact pow_le_pow_left₀ hnpos.le hTnR 6409
      have hC0 : (0 : ℝ) ≤ explicitRenewalPrimitiveCoefficient := Nat.cast_nonneg _
      rw [hdelta, jointSliceConstant, div_le_div_iff₀ (by positivity) (by positivity)]
      calc
        (explicitRenewalPrimitiveCoefficient : ℝ) * (n : ℝ) ^ 6409 ≤
            (explicitRenewalPrimitiveCoefficient : ℝ) * ((20 : ℝ) ^ 6409 * (T : ℝ) ^ 6409) :=
          mul_le_mul_of_nonneg_left hpow hC0
        _ = (explicitRenewalPrimitiveCoefficient : ℝ) * 20 ^ 6409 * (T : ℝ) ^ 6409 := by ring
    have hcoll := taoZModPowOscillation_rawConvolution_sq_le (by omega : m ≤ n)
      (taoSection6HeadSubmass 80 n k l) (jointTailMass k T l M (c - l)) hdelta0 htail
    have hL2 := explicitSection6_head_L2 hn k l
    have hent := (taoSection6HeadGate_entropyFactor_lt_pow hn1 hhead).le.trans
      (pow_le_pow_right₀ hnR explicitSection6_head_entropy_exponent)
    have hsq : taoZModPowOscillation m n (jointSliceMass 80 T k l M c) ^ 2 ≤
        delta ^ 2 * (n : ℝ) ^ 6400 := by
      rw [hsource]
      calc
        _ ≤ delta ^ 2 * ((3 ^ n : ℕ) : ℝ) *
              ∑ y : ZMod (3 ^ n), taoSection6HeadSubmass 80 n k l y ^ 2 := hcoll
        _ ≤ delta ^ 2 * ((3 ^ n : ℕ) : ℝ) * (1 / 2 : ℝ) ^ l :=
          mul_le_mul_of_nonneg_left hL2 (by positivity)
        _ = delta ^ 2 * taoSection6HeadEntropyFactor n l := by
          rw [taoSection6HeadEntropyFactor, mul_assoc]
        _ ≤ delta ^ 2 * (n : ℝ) ^ 6400 := mul_le_mul_of_nonneg_left hent (sq_nonneg _)
    have hsplit : delta = (jointSliceConstant / (n : ℝ) ^ 12) / (n : ℝ) ^ 6397 := by
      rw [hdelta, div_div, ← pow_add]
    have hscalar : delta ^ 2 * (n : ℝ) ^ 6400 ≤ (jointSliceConstant / (n : ℝ) ^ 12) ^ 2 := by
      rw [hsplit]
      apply sq_div_mul_le (by positivity) (by positivity)
      rw [← pow_mul]
      exact pow_le_pow_right₀ hnR (by norm_num)
    have hfinal := hsq.trans hscalar
    have hosc0 : 0 ≤ taoZModPowOscillation m n (jointSliceMass 80 T k l M c) := by
      unfold taoZModPowOscillation
      exact Finset.sum_nonneg (fun _ _ => abs_nonneg _)
    exact (pow_le_pow_iff_left₀ hosc0 hR0 two_ne_zero).mp hfinal
  · have hzero : jointSliceMass 80 T k l M c = fun _ => 0 := by
      rw [hsource]
      funext x
      apply taoZModRawConvolution_eq_zero_of_left
      intro y
      exact taoSection6HeadSubmass_eq_zero_of_headGate_empty hgate y
    rw [hzero, taoZModPowOscillation_zero]
    exact hR0

end

end Erdos1135.ND.PositiveDensity
