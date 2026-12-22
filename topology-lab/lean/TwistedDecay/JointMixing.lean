import TwistedDecay.JointConvolution

/-!
# Joint fine-scale mixing of the Syracuse offset and the total valuation, at exponent 6

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with `Twisted.lean` and the `Joint*.lean` files of this folder.

`jointLaw n` is the law of `(Xₙ, a₁ + ⋯ + aₙ)` on `ZMod (3 ^ n) × ℕ`, for independent letters with
`P (aᵢ = j) = 2 ^ (- j)` and `Xₙ` the Syracuse offset mod `3 ^ n` (the development's
`taoSection7OffsetZMod`). `jointSlice n a` is its slice at total `a`, and
`taoZModPowOscillation m n c = ∑_Y |c Y - 3 ^ (m - n) ∑_{Y' ≡ Y (3 ^ m)} c Y'|` is the development's
(Tao's) oscillation. The main theorem, `joint_fineScaleMixing_six`, is ledger Section 36,
Proposition 36.3 at `A = 6`:

  `∑ₐ Osc_{m,n} (jointSlice n a) ≤ C' / m ^ 6`  for `1 ≤ m ≤ n`,

with `C' = 2 · C · 20 ^ 6409 + 4 + 2 ^ 481`, where `C = explicitRenewalPrimitiveCoefficient` is the
development's constant in its Fourier decay. The only Fourier input is `twisted_numericalPrimitiveDecay`.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao

noncomputable section

/-- The trivial bound: at most `2`, for every finite set of totals. -/
theorem joint_sum_osc_le_two {m n : ℕ} (hmn : m ≤ n) (s : Finset ℕ) :
    ∑ a ∈ s, taoZModPowOscillation m n (jointSlice n a) ≤ 2 := by
  classical
  have hmass : (∑ y, ∑ a ∈ s, jointSlice n a y) ≤ 1 := by
    have h : ∀ y, (∑ a ∈ s, jointSlice n a y) =
        taoGatedSubmass (geom2PNatListPMF n) (fun full => ∃ a ∈ s, taoTupleWeight full = a)
          (taoSection7OffsetZMod n) y := by
      intro y
      rw [taoGatedSubmass_finset_union_eq_sum (geom2PNatListPMF n) s
        (fun a full => taoTupleWeight full = a) (taoSection7OffsetZMod n)
        (fun a _ b _ hab full ha hb => hab (ha.symm.trans hb)) y]
      exact Finset.sum_congr rfl (fun a _ => jointSlice_eq_gated n a y)
    rw [Finset.sum_congr rfl (fun y _ => h y)]
    exact taoGatedSubmass_sum_le_one _ _ _
  calc
    _ ≤ ∑ a ∈ s, 2 * ∑ y, jointSlice n a y := by
      apply Finset.sum_le_sum
      intro a _
      refine (taoZModPowOscillation_le_two_mul_sum_abs hmn _).trans (le_of_eq ?_)
      congr 1
      exact Finset.sum_congr rfl (fun y _ => abs_of_nonneg (jointSlice_nonneg n a y))
    _ = 2 * ∑ y, ∑ a ∈ s, jointSlice n a y := by
      rw [← Finset.mul_sum, Finset.sum_comm]
    _ ≤ 2 * 1 := mul_le_mul_of_nonneg_left hmass (by norm_num)
    _ = 2 := mul_one 2

/-- Large `m`: telescoping over levels, the convolution in the total, and the adjacent bound. -/
theorem joint_large {m n : ℕ} (hm : 2 ^ 80 ≤ m) (hmn : m ≤ n) (s : Finset ℕ) :
    ∑ a ∈ s, taoZModPowOscillation m n (jointSlice n a) ≤
      (2 * jointSliceConstant + 4) / (m : ℝ) ^ 6 := by
  have hm1 : 1 ≤ m := (by norm_num : 1 ≤ (2 : ℕ) ^ 80).trans hm
  have hK : 0 ≤ 2 * jointSliceConstant + 4 := by
    have := jointSliceConstant_nonneg
    linarith
  have hr : ∀ r ∈ Finset.Ico m n,
      ∑ a ∈ s, taoZModPowOscillation r (r + 1) (jointLift n (r + 1) a) ≤
        (2 * jointSliceConstant + 4) * (1 / (((r + 1 : ℕ) : ℝ) ^ (6 + 1))) := by
    intro r hrI
    have hrI' := Finset.mem_Ico.mp hrI
    have hr80 : 2 ^ 80 ≤ r + 1 := by omega
    have h := jointLift_sum_osc_le (N := n - (r + 1)) (Nat.le_succ r)
      (fun s' => joint_adjacent (m := r) (n := r + 1) hr80 rfl s') s
    rw [show r + 1 + (n - (r + 1)) = n by omega] at h
    refine h.trans (le_of_eq ?_)
    rw [mul_one_div]
  calc
    _ ≤ ∑ a ∈ s, ∑ r ∈ Finset.Ico m n,
          taoZModPowOscillation r (r + 1) (jointLift n (r + 1) a) :=
      Finset.sum_le_sum (fun a _ => jointSlice_osc_le_sum_adjacent hmn a)
    _ = ∑ r ∈ Finset.Ico m n, ∑ a ∈ s,
          taoZModPowOscillation r (r + 1) (jointLift n (r + 1) a) := Finset.sum_comm
    _ ≤ ∑ r ∈ Finset.Ico m n,
          (2 * jointSliceConstant + 4) * (1 / (((r + 1 : ℕ) : ℝ) ^ (6 + 1))) :=
      Finset.sum_le_sum hr
    _ = (2 * jointSliceConstant + 4) *
          ∑ r ∈ Finset.Ico m n, 1 / (((r + 1 : ℕ) : ℝ) ^ (6 + 1)) := by
      rw [Finset.mul_sum]
    _ ≤ (2 * jointSliceConstant + 4) * (1 / (m : ℝ) ^ 6) :=
      mul_le_mul_of_nonneg_left (sum_Ico_one_div_succ_pow_le (by norm_num) hm1 hmn) hK
    _ = (2 * jointSliceConstant + 4) / (m : ℝ) ^ 6 := by rw [mul_one_div]

/-- The constant of the joint estimate: `2 · C · 20 ^ 6409 + 4 + 2 ^ 481`. -/
noncomputable def jointMixingCoefficient : ℝ :=
  2 * jointSliceConstant + 4 + 2 ^ 481

theorem jointMixingCoefficient_eq :
    jointMixingCoefficient =
      2 * ((explicitRenewalPrimitiveCoefficient : ℝ) * 20 ^ 6409) + 4 + 2 ^ 481 := rfl

/-- **Proposition 36.3 at exponent 6 (joint fine-scale mixing).** For `1 ≤ m ≤ n` and every finite
set `s` of totals, the oscillation at scale `3 ^ m` of the joint law of (Syracuse offset mod `3 ^ n`,
total valuation), summed over the totals in `s`, is at most `jointMixingCoefficient / m ^ 6`. -/
theorem joint_fineScaleMixing_six (n m : ℕ) (hm : 1 ≤ m) (hmn : m ≤ n) (s : Finset ℕ) :
    ∑ a ∈ s, taoZModPowOscillation m n (jointSlice n a) ≤
      jointMixingCoefficient / (m : ℝ) ^ 6 := by
  have hmpos : (0 : ℝ) < (m : ℝ) ^ 6 := by
    have : (0 : ℝ) < m := by exact_mod_cast hm
    positivity
  have hC := jointSliceConstant_nonneg
  by_cases hlarge : 2 ^ 80 ≤ m
  · refine (joint_large hlarge hmn s).trans ?_
    apply div_le_div_of_nonneg_right _ hmpos.le
    unfold jointMixingCoefficient
    exact le_add_of_nonneg_right (by positivity)
  · refine (joint_sum_osc_le_two hmn s).trans ?_
    have hmR : (m : ℝ) ≤ 2 ^ 80 := by
      have : m ≤ 2 ^ 80 := by omega
      exact_mod_cast this
    have hpow : (m : ℝ) ^ 6 ≤ 2 ^ 480 := by
      calc
        (m : ℝ) ^ 6 ≤ ((2 : ℝ) ^ 80) ^ 6 := pow_le_pow_left₀ (by positivity) hmR 6
        _ = 2 ^ 480 := by rw [← pow_mul]
    rw [le_div_iff₀ hmpos]
    unfold jointMixingCoefficient
    have h481 : (2 : ℝ) * 2 ^ 480 = 2 ^ 481 := by rw [← pow_succ']
    calc
      (2 : ℝ) * (m : ℝ) ^ 6 ≤ 2 * 2 ^ 480 := mul_le_mul_of_nonneg_left hpow (by norm_num)
      _ = 2 ^ 481 := h481
      _ ≤ 2 * jointSliceConstant + 4 + 2 ^ 481 :=
        le_add_of_nonneg_left (by linarith)

/-- The sum over all totals converges. -/
theorem joint_summable (n m : ℕ) (hm : 1 ≤ m) (hmn : m ≤ n) :
    Summable fun a : ℕ => taoZModPowOscillation m n (jointSlice n a) :=
  summable_of_sum_le (fun _ => taoZModPowOscillation_nonneg _ _ _)
    (fun s => joint_fineScaleMixing_six n m hm hmn s)

/-- **Proposition 36.3 at exponent 6, summed over all totals.** -/
theorem joint_fineScaleMixing_six_tsum (n m : ℕ) (hm : 1 ≤ m) (hmn : m ≤ n) :
    ∑' a : ℕ, taoZModPowOscillation m n (jointSlice n a) ≤
      jointMixingCoefficient / (m : ℝ) ^ 6 :=
  (joint_summable n m hm hmn).tsum_le_of_sum_le (fun s => joint_fineScaleMixing_six n m hm hmn s)

end

end Erdos1135.ND.PositiveDensity

#print axioms Erdos1135.ND.PositiveDensity.joint_fineScaleMixing_six
#print axioms Erdos1135.ND.PositiveDensity.joint_fineScaleMixing_six_tsum
