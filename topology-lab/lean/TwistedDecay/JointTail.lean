import TwistedDecay.Twisted
import Erdos1135.ND.PositiveDensity.ExplicitNumericalSyracuseMixing

/-!
# The tail factor with its total fixed modulo `M`

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with `Twisted.lean`.

In the development's proof of Tao's Section 6, the law of the offset on a fixed slice is a
convolution of a head mass with the law of the tail offset (`taoSection6AmbientTailPMF`), and the
Fourier decay enters only through the bound for the DFT of that tail law. Here the tail law is
restricted to the words whose total valuation is `≡ c (mod M)`. Its DFT is an average over the `M`
twists `exp (2 π i s · total / M)` of the twisted characteristic function, so the twisted Fourier
decay (`twisted_numericalPrimitiveDecay`) bounds it with the same constant, for every `M` and `c`.
-/

open scoped BigOperators

namespace Erdos1135

namespace Tao

noncomputable section

/-! ### Gated masses as sums over words -/

open Classical in
theorem taoGatedSubmass_eq_tsum {α β : Type*} (p : PMF α) (G : α → Prop) (f : α → β)
    (y : β) :
    taoGatedSubmass p G f y = ∑' a, if G a ∧ f a = y then (p a).toReal else 0 := by
  classical
  unfold taoGatedSubmass taoGatedOptionPMF
  rw [pmf_map_apply_toReal_tsum]
  apply tsum_congr
  intro a
  have hiff : (some y = taoGatedOptionKey G f a) ↔ (G a ∧ f a = y) := by
    rw [eq_comm]
    exact taoGatedOptionKey_eq_some_iff G f a y
  by_cases h : G a ∧ f a = y
  · rw [if_pos (hiff.mpr h), if_pos h]
  · rw [if_neg (fun h' => h (hiff.mp h')), if_neg h]

open Classical in
theorem taoGatedSubmass_kernel_sum {α : Type*} {N : ℕ} [NeZero N]
    (p : PMF α) (G : α → Prop) (f : α → ZMod N) (w : ZMod N → ℂ) :
    (∑ z : ZMod N, w z * ((taoGatedSubmass p G f z : ℝ) : ℂ)) =
      ∑' a, (if G a then w (f a) else 0) * (((p a).toReal : ℝ) : ℂ) := by
  classical
  have h := finite_kernel_indicator_sum p (taoGatedOptionKey G f)
    (fun o => Option.elim o 0 w)
  rw [Fintype.sum_option] at h
  simp only [Option.elim_none, Option.elim_some, zero_mul, zero_add] at h
  unfold taoGatedSubmass taoGatedOptionPMF
  rw [h]
  apply tsum_congr
  intro a
  by_cases hG : G a <;> simp [taoGatedOptionKey, hG]

/-! ### Orthogonality of the characters of `ℤ / M` -/

/-- `e (x) = exp (2 π i x)`. -/
noncomputable def jointPhase (x : ℂ) : ℂ :=
  Complex.exp (2 * Real.pi * Complex.I * x)

theorem jointPhase_add (x y : ℂ) : jointPhase (x + y) = jointPhase x * jointPhase y := by
  unfold jointPhase
  rw [← Complex.exp_add]
  congr 1
  ring

theorem norm_jointPhase_ofReal (x : ℝ) : ‖jointPhase (x : ℂ)‖ = 1 := by
  unfold jointPhase
  have : 2 * (Real.pi : ℂ) * Complex.I * (x : ℂ) = (((2 * Real.pi * x : ℝ)) : ℂ) * Complex.I := by
    push_cast
    ring
  rw [this]
  exact Complex.norm_exp_ofReal_mul_I _

theorem sum_range_jointPhase (M : ℕ) (hM : 0 < M) (d : ℤ) :
    (∑ s ∈ Finset.range M, jointPhase ((s : ℂ) * (d : ℂ) / (M : ℂ))) =
      if (M : ℤ) ∣ d then (M : ℂ) else 0 := by
  have hMc : (M : ℂ) ≠ 0 := by exact_mod_cast hM.ne'
  have hpi : (2 * (Real.pi : ℂ) * Complex.I) ≠ 0 := by
    simp [Real.pi_ne_zero, Complex.I_ne_zero]
  set ω : ℂ := jointPhase ((d : ℂ) / (M : ℂ)) with hω
  have hterm : ∀ s : ℕ, jointPhase ((s : ℂ) * (d : ℂ) / (M : ℂ)) = ω ^ s := by
    intro s
    rw [hω]
    unfold jointPhase
    rw [← Complex.exp_nat_mul]
    congr 1
    ring
  rw [Finset.sum_congr rfl (fun s _ => hterm s)]
  split_ifs with hdvd
  · obtain ⟨c, hc⟩ := hdvd
    have hone : ω = 1 := by
      rw [hω]
      unfold jointPhase
      have : 2 * (Real.pi : ℂ) * Complex.I * ((d : ℂ) / (M : ℂ)) =
          (c : ℂ) * (2 * Real.pi * Complex.I) := by
        rw [hc]
        push_cast
        field_simp
      rw [this]
      exact Complex.exp_int_mul_two_pi_mul_I c
    simp [hone]
  · have hne : ω ≠ 1 := by
      intro h1
      rw [hω] at h1
      unfold jointPhase at h1
      rw [Complex.exp_eq_one_iff] at h1
      obtain ⟨c, hc⟩ := h1
      apply hdvd
      refine ⟨c, ?_⟩
      have h2 : (d : ℂ) / (M : ℂ) = (c : ℂ) := by
        have h3 := hc
        rw [show 2 * (Real.pi : ℂ) * Complex.I * ((d : ℂ) / (M : ℂ)) =
            ((d : ℂ) / (M : ℂ)) * (2 * Real.pi * Complex.I) by ring] at h3
        exact mul_right_cancel₀ hpi h3
      have h4 : (d : ℂ) = (M : ℂ) * (c : ℂ) := by
        rw [← h2]
        field_simp
      exact_mod_cast h4
    have hpow : ω ^ M = 1 := by
      rw [hω]
      unfold jointPhase
      rw [← Complex.exp_nat_mul]
      have : (M : ℂ) * (2 * (Real.pi : ℂ) * Complex.I * ((d : ℂ) / (M : ℂ))) =
          (d : ℂ) * (2 * Real.pi * Complex.I) := by
        field_simp
      rw [this]
      exact Complex.exp_int_mul_two_pi_mul_I d
    rw [geom_sum_eq hne, hpow, sub_self, zero_div]

/-- The indicator of `M ∣ t - c` as an average of characters. -/
theorem indicator_dvd_eq_average (M : ℕ) (hM : 0 < M) (t : ℕ) (c : ℤ) :
    (if (M : ℤ) ∣ (t : ℤ) - c then (1 : ℂ) else 0) =
      (1 / (M : ℂ)) * ∑ s ∈ Finset.range M,
        jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ))) *
          twist (2 * Real.pi * (s : ℝ) / (M : ℝ)) t := by
  have hMc : (M : ℂ) ≠ 0 := by exact_mod_cast hM.ne'
  have hsplit : ∀ s : ℕ,
      jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ))) *
          twist (2 * Real.pi * (s : ℝ) / (M : ℝ)) t =
        jointPhase ((s : ℂ) * (((t : ℤ) - c : ℤ) : ℂ) / (M : ℂ)) := by
    intro s
    have htw : twist (2 * Real.pi * (s : ℝ) / (M : ℝ)) t =
        jointPhase ((s : ℂ) * (t : ℂ) / (M : ℂ)) := by
      unfold twist jointPhase
      congr 1
      push_cast
      ring
    rw [htw, ← jointPhase_add]
    congr 1
    push_cast
    ring
  rw [Finset.sum_congr rfl (fun s _ => hsplit s), sum_range_jointPhase M hM]
  split_ifs <;> simp [hMc]

/-! ### The tail mass at a fixed total residue, and its DFT -/

/-- The tail word has total `≡ c (mod M)`. -/
def jointTailGate (M : ℕ) (c : ℤ) (tail : List ℕ+) : Prop :=
  (M : ℤ) ∣ (taoTupleWeight tail : ℤ) - c

/-- The development's ambient tail law (`taoSection6AmbientTailPMF`), restricted to the tail words
whose total is `≡ c (mod M)`. -/
noncomputable def jointTailMass (k T l M : ℕ) (c : ℤ) (z : ZMod (3 ^ (T + (k + 1)))) : ℝ :=
  taoGatedSubmass (geom2PNatListPMF T) (jointTailGate M c)
    (fun tail => taoSection6AmbientTailEmbed (k + 1) T l (taoSection7OffsetZMod T tail)) z

theorem twistedSChi_summand_summable (θ : ℝ) (T : ℕ) (ξ : ZMod (3 ^ T)) :
    Summable fun as : List ℕ+ =>
      ((geom2PNatListPMF T as).toReal : ℂ) *
        (twist θ (taoTupleWeight as) * taoSection7CharacterTerm T ξ as) := by
  refine Summable.of_norm_bounded (pmf_summable_toReal (geom2PNatListPMF T)) ?_
  intro as
  rw [norm_mul, norm_mul, norm_twist, taoSection7CharacterTerm,
    norm_taoForwardDFTKernel_eq_one]
  simp

theorem dft_jointTailMass_eq (k T l M : ℕ) (hM : 0 < M) (c : ℤ)
    (xi : ZMod (3 ^ (T + (k + 1)))) :
    ZMod.dft (fun z => ((jointTailMass k T l M c z : ℝ) : ℂ)) xi =
      (1 / (M : ℂ)) * ∑ s ∈ Finset.range M,
        jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ))) *
          twistedSChi (2 * Real.pi * (s : ℝ) / (M : ℝ)) T
            (taoSection6TailScaledFrequency (Nat.le_add_right T (k + 1)) l xi) := by
  set xi' := taoSection6TailScaledFrequency (Nat.le_add_right T (k + 1)) l xi with hxi'
  rw [tao_dft_apply]
  simp only [smul_eq_mul]
  unfold jointTailMass
  rw [taoGatedSubmass_kernel_sum]
  -- the right side as one sum over tail words
  have hsum : ∀ s ∈ Finset.range M, Summable fun as : List ℕ+ =>
      jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ))) *
        (((geom2PNatListPMF T as).toReal : ℂ) *
          (twist (2 * Real.pi * (s : ℝ) / (M : ℝ)) (taoTupleWeight as) *
            taoSection7CharacterTerm T xi' as)) :=
    fun s _ => (twistedSChi_summand_summable _ T xi').mul_left _
  have hrhs :
      (1 / (M : ℂ)) * ∑ s ∈ Finset.range M,
        jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ))) *
          twistedSChi (2 * Real.pi * (s : ℝ) / (M : ℝ)) T xi' =
      ∑' as : List ℕ+, (1 / (M : ℂ)) * ∑ s ∈ Finset.range M,
        jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ))) *
          (((geom2PNatListPMF T as).toReal : ℂ) *
            (twist (2 * Real.pi * (s : ℝ) / (M : ℝ)) (taoTupleWeight as) *
              taoSection7CharacterTerm T xi' as)) := by
    rw [tsum_mul_left, Summable.tsum_finsetSum hsum]
    congr 1
    apply Finset.sum_congr rfl
    intro s _
    unfold twistedSChi
    rw [tsum_mul_left]
  rw [hrhs]
  apply tsum_congr
  intro as
  have hind := indicator_dvd_eq_average M hM (taoTupleWeight as) c
  have hfactor :
      (1 / (M : ℂ)) * ∑ s ∈ Finset.range M,
        jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ))) *
          (((geom2PNatListPMF T as).toReal : ℂ) *
            (twist (2 * Real.pi * (s : ℝ) / (M : ℝ)) (taoTupleWeight as) *
              taoSection7CharacterTerm T xi' as)) =
      ((1 / (M : ℂ)) * ∑ s ∈ Finset.range M,
        jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ))) *
          twist (2 * Real.pi * (s : ℝ) / (M : ℝ)) (taoTupleWeight as)) *
        (taoSection7CharacterTerm T xi' as * ((geom2PNatListPMF T as).toReal : ℂ)) := by
    rw [mul_assoc, Finset.sum_mul]
    congr 1
    apply Finset.sum_congr rfl
    intro s _
    ring
  rw [hfactor, ← hind]
  unfold jointTailGate taoSection7CharacterTerm
  rw [taoForwardDFTKernel_ambientTailEmbed]
  by_cases hg : (M : ℤ) ∣ (taoTupleWeight as : ℤ) - c
  · rw [if_pos hg, if_pos hg, one_mul]
  · rw [if_neg hg, if_neg hg, zero_mul, zero_mul]

end

end Tao

end Erdos1135

namespace Erdos1135.ND.PositiveDensity

open Tao

noncomputable section

/-- **The tail factor at a fixed total residue.** At a frequency whose scaled tail frequency is
primitive, the DFT of the restricted tail law is at most the twisted decay bound at the tail length,
for every modulus `M` and residue `c`. -/
theorem norm_dft_jointTailMass_le (k T l M : ℕ) (hM : 0 < M) (c : ℤ) (hT : 1 ≤ T)
    (xi : ZMod (3 ^ (T + (k + 1))))
    (hprim : zmodThreePrimitive T
      (taoSection6TailScaledFrequency (Nat.le_add_right T (k + 1)) l xi)) :
    ‖ZMod.dft (fun z => ((jointTailMass k T l M c z : ℝ) : ℂ)) xi‖ ≤
      (explicitRenewalPrimitiveCoefficient : ℝ) / (T : ℝ) ^ 6409 := by
  set B : ℝ := (explicitRenewalPrimitiveCoefficient : ℝ) / (T : ℝ) ^ 6409 with hB
  have hMpos : (0 : ℝ) < M := by exact_mod_cast hM
  rw [dft_jointTailMass_eq k T l M hM c xi, norm_mul]
  have hterm : ∀ s ∈ Finset.range M,
      ‖jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ))) *
          twistedSChi (2 * Real.pi * (s : ℝ) / (M : ℝ)) T
            (taoSection6TailScaledFrequency (Nat.le_add_right T (k + 1)) l xi)‖ ≤ B := by
    intro s _
    rw [norm_mul]
    have hph : ‖jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ)))‖ = 1 := by
      have : -((s : ℂ) * (c : ℂ) / (M : ℂ)) = ((-((s : ℝ) * (c : ℝ) / (M : ℝ)) : ℝ) : ℂ) := by
        push_cast
        ring
      rw [this]
      exact norm_jointPhase_ofReal _
    rw [hph, one_mul]
    exact twisted_numericalPrimitiveDecay _ T hT _ hprim
  have hsum := norm_sum_le_of_le (Finset.range M) hterm
  rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul] at hsum
  have hinv : ‖(1 / (M : ℂ))‖ = 1 / (M : ℝ) := by
    rw [norm_div, norm_one, Complex.norm_natCast]
  rw [hinv]
  calc
    1 / (M : ℝ) * ‖∑ s ∈ Finset.range M,
        jointPhase (-((s : ℂ) * (c : ℂ) / (M : ℂ))) *
          twistedSChi (2 * Real.pi * (s : ℝ) / (M : ℝ)) T
            (taoSection6TailScaledFrequency (Nat.le_add_right T (k + 1)) l xi)‖ ≤
        1 / (M : ℝ) * ((M : ℝ) * B) :=
      mul_le_mul_of_nonneg_left hsum (by positivity)
    _ = B := by field_simp

end

end Erdos1135.ND.PositiveDensity
