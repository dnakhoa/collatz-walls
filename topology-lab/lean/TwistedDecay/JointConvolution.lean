import TwistedDecay.JointTelescope

/-!
# Step 0, second half: the letters after level `j` only shift the total

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports.

For words of length `j + N`, the offset mod `3 ^ j` depends on the first `j` letters only, and the
total is the total of those letters plus the total `t` of the last `N`. So `jointLift (j + N) j a`
is the mixture, over the suffix, of the slices `jointSlice j (a - t)`. The oscillation of a mixture
is at most the mixture of the oscillations, and summing over the totals `a` gives back a sum over
the totals at length `j`. This is the convolution in the total of ledger Section 36, item 15,
Step 0.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao

noncomputable section

/-- The slice at total `a - t`, and `0` if `t > a`. -/
noncomputable def jointShift (j t a : ℕ) : ZMod (3 ^ j) → ℝ :=
  if t ≤ a then jointSlice j (a - t) else fun _ => 0

theorem jointSlice_le_one (n a : ℕ) (y : ZMod (3 ^ n)) : jointSlice n a y ≤ 1 := by
  unfold jointSlice
  exact ENNReal.toReal_le_of_le_ofReal zero_le_one (by simpa using PMF.coe_le_one _ _)

theorem abs_jointShift_le_one (j t a : ℕ) (x : ZMod (3 ^ j)) : |jointShift j t a x| ≤ 1 := by
  unfold jointShift
  split_ifs
  · rw [abs_of_nonneg (jointSlice_nonneg _ _ _)]
    exact jointSlice_le_one _ _ _
  · simp

theorem pmf_tsum_toReal_eq_one' {α : Type*} (p : PMF α) : ∑' a, (p a).toReal = 1 := by
  rw [← ENNReal.tsum_toReal_eq (fun a => p.apply_ne_top a), PMF.tsum_coe]
  simp

/-! ### The mixture representation -/

theorem jointLift_eq_tsum (j N a : ℕ) (x : ZMod (3 ^ j)) :
    jointLift (j + N) j a x =
      ∑' tail : List ℕ+, (geom2PNatListPMF N tail).toReal *
        jointShift j (taoTupleWeight tail) a x := by
  classical
  let key2 : List ℕ+ × List ℕ+ → Option (ZMod (3 ^ j)) := fun pair =>
    if taoTupleWeight pair.1 + taoTupleWeight pair.2 = a then
      some (taoSection7OffsetZMod j pair.1) else none
  have hkey : taoGatedOptionKey (fun full => taoTupleWeight full = a)
      (fun full => taoSection7OffsetZMod j (full.take j)) =
        key2 ∘ fun full => (full.take j, full.drop j) := by
    funext full
    have htot : taoTupleWeight full = taoTupleWeight (full.take j) +
        taoTupleWeight (full.drop j) := by
      conv_lhs => rw [← List.take_append_drop j full]
      rw [taoTupleWeight_append]
    simp only [taoGatedOptionKey, Function.comp, key2, htot]
  have hpmf : taoGatedOptionPMF (geom2PNatListPMF (j + N)) (fun full => taoTupleWeight full = a)
      (fun full => taoSection7OffsetZMod j (full.take j)) =
        (geom2PNatListPMF N).bind fun tail =>
          (geom2PNatListPMF j).map fun head => key2 (head, tail) := by
    unfold taoGatedOptionPMF
    rw [hkey, ← PMF.map_comp, geom2PNatListPMF_map_take_drop_eq j N]
    have hswap : ((geom2PNatListPMF j).bind fun head =>
          (geom2PNatListPMF N).map fun tail => (head, tail)) =
        (geom2PNatListPMF N).bind fun tail =>
          (geom2PNatListPMF j).map fun head => (head, tail) := by
      simp only [← PMF.bind_pure_comp]
      exact PMF.bind_comm _ _ _
    rw [hswap, PMF.map_bind]
    congr 1
    funext tail
    rw [PMF.map_comp]
    rfl
  have hinner : ∀ tail : List ℕ+,
      (((geom2PNatListPMF j).map fun head => key2 (head, tail)) (some x)).toReal =
        jointShift j (taoTupleWeight tail) a x := by
    intro tail
    have hgate : ((geom2PNatListPMF j).map fun head => key2 (head, tail)) =
        taoGatedOptionPMF (geom2PNatListPMF j)
          (fun head => taoTupleWeight head + taoTupleWeight tail = a)
          (taoSection7OffsetZMod j) := by
      unfold taoGatedOptionPMF
      congr 1
      funext head
      simp only [key2, taoGatedOptionKey]
      split_ifs <;> rfl
    rw [hgate]
    change taoGatedSubmass (geom2PNatListPMF j)
      (fun head => taoTupleWeight head + taoTupleWeight tail = a)
      (taoSection7OffsetZMod j) x = _
    unfold jointShift
    by_cases ht : taoTupleWeight tail ≤ a
    · rw [if_pos ht, jointSlice_eq_gated]
      congr 1
      funext head
      apply propext
      omega
    · rw [if_neg ht]
      have hfalse : (fun head : List ℕ+ => taoTupleWeight head + taoTupleWeight tail = a) =
          fun _ => False := by
        funext head
        apply propext
        constructor
        · intro h
          omega
        · intro h
          exact h.elim
      rw [hfalse, taoGatedSubmass_false_eq_zero]
  unfold jointLift taoGatedSubmass
  rw [hpmf, PMF.bind_apply, ENNReal.tsum_toReal_eq]
  · apply tsum_congr
    intro tail
    rw [ENNReal.toReal_mul, hinner]
  · intro tail
    exact ENNReal.mul_ne_top (PMF.apply_ne_top _ _) (PMF.apply_ne_top _ _)

/-! ### The oscillation of a mixture -/

theorem taoZModPowOscillation_tsum_le {β : Type*} {r j : ℕ}
    (w : β → ℝ) (hw0 : ∀ b, 0 ≤ w b) (hw : Summable w)
    (F : β → ZMod (3 ^ j) → ℝ) (hF : ∀ b x, |F b x| ≤ 1) :
    taoZModPowOscillation r j (fun x => ∑' b, w b * F b x) ≤
      ∑' b, w b * taoZModPowOscillation r j (F b) := by
  classical
  set sc := zmodPowFiberAverageScale r j
  -- the oscillation as a kernel
  let kk : ZMod (3 ^ j) → ZMod (3 ^ j) → ℝ := fun x x' =>
    (if x' = x then 1 else 0) - sc * (if zmodSameResidueModPow r j x' x then 1 else 0)
  have hL : ∀ (c : ZMod (3 ^ j) → ℝ) (x : ZMod (3 ^ j)),
      c x - sc * zmodPowFiberSum r j c x = ∑ x', kk x x' * c x' := by
    intro c x
    unfold zmodPowFiberSum
    simp only [kk, sub_mul, Finset.sum_sub_distrib, ite_mul, one_mul, zero_mul,
      Finset.sum_ite_eq', Finset.mem_univ, if_true, Finset.mul_sum, mul_assoc]
  have hK : ∀ x, ∀ b, |∑ x', kk x x' * F b x'| ≤ ∑ x', |kk x x'| := by
    intro x b
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun x' _ => ?_)
    rw [abs_mul]
    exact mul_le_of_le_one_right (abs_nonneg _) (hF b x')
  have hsumm : ∀ x, Summable fun b => w b * ∑ x', kk x x' * F b x' := by
    intro x
    refine Summable.of_norm_bounded (hw.mul_right (∑ x', |kk x x'|)) (fun b => ?_)
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (hw0 b)]
    exact mul_le_mul_of_nonneg_left (hK x b) (hw0 b)
  have hmix : ∀ x, (∑ x', kk x x' * ∑' b, w b * F b x') =
      ∑' b, w b * ∑ x', kk x x' * F b x' := by
    intro x
    have hs : ∀ x' ∈ (Finset.univ : Finset (ZMod (3 ^ j))),
        Summable fun b => kk x x' * (w b * F b x') := by
      intro x' _
      refine Summable.of_norm_bounded (hw.mul_left |kk x x'|) (fun b => ?_)
      rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_of_nonneg (hw0 b)]
      exact mul_le_mul_of_nonneg_left (mul_le_of_le_one_right (hw0 b) (hF b x')) (abs_nonneg _)
    calc
      (∑ x', kk x x' * ∑' b, w b * F b x') = ∑ x', ∑' b, kk x x' * (w b * F b x') := by
        apply Finset.sum_congr rfl
        intro x' _
        rw [tsum_mul_left]
      _ = ∑' b, ∑ x', kk x x' * (w b * F b x') := (Summable.tsum_finsetSum hs).symm
      _ = ∑' b, w b * ∑ x', kk x x' * F b x' := by
        apply tsum_congr
        intro b
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro x' _
        ring
  unfold taoZModPowOscillation
  calc
    (∑ y, |(∑' b, w b * F b y) - sc * zmodPowFiberSum r j (fun x => ∑' b, w b * F b x) y|) =
        ∑ y, |∑' b, w b * ∑ x', kk y x' * F b x'| := by
      apply Finset.sum_congr rfl
      intro y _
      have h1 := hL (fun x => ∑' b, w b * F b x) y
      simp only at h1
      rw [h1, hmix]
    _ ≤ ∑ y, ∑' b, w b * |∑ x', kk y x' * F b x'| := by
      apply Finset.sum_le_sum
      intro y _
      refine (norm_tsum_le_tsum_norm (hsumm y).norm).trans (le_of_eq ?_)
      apply tsum_congr
      intro b
      rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (hw0 b)]
    _ = ∑' b, ∑ y, w b * |∑ x', kk y x' * F b x'| := by
      refine (Summable.tsum_finsetSum (fun y _ => ?_)).symm
      refine Summable.of_norm_bounded (hw.mul_right (∑ x', |kk y x'|)) (fun b => ?_)
      rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (hw0 b), abs_abs]
      exact mul_le_mul_of_nonneg_left (hK y b) (hw0 b)
    _ = ∑' b, w b * ∑ y, |F b y - sc * zmodPowFiberSum r j (F b) y| := by
      apply tsum_congr
      intro b
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro y _
      rw [hL (F b) y]

/-! ### Summing over the totals -/

theorem sum_osc_jointShift_le {r j t : ℕ} {B : ℝ}
    (hB : ∀ s : Finset ℕ, ∑ a ∈ s, taoZModPowOscillation r j (jointSlice j a) ≤ B)
    (s : Finset ℕ) :
    ∑ a ∈ s, taoZModPowOscillation r j (jointShift j t a) ≤ B := by
  classical
  rw [← Finset.sum_filter_add_sum_filter_not s (fun a => t ≤ a)]
  have hzero : ∑ a ∈ s.filter (fun a => ¬ t ≤ a), taoZModPowOscillation r j (jointShift j t a) = 0 := by
    apply Finset.sum_eq_zero
    intro a ha
    unfold jointShift
    rw [if_neg (Finset.mem_filter.mp ha).2]
    exact taoZModPowOscillation_zero r j
  rw [hzero, add_zero]
  have himage : ∑ a ∈ s.filter (fun a => t ≤ a), taoZModPowOscillation r j (jointShift j t a) =
      ∑ b ∈ (s.filter (fun a => t ≤ a)).image (fun a => a - t),
        taoZModPowOscillation r j (jointSlice j b) := by
    rw [Finset.sum_image]
    · apply Finset.sum_congr rfl
      intro a ha
      unfold jointShift
      rw [if_pos (Finset.mem_filter.mp ha).2]
    · intro a ha a' ha' h
      have h1 := (Finset.mem_filter.mp ha).2
      have h2 := (Finset.mem_filter.mp ha').2
      simp only at h
      omega
  rw [himage]
  exact hB _

theorem taoZModPowOscillation_nonneg (r j : ℕ) (c : ZMod (3 ^ j) → ℝ) :
    0 ≤ taoZModPowOscillation r j c := by
  unfold taoZModPowOscillation
  exact Finset.sum_nonneg (fun _ _ => abs_nonneg _)

theorem taoZModPowOscillation_le_of_abs_le_one {r j : ℕ} (hrj : r ≤ j)
    (c : ZMod (3 ^ j) → ℝ) (hc : ∀ x, |c x| ≤ 1) :
    taoZModPowOscillation r j c ≤ 2 * (Fintype.card (ZMod (3 ^ j)) : ℝ) := by
  refine (taoZModPowOscillation_le_two_mul_sum_abs hrj c).trans ?_
  apply mul_le_mul_of_nonneg_left _ (by norm_num)
  calc
    (∑ x, |c x|) ≤ ∑ _x : ZMod (3 ^ j), (1 : ℝ) := Finset.sum_le_sum (fun x _ => hc x)
    _ = (Fintype.card (ZMod (3 ^ j)) : ℝ) := by simp

/-- **The convolution step.** A bound for every finite set of totals at length `j` gives the same
bound for the level-`j` law inside words of any length `j + N`. -/
theorem jointLift_sum_osc_le {r j N : ℕ} (hrj : r ≤ j) {B : ℝ}
    (hB : ∀ s : Finset ℕ, ∑ a ∈ s, taoZModPowOscillation r j (jointSlice j a) ≤ B)
    (s : Finset ℕ) :
    ∑ a ∈ s, taoZModPowOscillation r j (jointLift (j + N) j a) ≤ B := by
  have hB0 : 0 ≤ B := by
    have := hB ∅
    simpa using this
  set w : List ℕ+ → ℝ := fun tail => (geom2PNatListPMF N tail).toReal
  have hw0 : ∀ b, 0 ≤ w b := fun b => ENNReal.toReal_nonneg
  have hw : Summable w := pmf_summable_toReal _
  have hone : ∀ a ∈ s, taoZModPowOscillation r j (jointLift (j + N) j a) ≤
      ∑' tail, w tail * taoZModPowOscillation r j (jointShift j (taoTupleWeight tail) a) := by
    intro a _
    have hfun : jointLift (j + N) j a =
        fun x => ∑' tail, w tail * jointShift j (taoTupleWeight tail) a x := by
      funext x
      exact jointLift_eq_tsum j N a x
    rw [hfun]
    exact taoZModPowOscillation_tsum_le w hw0 hw _ (fun b x => abs_jointShift_le_one _ _ _ x)
  have hsumm : ∀ a ∈ s, Summable fun tail =>
      w tail * taoZModPowOscillation r j (jointShift j (taoTupleWeight tail) a) := by
    intro a _
    refine Summable.of_norm_bounded (hw.mul_right (2 * (Fintype.card (ZMod (3 ^ j)) : ℝ)))
      (fun b => ?_)
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (hw0 b),
      abs_of_nonneg (taoZModPowOscillation_nonneg _ _ _)]
    exact mul_le_mul_of_nonneg_left
      (taoZModPowOscillation_le_of_abs_le_one hrj _ (fun x => abs_jointShift_le_one _ _ _ x))
      (hw0 b)
  calc
    _ ≤ ∑ a ∈ s, ∑' tail, w tail *
          taoZModPowOscillation r j (jointShift j (taoTupleWeight tail) a) :=
      Finset.sum_le_sum hone
    _ = ∑' tail, ∑ a ∈ s, w tail *
          taoZModPowOscillation r j (jointShift j (taoTupleWeight tail) a) :=
      (Summable.tsum_finsetSum hsumm).symm
    _ ≤ ∑' tail, w tail * B := by
      refine Summable.tsum_le_tsum (fun tail => ?_) ?_ (hw.mul_right B)
      · rw [← Finset.mul_sum]
        exact mul_le_mul_of_nonneg_left (sum_osc_jointShift_le hB s) (hw0 tail)
      · exact summable_sum (fun a ha => hsumm a ha)
    _ = B := by
      rw [tsum_mul_right, pmf_tsum_toReal_eq_one', one_mul]

end

end Erdos1135.ND.PositiveDensity
