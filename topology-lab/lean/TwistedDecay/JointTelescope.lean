import TwistedDecay.JointAdjacent

/-!
# Step 0: from adjacent levels to all levels, with the total carried along

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports.

For words of length `n` and a level `j ≤ n`, `jointLift n j a` is the law of the offset mod `3 ^ j`
at total `a` (the total of all `n` letters). The oscillation at levels `(m, n)` of the slice at total
`a` is at most the sum over `m ≤ r < n` of the oscillation at levels `(r, r + 1)` of
`jointLift n (r + 1) a`, as in the development's `syracFineScaleOscillation_le_sum_adjacent`.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao

noncomputable section

/-- The fibre sums of a gated mass are the gated mass of the projected map. -/
theorem zmodPowFiberSum_gated {α : Type*} {r n : ℕ} (hrn : r ≤ n) (p : PMF α) (G : α → Prop)
    (f : α → ZMod (3 ^ n)) (y : ZMod (3 ^ n)) :
    zmodPowFiberSum r n (taoGatedSubmass p G f) y =
      taoGatedSubmass p G (fun a => taoZModThreeProjection hrn (f a))
        (taoZModThreeProjection hrn y) := by
  classical
  unfold zmodPowFiberSum
  have hx : ∀ x : ZMod (3 ^ n),
      (if zmodSameResidueModPow r n x y then taoGatedSubmass p G f x else 0) =
        ∑' a, if (taoZModThreeProjection hrn x = taoZModThreeProjection hrn y ∧
          (G a ∧ f a = x)) then (p a).toReal else 0 := by
    intro x
    rw [zmodSameResidueModPow_iff_projection_eq hrn, taoGatedSubmass_eq_tsum]
    by_cases hxy : taoZModThreeProjection hrn x = taoZModThreeProjection hrn y
    · rw [if_pos hxy]
      apply tsum_congr
      intro a
      by_cases h : G a ∧ f a = x
      · rw [if_pos h, if_pos ⟨hxy, h⟩]
      · rw [if_neg h, if_neg (fun h' => h h'.2)]
    · rw [if_neg hxy]
      symm
      refine (tsum_congr fun a => ?_).trans tsum_zero
      rw [if_neg (fun h' => hxy h'.1)]
  rw [Finset.sum_congr rfl (fun x _ => hx x),
    ← Summable.tsum_finsetSum (fun x _ => taoGatedSubmass_summable_indicator p _),
    taoGatedSubmass_eq_tsum]
  apply tsum_congr
  intro a
  rw [Finset.sum_eq_single (f a)]
  · by_cases hG : G a
    · by_cases hs : taoZModThreeProjection hrn (f a) = taoZModThreeProjection hrn y
      · rw [if_pos ⟨hs, hG, rfl⟩, if_pos ⟨hG, hs⟩]
      · rw [if_neg (fun h => hs h.1), if_neg (fun h => hs h.2)]
    · rw [if_neg (fun h => hG h.2.1), if_neg (fun h => hG h.1)]
  · intro x _ hx
    rw [if_neg (fun h => hx h.2.2.symm)]
  · intro h
    exact absurd (Finset.mem_univ _) h

/-- The law of the offset mod `3 ^ j` at total `a`, for words of length `n`. -/
noncomputable def jointLift (n j a : ℕ) (x : ZMod (3 ^ j)) : ℝ :=
  taoGatedSubmass (geom2PNatListPMF n) (fun full => taoTupleWeight full = a)
    (fun full => taoSection7OffsetZMod j (full.take j)) x

theorem jointLift_self (n a : ℕ) : jointLift n n a = jointSlice n a := by
  classical
  funext y
  rw [jointSlice_eq_gated]
  unfold jointLift
  rw [taoGatedSubmass_eq_tsum, taoGatedSubmass_eq_tsum]
  apply tsum_congr
  intro full
  by_cases hlength : full.length = n
  · rw [List.take_of_length_le (by omega)]
  · have hzero : geom2PNatListPMF n full = 0 :=
      geom2PNatListPMF_apply_eq_zero_of_length_ne _ _ hlength
    simp [hzero]

theorem fiberAverage_jointLift {r j n : ℕ} (hrj : r ≤ j) (a : ℕ) :
    zmodPowFiberAverage r j (jointLift n j a) =
      taoZModPowUniformLift hrj (jointLift n r a) := by
  funext y
  unfold zmodPowFiberAverage taoZModPowUniformLift
  congr 1
  unfold jointLift
  rw [zmodPowFiberSum_gated hrj]
  congr 1
  funext full
  rw [taoSection7OffsetZMod_projection_eq_take_of_le, List.take_take, Nat.min_eq_left hrj]

theorem taoZModPowOscillation_eq_sum_abs_sub_fiberAverage (m n : ℕ) (c : ZMod (3 ^ n) → ℝ) :
    taoZModPowOscillation m n c = ∑ y, |c y - zmodPowFiberAverage m n c y| := rfl

/-- **Telescoping over levels.** -/
theorem jointSlice_osc_le_sum_adjacent {m n : ℕ} (hmn : m ≤ n) (a : ℕ) :
    taoZModPowOscillation m n (jointSlice n a) ≤
      ∑ r ∈ Finset.Ico m n, taoZModPowOscillation r (r + 1) (jointLift n (r + 1) a) := by
  have key : ∀ d : ℕ, ∀ r : ℕ, r + d = n → (hr : r ≤ n) →
      (∑ y, |jointSlice n a y - taoZModPowUniformLift hr (jointLift n r a) y|) ≤
        ∑ r' ∈ Finset.Ico r n, taoZModPowOscillation r' (r' + 1) (jointLift n (r' + 1) a) := by
    intro d
    induction d with
    | zero =>
        intro r hrd hr
        obtain rfl : r = n := by omega
        simp [jointLift_self]
    | succ d ih =>
        intro r hrd hr
        have hr1 : r + 1 ≤ n := by omega
        have hstep := sum_abs_sub_uniformLift_trans_le (Nat.le_succ r) hr1
          (jointSlice n a) (jointLift n (r + 1) a) (jointLift n r a)
        have hfirst : (∑ x, |jointLift n (r + 1) a x -
            taoZModPowUniformLift (Nat.le_succ r) (jointLift n r a) x|) =
              taoZModPowOscillation r (r + 1) (jointLift n (r + 1) a) := by
          rw [taoZModPowOscillation_eq_sum_abs_sub_fiberAverage,
            fiberAverage_jointLift (Nat.le_succ r)]
        rw [hfirst] at hstep
        rw [Finset.sum_eq_sum_Ico_succ_bot (by omega : r < n)]
        exact hstep.trans (add_le_add (le_refl _) (ih (r + 1) (by omega) hr1))
  have h := key (n - m) m (by omega) hmn
  rw [taoZModPowOscillation_eq_sum_abs_sub_fiberAverage]
  have hfa : zmodPowFiberAverage m n (jointSlice n a) =
      taoZModPowUniformLift hmn (jointLift n m a) := by
    rw [← jointLift_self n a]
    exact fiberAverage_jointLift hmn a
  rw [hfa]
  exact h

end

end Erdos1135.ND.PositiveDensity
