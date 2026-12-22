import TwistedDecay.SliceTotal

/-!
# One stage of the telescoping (ledger Section 36, item 5)

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with the lab's `TwistedDecay` and `CollatzCore` files.

Stage (iv). A word of length `d + (q + r)` is a head `w` of length `d` (in a finite set `Γ` of
heads with `Bw w ≤ B0 · 2 ^ total w` and `total w ≥ Amin`), then `q` letters that carry the offset
modulo `3 ^ q`, then `r` free letters. With `μ` a pointwise bound for the law of the total of
the `r` free letters:

* `stage_mixing`: going from modulus `3 ^ (d + k)` to `3 ^ (d + q)` costs at most
  `(B0 / 3 ^ (d + q) + 2 ^ -Amin) · #totals · μ · C_mix / k ^ 6`, where
  `C_mix = jointMixingCoefficient` comes from `joint_fineScaleMixing_six`;
* `stage_bad`: the mass of words whose first `b ≤ q` tail letters fail a gate `W` is at most
  `(B0 / 3 ^ (d + q) + 2 ^ -Amin) · #totals · μ · P(not W)`.

Both are pointwise in the residue, through the counting bound `count_bound` (Lemma 36.4).
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao Collatz Collatz.Atoms
open Classical

noncomputable section

/-! ### Oscillation algebra -/

theorem osc_nonneg (m n : ℕ) (f : ZMod (3 ^ n) → ℝ) : 0 ≤ taoZModPowOscillation m n f := by
  unfold taoZModPowOscillation
  exact Finset.sum_nonneg (fun _ _ => abs_nonneg _)

theorem fiberSum_const_mul (m n : ℕ) (c : ℝ) (f : ZMod (3 ^ n) → ℝ) (y : ZMod (3 ^ n)) :
    zmodPowFiberSum m n (fun x => c * f x) y = c * zmodPowFiberSum m n f y := by
  unfold zmodPowFiberSum
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro y' _
  split_ifs <;> simp

theorem osc_const_mul (m n : ℕ) {c : ℝ} (hc : 0 ≤ c) (f : ZMod (3 ^ n) → ℝ) :
    taoZModPowOscillation m n (fun y => c * f y) = c * taoZModPowOscillation m n f := by
  unfold taoZModPowOscillation
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro y _
  rw [fiberSum_const_mul]
  rw [show c * f y - zmodPowFiberAverageScale m n * (c * zmodPowFiberSum m n f y) =
      c * (f y - zmodPowFiberAverageScale m n * zmodPowFiberSum m n f y) by ring,
    abs_mul, abs_of_nonneg hc]

theorem osc_sum_le (m n : ℕ) {ι : Type*} (S : Finset ι) (t : ι → ℝ) (ht : ∀ i, 0 ≤ t i)
    (f : ι → ZMod (3 ^ n) → ℝ) :
    taoZModPowOscillation m n (fun y => ∑ i ∈ S, t i * f i y) ≤
      ∑ i ∈ S, t i * taoZModPowOscillation m n (f i) := by
  refine Finset.induction_on S ?_ ?_
  · simp
  · intro i S hi ih
    have e : (fun y => ∑ j ∈ insert i S, t j * f j y) =
        fun y => t i * f i y + ∑ j ∈ S, t j * f j y := by
      funext y
      rw [Finset.sum_insert hi]
    rw [e, Finset.sum_insert hi]
    calc taoZModPowOscillation m n (fun y => t i * f i y + ∑ j ∈ S, t j * f j y)
        ≤ taoZModPowOscillation m n (fun y => t i * f i y) +
            taoZModPowOscillation m n (fun y => ∑ j ∈ S, t j * f j y) :=
          taoZModPowOscillation_add_le m n (fun y => t i * f i y) (fun y => ∑ j ∈ S, t j * f j y)
      _ ≤ t i * taoZModPowOscillation m n (f i) + ∑ j ∈ S, t j * taoZModPowOscillation m n (f j) := by
          rw [osc_const_mul m n (ht i)]
          linarith [ih]

theorem fiberSum_eq_proj {k q : ℕ} (hkq : k ≤ q) (f : ZMod (3 ^ q) → ℝ) (z : ZMod (3 ^ q)) :
    zmodPowFiberSum k q f z = ∑ z'' : ZMod (3 ^ q),
      if taoZModThreeProjection hkq z'' = taoZModThreeProjection hkq z then f z'' else 0 := by
  unfold zmodPowFiberSum
  apply Finset.sum_congr rfl
  intro z'' _
  by_cases h : taoZModThreeProjection hkq z'' = taoZModThreeProjection hkq z
  · rw [if_pos ((zmodSameResidueModPow_iff_projection_eq hkq z'' z).mpr h), if_pos h]
  · rw [if_neg (fun hh => h ((zmodSameResidueModPow_iff_projection_eq hkq z'' z).mp hh)), if_neg h]

/-! ### Masses and probabilities -/

theorem ind_of {P : Prop} (h : P) : ind P = 1 := by
  unfold ind
  rw [if_pos h]

theorem ind_of_not {P : Prop} (h : ¬ P) : ind P = 0 := by
  unfold ind
  rw [if_neg h]

theorem gmass_eq_zero_of {n : ℕ} {G : List ℕ+ → Prop} (h : ∀ as, ¬ G as) (j : ℕ)
    (x : ZMod (3 ^ j)) : gmass n G j x = 0 := by
  rw [gmass_eq]
  have : gmE (geom2PNatListPMF n) G (taoSection7OffsetZMod j) x = 0 := by
    unfold gmE
    apply ENNReal.tsum_eq_zero.mpr
    intro as
    rw [if_neg (fun hh => h as hh.1)]
  rw [this, ENNReal.toReal_zero]

theorem sum_gmass (n : ℕ) (G : List ℕ+ → Prop) (j : ℕ) :
    ∑ z : ZMod (3 ^ j), gmass n G j z = (pE n G).toReal := by
  simp_rw [gmass_eq]
  rw [← ENNReal.toReal_sum (fun z _ => gmE_ne_top _ _ _ _)]
  congr 1
  unfold gmE pE
  rw [← Summable.tsum_finsetSum (fun _ _ => ENNReal.summable)]
  apply tsum_congr
  intro as
  rw [Finset.sum_eq_single (taoSection7OffsetZMod j as)]
  · by_cases h : G as
    · rw [if_pos ⟨h, rfl⟩, ind_of h, mul_one]
    · rw [if_neg (fun hh => h hh.1), ind_of_not h, mul_zero]
  · intro z _ hz
    rw [if_neg (fun hh => hz hh.2.symm)]
  · intro h
    exact absurd (Finset.mem_univ _) h

theorem sum_pE_disjoint (n : ℕ) (G : List ℕ+ → Prop) (S : Finset ℕ) (A a : ℕ) :
    ∑ s ∈ S, (pE n (fun u => G u ∧ A + s + taoTupleWeight u = a)).toReal ≤ (pE n G).toReal := by
  rw [← ENNReal.toReal_sum (fun s _ => pE_ne_top _ _)]
  apply ENNReal.toReal_mono (pE_ne_top _ _)
  unfold pE
  rw [← Summable.tsum_finsetSum (fun _ _ => ENNReal.summable)]
  apply ENNReal.tsum_le_tsum
  intro u
  rw [← Finset.mul_sum]
  apply mul_le_mul_left'
  by_cases hG : G u
  · rw [ind_of hG]
    calc ∑ s ∈ S, ind (G u ∧ A + s + taoTupleWeight u = a)
        ≤ ∑ s ∈ S, (if s = a - (A + taoTupleWeight u) then (1 : ENNReal) else 0) := by
          apply Finset.sum_le_sum
          intro s _
          by_cases hP : A + s + taoTupleWeight u = a
          · rw [if_pos (by omega)]
            exact ind_le_one _
          · rw [ind_of_not (fun h => hP h.2)]
            exact zero_le _
      _ ≤ 1 := by
          rw [Finset.sum_ite_eq']
          split_ifs <;> simp
  · have h0 : ∀ s, ind (G u ∧ A + s + taoTupleWeight u = a) = 0 :=
      fun s => ind_of_not (fun h => hG h.1)
    simp only [h0, Finset.sum_const_zero]
    exact zero_le _

theorem pE_take_of_le {b q : ℕ} (hbq : b ≤ q) (H : List ℕ+ → Prop) :
    pE q (fun u => H (u.take b)) = pE b H := by
  obtain ⟨c, rfl⟩ := Nat.exists_eq_add_of_le hbq
  unfold pE
  rw [tsum_geom2_take_drop]
  apply tsum_congr
  intro w
  by_cases hw : w.length = b
  · have e : ∀ v : List ℕ+, (w ++ v).take b = w := fun v => by
      rw [List.take_append_of_le_length (by omega), List.take_of_length_le (by omega)]
    simp_rw [e]
    rw [ENNReal.tsum_mul_right, PMF.tsum_coe, one_mul]
  · rw [geom2PNatListPMF_apply_eq_zero_of_length_ne _ w hw]
    simp

/-! ### The tail estimates -/

/-- The oscillation of the tail mass at one head total (mixing, through the free suffix). -/
theorem osc_tail_le {k q r : ℕ} (hk : 1 ≤ k) (hkq : k ≤ q) {μ : ℝ} (hμ : ∀ s, totLaw r s ≤ μ)
    (A a : ℕ) :
    taoZModPowOscillation k q
        (fun z => gmass (q + r) (fun v => True ∧ A + taoTupleWeight v = a) q z) ≤
      μ * (jointMixingCoefficient / (k : ℝ) ^ 6) := by
  have hμ0 : 0 ≤ μ := (totLaw_nonneg r 0).trans (hμ 0)
  set ff : ℕ → ZMod (3 ^ q) → ℝ :=
    fun t z => gmass q (fun u => True ∧ t + taoTupleWeight u = a) q z with hff
  have hfs : (fun z => gmass (q + r) (fun v => True ∧ A + taoTupleWeight v = a) q z) =
      fun z => ∑ s ∈ Finset.range (a + 1), totLaw r s * ff (A + s) z := by
    funext z
    exact gmass_free_suffix q r (fun _ => True) A a z
  rw [hfs]
  refine (osc_sum_le k q (Finset.range (a + 1)) (fun s => totLaw r s) (fun s => totLaw_nonneg r s)
    (fun s z => ff (A + s) z)).trans ?_
  calc ∑ s ∈ Finset.range (a + 1), totLaw r s * taoZModPowOscillation k q (fun z => ff (A + s) z)
      ≤ ∑ s ∈ Finset.range (a + 1), μ * taoZModPowOscillation k q (fun z => ff (A + s) z) :=
        Finset.sum_le_sum (fun s _ => mul_le_mul_of_nonneg_right (hμ s) (osc_nonneg _ _ _))
    _ = μ * ∑ s ∈ Finset.range (a + 1), taoZModPowOscillation k q (fun z => ff (A + s) z) := by
        rw [Finset.mul_sum]
    _ ≤ μ * (jointMixingCoefficient / (k : ℝ) ^ 6) := by
        apply mul_le_mul_of_nonneg_left _ hμ0
        rw [← Finset.sum_filter_add_sum_filter_not (Finset.range (a + 1)) (fun s => A + s ≤ a)]
        have hzero : ∑ s ∈ (Finset.range (a + 1)).filter (fun s => ¬ A + s ≤ a),
            taoZModPowOscillation k q (fun z => ff (A + s) z) = 0 := by
          apply Finset.sum_eq_zero
          intro s hs
          have hs' : ¬ A + s ≤ a := (Finset.mem_filter.mp hs).2
          have : (fun z => ff (A + s) z) = fun _ => 0 := by
            funext z
            exact gmass_eq_zero_of (fun u hu => hs' (by have := hu.2; omega)) q z
          rw [this, taoZModPowOscillation_zero]
        rw [hzero, add_zero]
        have hslice : ∀ s ∈ (Finset.range (a + 1)).filter (fun s => A + s ≤ a),
            taoZModPowOscillation k q (fun z => ff (A + s) z) =
              taoZModPowOscillation k q (jointSlice q (a - (A + s))) := by
          intro s hs
          have hs' : A + s ≤ a := (Finset.mem_filter.mp hs).2
          congr 1
          funext z
          rw [jointSlice_eq_gmass]
          exact gmass_congr (fun u _ => ⟨fun h => by have := h.2; omega,
            fun h => ⟨trivial, by omega⟩⟩) q z
        rw [Finset.sum_congr rfl hslice]
        have hinj : Set.InjOn (fun s => a - (A + s))
            ((Finset.range (a + 1)).filter (fun s => A + s ≤ a) : Set ℕ) := by
          intro s1 h1 s2 h2 h
          have e1 := (Finset.mem_filter.mp h1).2
          have e2 := (Finset.mem_filter.mp h2).2
          simp only at h
          omega
        calc ∑ s ∈ (Finset.range (a + 1)).filter (fun s => A + s ≤ a),
              taoZModPowOscillation k q (jointSlice q (a - (A + s)))
            = ∑ t ∈ ((Finset.range (a + 1)).filter (fun s => A + s ≤ a)).image
                (fun s => a - (A + s)), taoZModPowOscillation k q (jointSlice q t) :=
              (Finset.sum_image (f := fun t => taoZModPowOscillation k q (jointSlice q t)) hinj).symm
          _ ≤ jointMixingCoefficient / (k : ℝ) ^ 6 := joint_fineScaleMixing_six q k hk hkq _

/-- The total mass of the tails whose first `b` letters fail `W`, at one head total. -/
theorem sum_bad_le {q r b : ℕ} (hbq : b ≤ q) {μ : ℝ} (hμ : ∀ s, totLaw r s ≤ μ)
    (W : List ℕ+ → Prop) (A a : ℕ) :
    ∑ z : ZMod (3 ^ q), gmass (q + r) (fun v => ¬ W (v.take b) ∧ A + taoTupleWeight v = a) q z ≤
      μ * (pE b (fun u => ¬ W u)).toReal := by
  have hμ0 : 0 ≤ μ := (totLaw_nonneg r 0).trans (hμ 0)
  have hfs : ∀ z, gmass (q + r) (fun v => ¬ W (v.take b) ∧ A + taoTupleWeight v = a) q z =
      ∑ s ∈ Finset.range (a + 1), totLaw r s *
        gmass q (fun u => ¬ W (u.take b) ∧ A + s + taoTupleWeight u = a) q z := by
    intro z
    have e := gmass_free_suffix q r (fun u => ¬ W (u.take b)) A a z
    have e2 : gmass (q + r) (fun v => ¬ W (v.take b) ∧ A + taoTupleWeight v = a) q z =
        gmass (q + r) (fun as => ¬ W ((as.take q).take b) ∧ A + taoTupleWeight as = a) q z := by
      apply gmass_congr
      intro as _
      rw [List.take_take, Nat.min_eq_left hbq]
    exact e2.trans e
  simp_rw [hfs]
  rw [Finset.sum_comm]
  have hpq : pE q (fun u => ¬ W (u.take b)) = pE b (fun u => ¬ W u) :=
    pE_take_of_le hbq (fun u => ¬ W u)
  calc ∑ s ∈ Finset.range (a + 1), ∑ z : ZMod (3 ^ q), totLaw r s *
        gmass q (fun u => ¬ W (u.take b) ∧ A + s + taoTupleWeight u = a) q z
      = ∑ s ∈ Finset.range (a + 1), totLaw r s *
          (pE q (fun u => ¬ W (u.take b) ∧ A + s + taoTupleWeight u = a)).toReal := by
        apply Finset.sum_congr rfl
        intro s _
        rw [← Finset.mul_sum, sum_gmass]
    _ ≤ ∑ s ∈ Finset.range (a + 1), μ *
          (pE q (fun u => ¬ W (u.take b) ∧ A + s + taoTupleWeight u = a)).toReal :=
        Finset.sum_le_sum (fun s _ => mul_le_mul_of_nonneg_right (hμ s) ENNReal.toReal_nonneg)
    _ = μ * ∑ s ∈ Finset.range (a + 1),
          (pE q (fun u => ¬ W (u.take b) ∧ A + s + taoTupleWeight u = a)).toReal := by
        rw [Finset.mul_sum]
    _ ≤ μ * (pE q (fun u => ¬ W (u.take b))).toReal :=
        mul_le_mul_of_nonneg_left (sum_pE_disjoint q (fun u => ¬ W (u.take b)) _ A a) hμ0
    _ = μ * (pE b (fun u => ¬ W u)).toReal := by rw [hpq]

/-! ### The stage inequalities -/

/-- **One stage, mixing part.** -/
theorem stage_mixing {d k q r : ℕ} (hk : 1 ≤ k) (hkq : k ≤ q) (Γ : Finset (List ℕ+))
    (hΓ : ∀ w ∈ Γ, w.length = d) (B0 : ℕ) (hB : ∀ w ∈ Γ, Bw w ≤ B0 * 2 ^ taoTupleWeight w)
    (Amin : ℕ) (hA : ∀ w ∈ Γ, Amin ≤ taoTupleWeight w) (a : ℕ) {μ : ℝ}
    (hμ : ∀ s, totLaw r s ≤ μ) (x : ZMod (3 ^ (d + q))) :
    zmodPowFiberAverageScale k q *
        gmass (d + (q + r)) (fun as => as.take d ∈ Γ ∧ taoTupleWeight as = a) (d + k)
          (taoZModThreeProjection (Nat.add_le_add_left hkq d) x)
      ≤ gmass (d + (q + r)) (fun as => as.take d ∈ Γ ∧ taoTupleWeight as = a) (d + q) x +
        ((B0 : ℝ) / 3 ^ (d + q) + (1 / 2 : ℝ) ^ Amin) * (Γ.image taoTupleWeight).card *
          (μ * (jointMixingCoefficient / (k : ℝ) ^ 6)) := by
  have hle : d + k ≤ d + q := Nat.add_le_add_left hkq d
  set gm : ℕ → ZMod (3 ^ q) → ℝ :=
    fun A z => gmass (q + r) (fun v => True ∧ A + taoTupleWeight v = a) q z with hgm
  set c := zmodPowFiberAverageScale k q with hc
  have hc0 : 0 ≤ c := by
    simp only [hc, zmodPowFiberAverageScale]
    positivity
  have hcongr : ∀ as : List ℕ+, as.length = d + (q + r) →
      ((as.take d ∈ Γ ∧ taoTupleWeight as = a) ↔ (as.take d ∈ Γ ∧ True ∧ taoTupleWeight as = a)) :=
    fun as _ => ⟨fun h => ⟨h.1, trivial, h.2⟩, fun h => ⟨h.1, h.2.2⟩⟩
  have hF : gmass (d + (q + r)) (fun as => as.take d ∈ Γ ∧ taoTupleWeight as = a) (d + q) x =
      ∑ w ∈ Γ, (1 / 2 : ℝ) ^ taoTupleWeight w * ∑ z : ZMod (3 ^ q),
        (if hit (d + q) d w z = x then gm (taoTupleWeight w) z else 0) :=
    (gmass_congr hcongr (d + q) x).trans
      (gmass_head_tail (m := q + r) (rfl : d + q = d + q) Γ hΓ (fun _ => True) a x)
  have hC : gmass (d + (q + r)) (fun as => as.take d ∈ Γ ∧ taoTupleWeight as = a) (d + k)
        (taoZModThreeProjection hle x) =
      ∑ w ∈ Γ, (1 / 2 : ℝ) ^ taoTupleWeight w * ∑ z : ZMod (3 ^ q),
        (if hit (d + q) d w z = x then zmodPowFiberSum k q (gm (taoTupleWeight w)) z else 0) := by
    have e := (gmass_congr hcongr (d + k) (taoZModThreeProjection hle x)).trans
      (gmass_head_tail (m := q + r) (q := k) (rfl : d + k = d + k) Γ hΓ (fun _ => True) a
        (taoZModThreeProjection hle x))
    rw [e]
    apply Finset.sum_congr rfl
    intro w _
    congr 1
    have h1 : ∀ z' : ZMod (3 ^ k),
        gmass (q + r) (fun v => True ∧ taoTupleWeight w + taoTupleWeight v = a) k z' =
          ∑ z : ZMod (3 ^ q), if taoZModThreeProjection hkq z = z' then gm (taoTupleWeight w) z
            else 0 :=
      fun z' => gmass_coarse hkq _ z'
    simp_rw [h1]
    rw [sum_hit_fiber rfl rfl hkq hle w x (gm (taoTupleWeight w))]
    apply Finset.sum_congr rfl
    intro z _
    congr 1
    exact (fiberSum_eq_proj hkq _ z).symm
  rw [hF, hC]
  have hcount := count_bound Γ hΓ B0 hB Amin hA x
    (fun z A => |gm A z - c * zmodPowFiberSum k q (gm A) z|) (fun _ _ => abs_nonneg _)
  have hosc : ∀ A, ∑ z : ZMod (3 ^ q), |gm A z - c * zmodPowFiberSum k q (gm A) z| ≤
      μ * (jointMixingCoefficient / (k : ℝ) ^ 6) := by
    intro A
    have e0 : ∑ z : ZMod (3 ^ q), |gm A z - c * zmodPowFiberSum k q (gm A) z| =
        taoZModPowOscillation k q (gm A) := by
      unfold taoZModPowOscillation
      rfl
    rw [e0]
    exact osc_tail_le hk hkq hμ A a
  have hsumA : ∑ A ∈ Γ.image taoTupleWeight, ∑ z : ZMod (3 ^ q),
      |gm A z - c * zmodPowFiberSum k q (gm A) z| ≤
      ((Γ.image taoTupleWeight).card : ℝ) * (μ * (jointMixingCoefficient / (k : ℝ) ^ 6)) := by
    calc _ ≤ ∑ A ∈ Γ.image taoTupleWeight, μ * (jointMixingCoefficient / (k : ℝ) ^ 6) :=
          Finset.sum_le_sum (fun A _ => hosc A)
      _ = _ := by rw [Finset.sum_const, nsmul_eq_mul]
  have hdiff : c * ∑ w ∈ Γ, (1 / 2 : ℝ) ^ taoTupleWeight w * ∑ z : ZMod (3 ^ q),
        (if hit (d + q) d w z = x then zmodPowFiberSum k q (gm (taoTupleWeight w)) z else 0) -
      ∑ w ∈ Γ, (1 / 2 : ℝ) ^ taoTupleWeight w * ∑ z : ZMod (3 ^ q),
        (if hit (d + q) d w z = x then gm (taoTupleWeight w) z else 0) ≤
      ∑ w ∈ Γ, (1 / 2 : ℝ) ^ taoTupleWeight w * ∑ z : ZMod (3 ^ q),
        (if hit (d + q) d w z = x then
          |gm (taoTupleWeight w) z - c * zmodPowFiberSum k q (gm (taoTupleWeight w)) z| else 0) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_le_sum
    intro w _
    have hP : (0 : ℝ) ≤ (1 / 2 : ℝ) ^ taoTupleWeight w := by positivity
    have hST : c * (∑ z : ZMod (3 ^ q),
          (if hit (d + q) d w z = x then zmodPowFiberSum k q (gm (taoTupleWeight w)) z else 0)) -
        ∑ z : ZMod (3 ^ q), (if hit (d + q) d w z = x then gm (taoTupleWeight w) z else 0) ≤
        ∑ z : ZMod (3 ^ q), (if hit (d + q) d w z = x then
          |gm (taoTupleWeight w) z - c * zmodPowFiberSum k q (gm (taoTupleWeight w)) z| else 0) := by
      rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
      apply Finset.sum_le_sum
      intro z _
      split_ifs
      · rw [abs_sub_comm]
        exact le_abs_self _
      · simp
    nlinarith [mul_le_mul_of_nonneg_left hST hP]
  have hb0 : (0 : ℝ) ≤ (B0 : ℝ) / 3 ^ (d + q) + (1 / 2 : ℝ) ^ Amin := by positivity
  have h3 := mul_le_mul_of_nonneg_left hsumA hb0
  nlinarith [hdiff, hcount, h3]

/-- **One stage, bad-block part.** -/
theorem stage_bad {d q r b : ℕ} (hbq : b ≤ q) (Γ : Finset (List ℕ+))
    (hΓ : ∀ w ∈ Γ, w.length = d) (B0 : ℕ) (hB : ∀ w ∈ Γ, Bw w ≤ B0 * 2 ^ taoTupleWeight w)
    (Amin : ℕ) (hA : ∀ w ∈ Γ, Amin ≤ taoTupleWeight w) (a : ℕ) {μ : ℝ}
    (hμ : ∀ s, totLaw r s ≤ μ) (W : List ℕ+ → Prop) (x : ZMod (3 ^ (d + q))) :
    gmass (d + (q + r))
        (fun as => as.take d ∈ Γ ∧ ¬ W ((as.drop d).take b) ∧ taoTupleWeight as = a) (d + q) x ≤
      ((B0 : ℝ) / 3 ^ (d + q) + (1 / 2 : ℝ) ^ Amin) * (Γ.image taoTupleWeight).card *
        (μ * (pE b (fun u => ¬ W u)).toReal) := by
  set Φ : ZMod (3 ^ q) → ℕ → ℝ := fun z A =>
    gmass (q + r) (fun v => ¬ W (v.take b) ∧ A + taoTupleWeight v = a) q z with hΦ
  have h1 := gmass_head_tail (m := q + r) (rfl : d + q = d + q) Γ hΓ (fun v => ¬ W (v.take b)) a x
  refine (le_of_eq h1).trans ((count_bound Γ hΓ B0 hB Amin hA x Φ
    (fun z A => gmass_nonneg _ _ _ _)).trans ?_)
  have hb0 : (0 : ℝ) ≤ (B0 : ℝ) / 3 ^ (d + q) + (1 / 2 : ℝ) ^ Amin := by positivity
  rw [mul_assoc]
  apply mul_le_mul_of_nonneg_left _ hb0
  calc ∑ A ∈ Γ.image taoTupleWeight, ∑ z : ZMod (3 ^ q), Φ z A
      ≤ ∑ A ∈ Γ.image taoTupleWeight, μ * (pE b (fun u => ¬ W u)).toReal :=
        Finset.sum_le_sum (fun A _ => sum_bad_le hbq hμ W A a)
    _ = _ := by rw [Finset.sum_const, nsmul_eq_mul]

end

end Erdos1135.ND.PositiveDensity
