import TwistedDecay.JointCore

/-!
# The joint law, and the joint estimate between adjacent levels

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports.

`jointLaw n` is the law of (Syracuse offset mod `3 ^ n`, total valuation) for a random word of
length `n`, as a PMF on `ZMod (3 ^ n) × ℕ`; `jointSlice n a` is its slice at total `a`, a function on
`ZMod (3 ^ n)`. The quantity of Proposition 36.3 is `∑ₐ Osc_{m,n} (jointSlice n a)`. Here it is
bounded for `n = m + 1 ≥ 2 ^ 80` by `(2 C + 4) / n ^ 7`, over every finite set of totals.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao

noncomputable section

/-- The joint law of the offset and the total valuation. -/
noncomputable def jointLaw (n : ℕ) : PMF (ZMod (3 ^ n) × ℕ) :=
  (geom2PNatListPMF n).map (fun as => (taoSection7OffsetZMod n as, taoTupleWeight as))

/-- The joint law at total `a`, as a function of the offset. -/
noncomputable def jointSlice (n a : ℕ) (y : ZMod (3 ^ n)) : ℝ :=
  (jointLaw n (y, a)).toReal

theorem jointSlice_eq_gated (n a : ℕ) (y : ZMod (3 ^ n)) :
    jointSlice n a y =
      taoGatedSubmass (geom2PNatListPMF n) (fun as => taoTupleWeight as = a)
        (taoSection7OffsetZMod n) y := by
  classical
  unfold jointSlice jointLaw
  rw [pmf_map_apply_toReal_tsum, taoGatedSubmass_eq_tsum]
  apply tsum_congr
  intro as
  have hiff : ((y, a) = (taoSection7OffsetZMod n as, taoTupleWeight as)) ↔
      (taoTupleWeight as = a ∧ taoSection7OffsetZMod n as = y) := by
    rw [Prod.mk.injEq]
    constructor
    · rintro ⟨h1, h2⟩
      exact ⟨h2.symm, h1.symm⟩
    · rintro ⟨h1, h2⟩
      exact ⟨h2.symm, h1.symm⟩
  by_cases h : taoTupleWeight as = a ∧ taoSection7OffsetZMod n as = y
  · rw [if_pos (hiff.mpr h), if_pos h]
  · rw [if_neg (fun h' => h (hiff.mp h')), if_neg h]

theorem jointSlice_nonneg (n a : ℕ) (y : ZMod (3 ^ n)) : 0 ≤ jointSlice n a y :=
  ENNReal.toReal_nonneg

/-- Tao's slice `(k, l)` at length `n`, cut by `total ≡ c (mod M)`. -/
noncomputable def jointSliceN (n k l M : ℕ) (c : ℤ) (y : ZMod (3 ^ n)) : ℝ :=
  taoGatedSubmass (geom2PNatListPMF n)
    (fun full => taoSection6FixedAmbientGate 80 n k l full ∧ (M : ℤ) ∣ (taoTupleWeight full : ℤ) - c)
    (taoSection7OffsetZMod n) y

theorem jointSliceN_add_eq (T k l M : ℕ) (c : ℤ) (y : ZMod (3 ^ (T + (k + 1)))) :
    jointSliceN (T + (k + 1)) k l M c y = jointSliceMass 80 T k l M c y := by
  classical
  unfold jointSliceN jointSliceMass
  rw [taoGatedSubmass_eq_tsum, taoGatedSubmass_eq_tsum]
  apply tsum_congr
  intro full
  by_cases hlength : full.length = T + (k + 1)
  · have hiff : (taoSection6FixedAmbientGate 80 (T + (k + 1)) k l full ∧
          (M : ℤ) ∣ (taoTupleWeight full : ℤ) - c) ↔ jointSliceGate 80 T k l M c full := by
      unfold taoSection6FixedAmbientGate jointSliceGate
      constructor
      · rintro ⟨⟨_, h1⟩, h2⟩
        exact ⟨h1, h2⟩
      · rintro ⟨h1, h2⟩
        exact ⟨⟨hlength, h1⟩, h2⟩
    split_ifs <;> first | rfl | (exfalso; tauto)
  · have hzero : geom2PNatListPMF (T + (k + 1)) full = 0 :=
      geom2PNatListPMF_apply_eq_zero_of_length_ne _ _ hlength
    simp [hzero]

theorem joint_fixed_sliceN {n k l m M : ℕ} (hM : 0 < M) (c : ℤ) (hk : k < n)
    (hn : 2 ^ 80 ≤ n) (hmn : m + 1 = n) :
    taoZModPowOscillation m n (jointSliceN n k l M c) ≤ jointSliceConstant / (n : ℝ) ^ 12 := by
  obtain ⟨T, rfl⟩ : ∃ T, n = T + (k + 1) := ⟨n - (k + 1), by omega⟩
  have h : jointSliceN (T + (k + 1)) k l M c = jointSliceMass 80 T k l M c := by
    funext y
    exact jointSliceN_add_eq T k l M c y
  rw [h]
  exact joint_fixed_slice hM c hn hmn

/-- On Tao's global typical event the total is below `n ^ 2`. -/
theorem globalTypical_total_lt {n : ℕ} (hn : 163 ≤ n) {full : List ℕ+}
    (h : taoSection6GlobalTypical 80 n full) : taoTupleWeight full < n ^ 2 := by
  have hlen := taoSection6GlobalTypical_length h
  have hb := taoSection6GlobalTypical_typical h 0 n (by omega) (by omega)
  have hW : taoSection6IntervalWeight full 0 n = taoTupleWeight full := by
    rw [← hlen]
    simp [taoSection6IntervalWeight, taoTupleWeight, List.map_eq_flatMap]
  rw [hW, Nat.sub_zero] at hb
  have hnR : (163 : ℝ) ≤ n := by exact_mod_cast hn
  have hnpos : (0 : ℝ) < n := by linarith
  have hlog : Real.log (n : ℝ) ≤ n := (Real.log_le_sub_one_of_pos hnpos).trans (by linarith)
  have hsqrt : Real.sqrt ((n : ℝ) * Real.log n) ≤ n := by
    calc
      Real.sqrt ((n : ℝ) * Real.log n) ≤ Real.sqrt ((n : ℝ) * n) :=
        Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left hlog hnpos.le)
      _ = n := Real.sqrt_mul_self hnpos.le
  have hup := (abs_le.mp hb).2
  have hW' : ((taoTupleWeight full : ℕ) : ℝ) ≤ 162 * n := by
    have : (80 : ℝ) * (Real.sqrt ((n : ℝ) * Real.log n) + Real.log n) ≤ 80 * (n + n) := by
      gcongr
    nlinarith
  have hlt : ((taoTupleWeight full : ℕ) : ℝ) < ((n ^ 2 : ℕ) : ℝ) := by
    push_cast
    nlinarith
  exact_mod_cast hlt

private theorem eq_of_dvd_sub_of_lt {M t a b : ℕ}
    (ha : (M : ℤ) ∣ (t : ℤ) - a) (hb : (M : ℤ) ∣ (t : ℤ) - b) (haM : a < M) (hbM : b < M) :
    a = b := by
  have hd : (M : ℤ) ∣ (a : ℤ) - b := by
    have := dvd_sub hb ha
    convert this using 1
    ring
  obtain ⟨q, hq⟩ := hd
  have hMpos : (0 : ℤ) < M := by omega
  rcases lt_trichotomy q 0 with hq0 | hq0 | hq0
  · have : (M : ℤ) * q ≤ -(M : ℤ) := by nlinarith
    omega
  · rw [hq0, mul_zero] at hq
    omega
  · have : (M : ℤ) ≤ (M : ℤ) * q := by nlinarith
    omega

private theorem failure_le {n : ℕ} (hn : 2 ^ 80 ≤ n) :
    taoGatedRejectedMass (geom2PNatListPMF n) (taoSection6GlobalTypical 80 n)
      (taoSection7OffsetZMod n) ≤ 1 / (n : ℝ) ^ 7 := by
  have hn2 : 2 ≤ n := (by norm_num : 2 ≤ (2 : ℕ) ^ 80).trans hn
  rw [← taoSection6GlobalFailureMass_eq_rejectedMass]
  simpa only [Nat.cast_ofNat, show (8 * ((6 : ℝ) + 4)) = 80 by norm_num]
    using taoSection6GlobalFailureMass_le_inv_pow 6 hn2

/-- One total below `M = n ^ 2`: the slices, plus the mass outside Tao's global typical event in
the residue class of `a`. -/
theorem joint_low {m n M a : ℕ} (hn : 2 ^ 80 ≤ n) (hmn : m + 1 = n) (hM : M = n ^ 2)
    (haM : a < M) :
    taoZModPowOscillation m n (jointSlice n a) ≤
      (∑ i : taoSection6LocalGateIndex n, taoZModPowOscillation m n
        (jointSliceN n i.1 i.2 M a)) +
        2 * ∑ y, taoGatedSubmass (geom2PNatListPMF n)
          (fun full => ¬ taoSection6GlobalTypical 80 n full ∧
            (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a)
          (taoSection7OffsetZMod n) y := by
  have hmn' : m ≤ n := by omega
  have hn163 : 163 ≤ n := (by norm_num : 163 ≤ (2 : ℕ) ^ 80).trans hn
  have hg : ∀ y, (∑ i : taoSection6LocalGateIndex n, jointSliceN n i.1 i.2 M a y) =
      taoGatedSubmass (geom2PNatListPMF n)
        (fun full => ∃ i ∈ (Finset.univ : Finset (taoSection6LocalGateIndex n)),
          taoSection6FixedAmbientGate 80 n i.1 i.2 full ∧
            (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a)
        (taoSection7OffsetZMod n) y := by
    intro y
    have hdisj : ∀ i ∈ (Finset.univ : Finset (taoSection6LocalGateIndex n)),
        ∀ j ∈ (Finset.univ : Finset (taoSection6LocalGateIndex n)), i ≠ j →
          ∀ full : List ℕ+,
            (taoSection6FixedAmbientGate 80 n i.1 i.2 full ∧
              (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a) →
            (taoSection6FixedAmbientGate 80 n j.1 j.2 full ∧
              (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a) → False := by
      intro i _ j _ hij full hi hj
      exact taoSection6LocalGate_disjoint hij full ⟨hi.1, hj.1⟩
    rw [taoGatedSubmass_finset_union_eq_sum (geom2PNatListPMF n)
      (Finset.univ : Finset (taoSection6LocalGateIndex n))
      (fun (i : taoSection6LocalGateIndex n) (full : List ℕ+) =>
        taoSection6FixedAmbientGate 80 n i.1 i.2 full ∧
          (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a)
      (taoSection7OffsetZMod n) hdisj y]
    rfl
  have hdiff : ∀ y, |jointSlice n a y -
      ∑ i : taoSection6LocalGateIndex n, jointSliceN n i.1 i.2 M a y| ≤
        taoGatedSubmass (geom2PNatListPMF n)
          (fun full => ¬ taoSection6GlobalTypical 80 n full ∧
            (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a)
          (taoSection7OffsetZMod n) y := by
    intro y
    rw [jointSlice_eq_gated, hg]
    have h1 := taoGatedSubmass_le_add (geom2PNatListPMF n)
      (E := fun as => taoTupleWeight as = a)
      (G := fun full => ∃ i ∈ (Finset.univ : Finset (taoSection6LocalGateIndex n)),
          taoSection6FixedAmbientGate 80 n i.1 i.2 full ∧
            (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a)
      (H := fun full => ¬ taoSection6GlobalTypical 80 n full ∧
            (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a)
      (taoSection7OffsetZMod n) (fun full hfull => by
        by_cases hgt : taoSection6GlobalTypical 80 n full
        · left
          obtain ⟨i, hi⟩ := explicitSection6_global_subset hn full hgt
          refine ⟨i, Finset.mem_univ _, hi, ?_⟩
          rw [hfull, sub_self]
          exact dvd_zero _
        · right
          refine ⟨hgt, ?_⟩
          rw [hfull, sub_self]
          exact dvd_zero _) y
    have h2 := taoGatedSubmass_le_add (geom2PNatListPMF n)
      (E := fun full => ∃ i ∈ (Finset.univ : Finset (taoSection6LocalGateIndex n)),
          taoSection6FixedAmbientGate 80 n i.1 i.2 full ∧
            (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a)
      (G := fun as => taoTupleWeight as = a)
      (H := fun full => ¬ taoSection6GlobalTypical 80 n full ∧
            (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a)
      (taoSection7OffsetZMod n) (fun full hfull => by
        obtain ⟨i, _, _, hdvd⟩ := hfull
        by_cases hgt : taoSection6GlobalTypical 80 n full
        · left
          have htot := globalTypical_total_lt hn163 hgt
          rw [← hM] at htot
          exact eq_of_dvd_sub_of_lt (t := taoTupleWeight full)
            (by rw [sub_self]; exact dvd_zero _) hdvd htot haM
        · right
          exact ⟨hgt, hdvd⟩) y
    rw [abs_sub_le_iff]
    constructor <;> linarith
  calc
    taoZModPowOscillation m n (jointSlice n a) ≤
        taoZModPowOscillation m n
            (fun y => ∑ i : taoSection6LocalGateIndex n, jointSliceN n i.1 i.2 M a y) +
          2 * ∑ y, |jointSlice n a y -
            ∑ i : taoSection6LocalGateIndex n, jointSliceN n i.1 i.2 M a y| :=
      taoZModPowOscillation_le_add_two_mul_sum_abs_sub hmn' _ _
    _ ≤ _ := by
      apply add_le_add
      · exact taoZModPowOscillation_sum_le_sum m n
          (fun i : taoSection6LocalGateIndex n => jointSliceN n i.1 i.2 M a)
      · apply mul_le_mul_of_nonneg_left _ (by norm_num)
        exact Finset.sum_le_sum (fun y _ => hdiff y)

/-- One total at or above `M = n ^ 2`: outside Tao's global typical event. -/
theorem joint_high {m n M a : ℕ} (hn : 2 ^ 80 ≤ n) (hmn : m + 1 = n) (hM : M = n ^ 2)
    (haM : M ≤ a) :
    taoZModPowOscillation m n (jointSlice n a) ≤
      2 * ∑ y, taoGatedSubmass (geom2PNatListPMF n)
        (fun full => ¬ taoSection6GlobalTypical 80 n full ∧ taoTupleWeight full = a)
        (taoSection7OffsetZMod n) y := by
  have hmn' : m ≤ n := by omega
  have hn163 : 163 ≤ n := (by norm_num : 163 ≤ (2 : ℕ) ^ 80).trans hn
  refine (taoZModPowOscillation_le_two_mul_sum_abs hmn' _).trans ?_
  apply mul_le_mul_of_nonneg_left _ (by norm_num)
  apply Finset.sum_le_sum
  intro y _
  rw [abs_of_nonneg (jointSlice_nonneg n a y), jointSlice_eq_gated]
  apply taoGatedSubmass_mono
  intro full hfull
  refine ⟨fun hgt => ?_, hfull⟩
  have := globalTypical_total_lt hn163 hgt
  omega

/-- The slices of all totals below `M = n ^ 2` together. -/
theorem joint_slices_sum {m n M : ℕ} (hn : 2 ^ 80 ≤ n) (hmn : m + 1 = n) (hM : M = n ^ 2)
    (s : Finset ℕ) (hs : ∀ a ∈ s, a < M) :
    (∑ a ∈ s, ∑ i : taoSection6LocalGateIndex n, taoZModPowOscillation m n
      (jointSliceN n i.1 i.2 M a)) ≤ 2 * jointSliceConstant / (n : ℝ) ^ 7 := by
  have hn1 : 1 ≤ n := (by norm_num : 1 ≤ (2 : ℕ) ^ 80).trans hn
  have hnR : (1 : ℝ) ≤ n := by exact_mod_cast hn1
  have hMpos : 0 < M := by rw [hM]; positivity
  have hC := jointSliceConstant_nonneg
  set R : ℝ := jointSliceConstant / (n : ℝ) ^ 12 with hR
  have hR0 : 0 ≤ R := by positivity
  have hone : ∀ a ∈ s, (∑ i : taoSection6LocalGateIndex n, taoZModPowOscillation m n
      (jointSliceN n i.1 i.2 M a)) ≤ ((n * (2 * n) : ℕ) : ℝ) * R := by
    intro a _
    calc
      _ ≤ ∑ _i : taoSection6LocalGateIndex n, R :=
        Finset.sum_le_sum (fun i _ => joint_fixed_sliceN hMpos (a : ℤ) i.1.isLt hn hmn)
      _ = ((n * (2 * n) : ℕ) : ℝ) * R := by
        rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
        congr 1
        simp [taoSection6LocalGateIndex, Fintype.card_prod, Fintype.card_fin]
  have hcard : (s.card : ℝ) ≤ M := by
    have hsub : s ⊆ Finset.range M := fun a ha => Finset.mem_range.mpr (hs a ha)
    exact_mod_cast (Finset.card_le_card hsub).trans (Finset.card_range M).le
  have hsum : (∑ a ∈ s, ∑ i : taoSection6LocalGateIndex n, taoZModPowOscillation m n
      (jointSliceN n i.1 i.2 M a)) ≤ (M : ℝ) * (((n * (2 * n) : ℕ) : ℝ) * R) := by
    calc
      _ ≤ ∑ _a ∈ s, ((n * (2 * n) : ℕ) : ℝ) * R := Finset.sum_le_sum hone
      _ = (s.card : ℝ) * (((n * (2 * n) : ℕ) : ℝ) * R) := by
        rw [Finset.sum_const, nsmul_eq_mul]
      _ ≤ _ := mul_le_mul_of_nonneg_right hcard (by positivity)
  refine hsum.trans ?_
  have hexp : (M : ℝ) * (((n * (2 * n) : ℕ) : ℝ) * R) =
      2 * jointSliceConstant / (n : ℝ) ^ 8 := by
    rw [hR, hM]
    have hn0 : (n : ℝ) ≠ 0 := by positivity
    push_cast
    field_simp
  rw [hexp]
  apply div_le_div_of_nonneg_left (by positivity) (by positivity)
  exact pow_le_pow_right₀ hnR (by norm_num)

/-- **The joint estimate between adjacent levels.** For `n = m + 1 ≥ 2 ^ 80` and every finite set
of totals, `∑ₐ Osc_{m,n} (jointSlice n a) ≤ (2 C + 4) / n ^ 7`. -/
theorem joint_adjacent {m n : ℕ} (hn : 2 ^ 80 ≤ n) (hmn : m + 1 = n) (s : Finset ℕ) :
    ∑ a ∈ s, taoZModPowOscillation m n (jointSlice n a) ≤
      (2 * jointSliceConstant + 4) / (n : ℝ) ^ 7 := by
  obtain ⟨M, hM⟩ : ∃ M, M = n ^ 2 := ⟨_, rfl⟩
  have hfail := failure_le hn
  have herr1 : (∑ a ∈ s.filter (fun a => a < M), ∑ y, taoGatedSubmass (geom2PNatListPMF n)
      (fun full => ¬ taoSection6GlobalTypical 80 n full ∧
        (M : ℤ) ∣ (taoTupleWeight full : ℤ) - a) (taoSection7OffsetZMod n) y) ≤
        1 / (n : ℝ) ^ 7 := by
    refine (sum_taoGatedSubmass_le_rejected (geom2PNatListPMF n) _ _ _ _ ?_ ?_).trans hfail
    · intro i hi j hj hij full hDi hDj
      exact hij (eq_of_dvd_sub_of_lt hDi.2 hDj.2 (Finset.mem_filter.mp hi).2
        (Finset.mem_filter.mp hj).2)
    · intro i _ full h
      exact h.1
  have herr2 : (∑ a ∈ s.filter (fun a => ¬ a < M), ∑ y, taoGatedSubmass (geom2PNatListPMF n)
      (fun full => ¬ taoSection6GlobalTypical 80 n full ∧ taoTupleWeight full = a)
      (taoSection7OffsetZMod n) y) ≤ 1 / (n : ℝ) ^ 7 := by
    refine (sum_taoGatedSubmass_le_rejected (geom2PNatListPMF n) _ _ _ _ ?_ ?_).trans hfail
    · intro i _ j _ hij full hEi hEj
      exact hij (hEi.2.symm.trans hEj.2)
    · intro i _ full h
      exact h.1
  have hslices := joint_slices_sum hn hmn hM (s.filter (fun a => a < M))
    (fun a ha => (Finset.mem_filter.mp ha).2)
  rw [← Finset.sum_filter_add_sum_filter_not s (fun a => a < M)]
  have hA : (∑ a ∈ s.filter (fun a => a < M), taoZModPowOscillation m n (jointSlice n a)) ≤
      2 * jointSliceConstant / (n : ℝ) ^ 7 + 2 * (1 / (n : ℝ) ^ 7) := by
    refine (Finset.sum_le_sum (fun a ha =>
      joint_low hn hmn hM (Finset.mem_filter.mp ha).2)).trans ?_
    rw [Finset.sum_add_distrib, ← Finset.mul_sum]
    exact add_le_add hslices (mul_le_mul_of_nonneg_left herr1 (by norm_num))
  have hB : (∑ a ∈ s.filter (fun a => ¬ a < M), taoZModPowOscillation m n (jointSlice n a)) ≤
      2 * (1 / (n : ℝ) ^ 7) := by
    refine (Finset.sum_le_sum (fun a ha =>
      joint_high hn hmn hM (by have := (Finset.mem_filter.mp ha).2; omega))).trans ?_
    rw [← Finset.mul_sum]
    exact mul_le_mul_of_nonneg_left herr2 (by norm_num)
  calc
    _ ≤ (2 * jointSliceConstant / (n : ℝ) ^ 7 + 2 * (1 / (n : ℝ) ^ 7)) +
        2 * (1 / (n : ℝ) ^ 7) := add_le_add hA hB
    _ = (2 * jointSliceConstant + 4) / (n : ℝ) ^ 7 := by ring

end

end Erdos1135.ND.PositiveDensity
