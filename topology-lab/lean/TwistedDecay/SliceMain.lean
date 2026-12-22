import TwistedDecay.SliceTele

/-!
# The lower bound on a residue class (ledger Proposition 36.5 (d), with the parameters of this lab)

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with the lab's `TwistedDecay` and `CollatzCore` files.

Stage (v). With `J` from `exists_J_good`, a stage `N0 ≥ 44` large enough that the summed stage errors
are at most half the main term, and `Q = dpos J (N0 + 1)`:

* `exists_y0`: some residue `y0` modulo `3 ^ Q` carries mass at least `1 / (4 · 3 ^ Q)` of words of
  length `Q` whose first `N0` blocks are typical and whose total is at most `R = 66 Q`;
* `HN_lower`: a free suffix of length `h - Q` turns this into `3 ^ Q · HN ≥ c0 / √h`, with
  `c0 = exp (-16) / 20`, as long as the total `a` is within `√(2 (h + 1) + 2 V ^ 2)` of `2 h`
  and `h` is large;
* `main_lower`: telescoping (`SliceTele`) carries this to the finest level:
  `c0 / 2 ≤ 3 ^ h · √h · jointSlice h a x` for every `x` above `y0`.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao Collatz Collatz.Atoms
open Classical

noncomputable section

/-! ### Probabilities of events -/

theorem ind_add_ind_not (P : Prop) : ind P + ind (¬ P) = 1 := by
  by_cases h : P
  · rw [ind_of h, ind_of_not (fun h' => h' h), add_zero]
  · rw [ind_of_not h, ind_of h, zero_add]

theorem pE_add_compl (n : ℕ) (G : List ℕ+ → Prop) :
    (pE n G).toReal + (pE n (fun u => ¬ G u)).toReal = 1 := by
  rw [← ENNReal.toReal_add (pE_ne_top _ _) (pE_ne_top _ _)]
  have : pE n G + pE n (fun u => ¬ G u) = 1 := by
    unfold pE
    rw [← ENNReal.tsum_add, ← PMF.tsum_coe (geom2PNatListPMF n)]
    apply tsum_congr
    intro u
    rw [← mul_add, ind_add_ind_not, mul_one]
  rw [this, ENNReal.toReal_one]

theorem pE_le_add (n : ℕ) {G G1 G2 : List ℕ+ → Prop} (h : ∀ u, G u → G1 u ∨ G2 u) :
    (pE n G).toReal ≤ (pE n G1).toReal + (pE n G2).toReal := by
  rw [← ENNReal.toReal_add (pE_ne_top _ _) (pE_ne_top _ _)]
  apply ENNReal.toReal_mono (ENNReal.add_ne_top.mpr ⟨pE_ne_top _ _, pE_ne_top _ _⟩)
  unfold pE
  rw [← ENNReal.tsum_add]
  apply ENNReal.tsum_le_tsum
  intro u
  rw [← mul_add]
  apply mul_le_mul_left'
  by_cases hG : G u
  · rcases h u hG with h1 | h2
    · rw [ind_of hG, ind_of h1]
      exact le_self_add
    · rw [ind_of hG, ind_of h2]
      exact le_add_self
  · rw [ind_of_not hG]
    exact zero_le _

/-- The total of `Q` independent letters exceeds `66 Q` with probability at most `1 / 4`. -/
theorem pE_heavy_le (Q : ℕ) (hQ : 1 ≤ Q) :
    (pE Q (fun u => 66 * Q < taoTupleWeight u)).toReal ≤ 1 / 4 := by
  have hQpos : (0 : ℝ) < (Q : ℝ) := by exact_mod_cast hQ
  have hlam : (0 : ℝ) < 64 * (Q : ℝ) := by positivity
  have hC := geom2PNatListPMF_centeredWeight_absTail_le_min (by omega : 0 < Q) hlam
  have hsub : pE Q (fun u => 66 * Q < taoTupleWeight u) ≤ (geom2PNatListPMF Q).toOuterMeasure
      {as | 64 * (Q : ℝ) < |taoGeom2CenteredListWeight as|} := by
    rw [PMF.toOuterMeasure_apply]
    unfold pE
    apply ENNReal.tsum_le_tsum
    intro as
    by_cases hl : as.length = Q
    · by_cases hw : 66 * Q < taoTupleWeight as
      · have hmem : as ∈ {as : List ℕ+ | 64 * (Q : ℝ) < |taoGeom2CenteredListWeight as|} := by
          simp only [Set.mem_setOf_eq, taoGeom2CenteredListWeight, hl]
          rw [lt_abs]
          left
          have : ((66 * Q : ℕ) : ℝ) < ((taoTupleWeight as : ℕ) : ℝ) := by exact_mod_cast hw
          push_cast at this
          linarith
        rw [Set.indicator_of_mem hmem]
        simp [hw]
      · simp [hw]
    · rw [geom2PNatListPMF_apply_eq_zero_of_length_ne _ as hl, zero_mul]
      exact zero_le _
  have hfin : (geom2PNatListPMF Q).toOuterMeasure
      {as | 64 * (Q : ℝ) < |taoGeom2CenteredListWeight as|} ≠ ⊤ := by
    rw [PMF.toOuterMeasure_apply]
    exact ne_top_of_le_ne_top ENNReal.one_ne_top
      ((ENNReal.tsum_le_tsum (fun x => Set.indicator_le_self _ _ x)).trans_eq (PMF.tsum_coe _))
  have hmin : (8 : ℝ) ≤ min ((64 * (Q : ℝ)) ^ 2 / (32 * (Q : ℝ))) (64 * (Q : ℝ) / 8) := by
    have hQ1 : (1 : ℝ) ≤ (Q : ℝ) := by exact_mod_cast hQ
    apply le_min
    · rw [le_div_iff₀ (by positivity)]
      nlinarith
    · linarith
  have h9 : (9 : ℝ) ≤ Real.exp 8 := by
    have := Real.add_one_le_exp (8 : ℝ)
    linarith
  have he : 2 * Real.exp (-8) ≤ 1 / 4 := by
    rw [Real.exp_neg, ← div_eq_mul_inv, div_le_iff₀ (Real.exp_pos 8)]
    linarith
  calc (pE Q (fun u => 66 * Q < taoTupleWeight u)).toReal
      ≤ ((geom2PNatListPMF Q).toOuterMeasure
          {as | 64 * (Q : ℝ) < |taoGeom2CenteredListWeight as|}).toReal :=
        ENNReal.toReal_mono hfin hsub
    _ ≤ 2 * Real.exp (-min ((64 * (Q : ℝ)) ^ 2 / (32 * (Q : ℝ))) (64 * (Q : ℝ) / 8)) := hC
    _ ≤ 2 * Real.exp (-8) := by
        apply mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr (by linarith)) (by norm_num)
    _ ≤ 1 / 4 := he

/-! ### A heavy residue class -/

theorem exists_y0 (J N0 : ℕ)
    (hJ : ∀ N, (pE (dpos J N) (fun w => ¬ Good J N w)).toReal ≤ 1 / 2) (R : ℕ)
    (hR : (pE (dpos J (N0 + 1)) (fun u => R < taoTupleWeight u)).toReal ≤ 1 / 4) :
    ∃ y0 : ZMod (3 ^ dpos J (N0 + 1)), 1 / (4 * (3 : ℝ) ^ dpos J (N0 + 1)) ≤
      gmass (dpos J (N0 + 1))
        (fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ taoTupleWeight u ≤ R)
        (dpos J (N0 + 1)) y0 := by
  have hdQ : dpos J N0 ≤ dpos J (N0 + 1) := dpos_mono J (Nat.le_succ N0)
  have hsum := sum_gmass (dpos J (N0 + 1))
    (fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ taoTupleWeight u ≤ R) (dpos J (N0 + 1))
  have htake := pE_take_of_le hdQ (fun w => w ∈ GoodSet J N0)
  have hc := pE_add_compl (dpos J N0) (fun w => w ∈ GoodSet J N0)
  have hn : pE (dpos J N0) (fun w => ¬ w ∈ GoodSet J N0) =
      pE (dpos J N0) (fun w => ¬ Good J N0 w) := by
    simp_rw [mem_goodSet]
  rw [hn] at hc
  have hgood : 1 / 2 ≤ (pE (dpos J (N0 + 1)) (fun u => u.take (dpos J N0) ∈ GoodSet J N0)).toReal := by
    rw [htake]
    linarith [hJ N0]
  have hsplit := pE_le_add (dpos J (N0 + 1))
    (G := fun u => u.take (dpos J N0) ∈ GoodSet J N0)
    (G1 := fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ taoTupleWeight u ≤ R)
    (G2 := fun u => R < taoTupleWeight u) (fun u hu => by
      by_cases h : taoTupleWeight u ≤ R
      · exact Or.inl ⟨hu, h⟩
      · exact Or.inr (by omega))
  have hquarter : 1 / 4 ≤ ∑ z : ZMod (3 ^ dpos J (N0 + 1)), gmass (dpos J (N0 + 1))
      (fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ taoTupleWeight u ≤ R) (dpos J (N0 + 1)) z := by
    rw [hsum]
    linarith
  by_contra hcon
  push_neg at hcon
  have hlt := Finset.sum_lt_sum_of_nonempty Finset.univ_nonempty (fun y _ => hcon y)
  rw [Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul] at hlt
  have e : (((3 ^ dpos J (N0 + 1) : ℕ)) : ℝ) * (1 / (4 * (3 : ℝ) ^ dpos J (N0 + 1))) = 1 / 4 := by
    push_cast
    field_simp
  rw [e] at hlt
  linarith

/-! ### The free suffix -/

theorem gmass_sum_exchange (n : ℕ) (G : List ℕ+ → Prop) (S : Finset ℕ) (A a j : ℕ)
    (x : ZMod (3 ^ j)) :
    ∑ s ∈ S, gmass n (fun u => G u ∧ A + s + taoTupleWeight u = a) j x =
      gmass n (fun u => G u ∧ A + taoTupleWeight u ≤ a ∧ a - (A + taoTupleWeight u) ∈ S) j x := by
  simp only [gmass_eq]
  rw [← ENNReal.toReal_sum (fun s _ => gmE_ne_top _ _ _ _)]
  congr 1
  unfold gmE
  rw [← Summable.tsum_finsetSum (fun _ _ => ENNReal.summable)]
  apply tsum_congr
  intro u
  beta_reduce
  by_cases hc : (G u ∧ A + taoTupleWeight u ≤ a ∧ a - (A + taoTupleWeight u) ∈ S) ∧
      taoSection7OffsetZMod j u = x
  · rw [if_pos hc, Finset.sum_eq_single (a - (A + taoTupleWeight u))]
    · have h1 := hc.1.2.1
      exact if_pos ⟨⟨hc.1.1, by omega⟩, hc.2⟩
    · intro s _ hs
      exact if_neg (by
        rintro ⟨⟨_, h⟩, _⟩
        exact hs (by omega))
    · intro h
      exact absurd hc.1.2.2 h
  · rw [if_neg hc]
    apply Finset.sum_eq_zero
    intro s hs
    exact if_neg (by
      rintro ⟨⟨hG, h⟩, hx⟩
      exact hc ⟨⟨hG, by omega, by rwa [show a - (A + taoTupleWeight u) = s by omega]⟩, hx⟩)

theorem HN_lower (J N0 h a R : ℕ) (hQh : dpos J (N0 + 1) ≤ h) (y : ZMod (3 ^ dpos J (N0 + 1)))
    (m : ℝ) (hm0 : 0 ≤ m)
    (hm : ∀ s, a ≤ s + R → s ≤ a → m ≤ totLaw (h - dpos J (N0 + 1)) s) (hRa : R ≤ a) :
    m * gmass (dpos J (N0 + 1))
        (fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ taoTupleWeight u ≤ R) (dpos J (N0 + 1)) y ≤
      HN J N0 h a y := by
  unfold HN
  obtain ⟨r, rfl⟩ := Nat.exists_eq_add_of_le hQh
  simp only [Nat.add_sub_cancel_left] at hm
  have hdQ : dpos J N0 ≤ dpos J (N0 + 1) := dpos_mono J (Nat.le_succ N0)
  have e1 : gmass (dpos J (N0 + 1) + r)
      (fun as => as.take (dpos J N0) ∈ GoodSet J N0 ∧ taoTupleWeight as = a) (dpos J (N0 + 1)) y =
      gmass (dpos J (N0 + 1) + r)
        (fun as => (as.take (dpos J (N0 + 1))).take (dpos J N0) ∈ GoodSet J N0 ∧
          0 + taoTupleWeight as = a) (dpos J (N0 + 1)) y := by
    apply gmass_congr
    intro as _
    simp only [List.take_take, Nat.min_eq_left hdQ, zero_add]
  rw [e1, gmass_free_suffix (dpos J (N0 + 1)) r
    (fun u : List ℕ+ => u.take (dpos J N0) ∈ GoodSet J N0) 0 a y]
  have hS : ∀ s ∈ (Finset.range (a + 1)).filter (fun s => a ≤ s + R), a ≤ s + R ∧ s ≤ a := by
    intro s hs
    rw [Finset.mem_filter, Finset.mem_range] at hs
    exact ⟨hs.2, by omega⟩
  calc m * gmass (dpos J (N0 + 1))
        (fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ taoTupleWeight u ≤ R) (dpos J (N0 + 1)) y
      ≤ m * gmass (dpos J (N0 + 1))
        (fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ 0 + taoTupleWeight u ≤ a ∧
          a - (0 + taoTupleWeight u) ∈ (Finset.range (a + 1)).filter (fun s => a ≤ s + R))
        (dpos J (N0 + 1)) y := by
        apply mul_le_mul_of_nonneg_left _ hm0
        apply gmass_mono
        intro u hu
        refine ⟨hu.1, by omega, ?_⟩
        rw [Finset.mem_filter, Finset.mem_range]
        exact ⟨by omega, by omega⟩
    _ = m * ∑ s ∈ (Finset.range (a + 1)).filter (fun s => a ≤ s + R),
          gmass (dpos J (N0 + 1))
            (fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ 0 + s + taoTupleWeight u = a)
            (dpos J (N0 + 1)) y := by
        rw [gmass_sum_exchange]
    _ = ∑ s ∈ (Finset.range (a + 1)).filter (fun s => a ≤ s + R),
          m * gmass (dpos J (N0 + 1))
            (fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ 0 + s + taoTupleWeight u = a)
            (dpos J (N0 + 1)) y := Finset.mul_sum _ _ _
    _ ≤ ∑ s ∈ (Finset.range (a + 1)).filter (fun s => a ≤ s + R),
          totLaw r s * gmass (dpos J (N0 + 1))
            (fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ 0 + s + taoTupleWeight u = a)
            (dpos J (N0 + 1)) y := by
        apply Finset.sum_le_sum
        intro s hs
        obtain ⟨h1, h2⟩ := hS s hs
        exact mul_le_mul_of_nonneg_right (hm s h1 h2) (gmass_nonneg _ _ _ _)
    _ ≤ ∑ s ∈ Finset.range (a + 1),
          totLaw r s * gmass (dpos J (N0 + 1))
            (fun u => u.take (dpos J N0) ∈ GoodSet J N0 ∧ 0 + s + taoTupleWeight u = a)
            (dpos J (N0 + 1)) y := by
        apply Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
        intro s _ _
        exact mul_nonneg (totLaw_nonneg _ _) (gmass_nonneg _ _ _ _)

/-! ### The window arithmetic -/

theorem window_arith (Q V R C1 h a s : ℕ) (hR : R = 66 * Q) (hC1 : C1 = R + 2 * Q + 1)
    (hD : ((a : ℤ) - 2 * h) ^ 2 ≤ 2 * ((h : ℤ) + 1) + 2 * (V : ℤ) ^ 2)
    (hh1 : 9 + 4 * V ≤ h) (hh2 : 2 * R + 300 + V ^ 2 + C1 ^ 2 ≤ h) (hh3 : Q + 1 ≤ h)
    (hs1 : a ≤ s + R) (hs2 : s ≤ a) :
    1 ≤ h - Q ∧ 129 ≤ s ∧ ((s : ℤ) - 2 * ((h - Q : ℕ) : ℤ) + 1) ^ 2 ≤ 8 * ((s : ℤ) - 1) ∧
      s ≤ 3 * h ∧ R ≤ a := by
  have hhQ : (((h - Q : ℕ) : ℤ)) = (h : ℤ) - Q := by
    rw [Nat.cast_sub (by omega)]
  have i1 : ((9 + 4 * V : ℕ) : ℤ) ≤ (h : ℤ) := by exact_mod_cast hh1
  have i2 : ((2 * R + 300 + V ^ 2 + C1 ^ 2 : ℕ) : ℤ) ≤ (h : ℤ) := by exact_mod_cast hh2
  have i3 : (a : ℤ) ≤ (s : ℤ) + R := by exact_mod_cast hs1
  have i4 : (s : ℤ) ≤ (a : ℤ) := by exact_mod_cast hs2
  have iR : (R : ℤ) = 66 * Q := by rw [hR]; push_cast; ring
  have iC : (C1 : ℤ) = R + 2 * Q + 1 := by rw [hC1]; push_cast; ring
  push_cast at i1 i2
  have hV : (0 : ℤ) ≤ V := by positivity
  have hQ : (0 : ℤ) ≤ Q := by positivity
  have hH : (0 : ℤ) ≤ h := by positivity
  -- |a - 2h| ≤ h / 2
  have p : (9 + 4 * (V : ℤ)) * (1 + 4 * (V : ℤ)) ≤ (h : ℤ) * ((h : ℤ) - 8) :=
    mul_le_mul i1 (by linarith) (by positivity) hH
  have hsq : (2 * ((a : ℤ) - 2 * h)) ^ 2 ≤ (h : ℤ) ^ 2 := by nlinarith
  obtain ⟨hlo, hup⟩ := abs_le_of_sq_le_sq' hsq hH
  have hV2 := sq_nonneg (V : ℤ)
  have hC2 := sq_nonneg (C1 : ℤ)
  have hRa : (R : ℤ) ≤ a := by linarith
  have hs129 : (129 : ℤ) ≤ s := by linarith
  have hs3 : (s : ℤ) ≤ 3 * h := by linarith
  -- the window
  have hE1 : (s : ℤ) - 2 * ((h : ℤ) - Q) + 1 =
      ((a : ℤ) - 2 * h) + (2 * (Q : ℤ) + 1 - ((a : ℤ) - s)) := by ring
  have hEab : ((2 * (Q : ℤ) + 1 - ((a : ℤ) - s))) ^ 2 ≤ (C1 : ℤ) ^ 2 := by
    have e1 : 2 * (Q : ℤ) + 1 - ((a : ℤ) - s) ≤ C1 := by rw [iC]; linarith
    have e2 : -(C1 : ℤ) ≤ 2 * (Q : ℤ) + 1 - ((a : ℤ) - s) := by rw [iC]; linarith
    exact sq_le_sq' e2 e1
  have hwin : ((s : ℤ) - 2 * ((h : ℤ) - Q) + 1) ^ 2 ≤ 8 * ((s : ℤ) - 1) := by
    rw [hE1]
    have q1 : (((a : ℤ) - 2 * h) + (2 * (Q : ℤ) + 1 - ((a : ℤ) - s))) ^ 2 ≤
        2 * ((a : ℤ) - 2 * h) ^ 2 + 2 * (2 * (Q : ℤ) + 1 - ((a : ℤ) - s)) ^ 2 := by
      nlinarith [sq_nonneg (((a : ℤ) - 2 * h) - (2 * (Q : ℤ) + 1 - ((a : ℤ) - s)))]
    linarith
  refine ⟨by omega, by exact_mod_cast hs129, ?_, by exact_mod_cast hs3, by exact_mod_cast hRa⟩
  rw [hhQ]
  exact hwin

theorem totLaw_window (r s h : ℕ) (hr : 1 ≤ r) (hs1 : 129 ≤ s)
    (hw : ((s : ℤ) - 2 * (r : ℤ) + 1) ^ 2 ≤ 8 * ((s : ℤ) - 1)) (hsh : s ≤ 3 * h) (hh : 0 < h) :
    Real.exp (-16) / (5 * Real.sqrt h) ≤ totLaw r s := by
  have hl := totLaw_lower r s 8 hr (by omega) (by push_cast; linarith) (by omega) (by omega)
  have e : -(2 * ((8 : ℕ) : ℝ)) = -16 := by norm_num
  rw [e] at hl
  have ha := Real.sqrt_nonneg (2 * (s : ℝ))
  have hb := Real.sqrt_nonneg (h : ℝ)
  have ha2 := Real.sq_sqrt (show (0 : ℝ) ≤ 2 * (s : ℝ) by positivity)
  have hb2 := Real.sq_sqrt (show (0 : ℝ) ≤ (h : ℝ) by positivity)
  have hsh' : (s : ℝ) ≤ 3 * (h : ℝ) := by exact_mod_cast hsh
  have hab : 0 ≤ 2 * Real.sqrt (2 * (s : ℝ)) + 5 * Real.sqrt h := by positivity
  have key : 2 * Real.sqrt (2 * (s : ℝ)) ≤ 5 * Real.sqrt h := by nlinarith
  have hT := totLaw_nonneg r s
  have hpos : 0 < 5 * Real.sqrt h := by
    have : 0 < Real.sqrt h := Real.sqrt_pos.mpr (by exact_mod_cast hh)
    positivity
  rw [div_le_iff₀ hpos]
  nlinarith

/-! ### The telescoping to the finest level -/

theorem le_dpos (J n : ℕ) (hJ : 1 ≤ J) : n ≤ dpos J n := by
  induction n with
  | zero => exact Nat.zero_le _
  | succ n ih =>
    rw [dpos_succ]
    omega

theorem exists_stage (J N0 h : ℕ) (hJ : 1 ≤ J) (hQ : dpos J (N0 + 1) ≤ h) :
    ∃ M, N0 ≤ M ∧ dpos J (M + 1) ≤ h ∧ h ≤ dpos J (M + 2) := by
  have hex : ∃ M, h < dpos J (M + 1) := ⟨h, by have := le_dpos J (h + 1) hJ; omega⟩
  have hM' := Nat.find_spec hex
  have hpos : N0 + 1 ≤ Nat.find hex := by
    by_contra hc
    push_neg at hc
    have := dpos_mono J (show Nat.find hex + 1 ≤ N0 + 1 by omega)
    omega
  refine ⟨Nat.find hex - 1, by omega, ?_, ?_⟩
  · have := Nat.find_min hex (show Nat.find hex - 1 < Nat.find hex by omega)
    exact not_lt.mp this
  · rw [show Nat.find hex - 1 + 2 = Nat.find hex + 1 by omega]
    exact hM'.le

theorem tele_full (J N0 h a : ℕ) (hN0 : 44 ≤ N0) (hh0 : 0 < h) (M : ℕ) (hM : N0 ≤ M)
    (h1 : dpos J (M + 1) ≤ h) (h2 : h ≤ dpos J (M + 2)) (hQ : dpos J (N0 + 1) ≤ h)
    (x : ZMod (3 ^ h)) :
    (3 : ℝ) ^ dpos J (N0 + 1) * HN J N0 h a (taoZModThreeProjection hQ x) ≤
      (3 : ℝ) ^ h * jointSlice h a x + (∑ N ∈ Finset.Ico N0 (M + 1), eN J N) / Real.sqrt h := by
  rcases Nat.eq_or_lt_of_le hM with rfl | hlt
  · have := stage_last J N0 h a hN0 h1 h2 hh0 x
    rw [Finset.sum_Ico_succ_top (le_refl N0), Finset.Ico_self, Finset.sum_empty, zero_add]
    exact this
  · obtain ⟨m, rfl⟩ : ∃ m, M = N0 + 1 + m := ⟨M - N0 - 1, by omega⟩
    have t := tele J N0 h a hN0 hh0 m h1 (taoZModThreeProjection h1 x)
    rw [taoZModThreeProjection_comp_apply] at t
    have l := stage_last J (N0 + 1 + m) h a (by omega) h1 h2 hh0 x
    rw [Finset.sum_Ico_succ_top (by omega : N0 ≤ N0 + 1 + m), add_div]
    linarith

/-! ### The lower bound on a residue class -/

/-- **Proposition 36.5 (d)**, in the form used here: there are a level `Q`, a residue `y0` modulo
`3 ^ Q` and a constant `c1 > 0` such that, for every `V`, all large `h`, every total `a` with
`(a - 2h)^2 ≤ 2 (h + 1) + 2 V^2` and every residue `x` modulo `3 ^ h` above `y0`,
`c1 ≤ 3 ^ h · √h · jointSlice h a x`. -/
theorem main_lower : ∃ Q : ℕ, ∃ y0 : ZMod (3 ^ Q), ∃ c1 : ℝ, 0 < c1 ∧ ∀ V : ℕ, ∃ h0 : ℕ,
    ∀ h a : ℕ, h0 ≤ h → ((a : ℤ) - 2 * h) ^ 2 ≤ 2 * ((h : ℤ) + 1) + 2 * (V : ℤ) ^ 2 →
      ∀ (hQ : Q ≤ h) (x : ZMod (3 ^ h)), taoZModThreeProjection hQ x = y0 →
        c1 ≤ (3 : ℝ) ^ h * Real.sqrt h * jointSlice h a x := by
  obtain ⟨J, hJ1, hJ⟩ := exists_J_good
  have hc0 : 0 < Real.exp (-16) / 20 := by positivity
  obtain ⟨n, hn⟩ := exists_nat_gt (4 * KJ J / (Real.exp (-16) / 20))
  obtain ⟨N0, hN0, hNbig⟩ : ∃ N0 : ℕ, 44 ≤ N0 ∧ 4 * KJ J / (Real.exp (-16) / 20) < (N0 : ℝ) :=
    ⟨n + 44, by omega, by push_cast; linarith⟩
  have hK : 2 * KJ J / (N0 : ℝ) ≤ Real.exp (-16) / 20 / 2 := by
    have hpos : (0 : ℝ) < (N0 : ℝ) := by
      have : (44 : ℝ) ≤ (N0 : ℝ) := by exact_mod_cast hN0
      linarith
    have h4 : 4 * KJ J < Real.exp (-16) / 20 * (N0 : ℝ) := by
      rw [div_lt_iff₀ hc0] at hNbig
      linarith
    rw [div_le_iff₀ hpos]
    linarith
  have hQ1 : 1 ≤ dpos J (N0 + 1) := (by omega : 1 ≤ N0 + 1).trans (le_dpos J _ hJ1)
  obtain ⟨y0, hy0⟩ := exists_y0 J (N0) hJ (66 * dpos J (N0 + 1))
    (pE_heavy_le _ hQ1)
  refine ⟨dpos J (N0 + 1), y0, Real.exp (-16) / 20 / 2, by positivity, fun V => ?_⟩
  refine ⟨9 + 4 * V + 2 * (66 * dpos J (N0 + 1)) + 300 + V ^ 2 +
    (66 * dpos J (N0 + 1) + 2 * dpos J (N0 + 1) + 1) ^ 2 + dpos J (N0 + 1) + 1,
    fun h a hh hD hQ x hx => ?_⟩
  have hh1 : 9 + 4 * V ≤ h := by omega
  have hh2 : 2 * (66 * dpos J (N0 + 1)) + 300 + V ^ 2 +
      (66 * dpos J (N0 + 1) + 2 * dpos J (N0 + 1) + 1) ^ 2 ≤ h := by omega
  have hh3 : dpos J (N0 + 1) + 1 ≤ h := by omega
  have hh0 : 0 < h := by omega
  have hsq : 0 < Real.sqrt h := Real.sqrt_pos.mpr (by exact_mod_cast hh0)
  -- the main term at the level `Q`
  have hwin := fun s (hs1 : a ≤ s + 66 * dpos J (N0 + 1)) (hs2 : s ≤ a) =>
    window_arith (dpos J (N0 + 1)) V (66 * dpos J (N0 + 1))
      (66 * dpos J (N0 + 1) + 2 * dpos J (N0 + 1) + 1) h a s rfl rfl hD hh1 hh2 hh3 hs1 hs2
  have hm : ∀ s, a ≤ s + 66 * dpos J (N0 + 1) → s ≤ a →
      Real.exp (-16) / (5 * Real.sqrt h) ≤ totLaw (h - dpos J (N0 + 1)) s := by
    intro s hs1 hs2
    obtain ⟨w1, w2, w3, w4, _⟩ := hwin s hs1 hs2
    exact totLaw_window _ s h w1 w2 w3 w4 hh0
  have hRa : 66 * dpos J (N0 + 1) ≤ a := (hwin a (by omega) le_rfl).2.2.2.2
  have hlow := HN_lower J (N0) h a (66 * dpos J (N0 + 1)) hQ y0
    (Real.exp (-16) / (5 * Real.sqrt h)) (by positivity) hm hRa
  have hmF := mul_le_mul_of_nonneg_left hy0 (show 0 ≤ Real.exp (-16) / (5 * Real.sqrt h) by positivity)
  have h3Q : (0 : ℝ) < 3 ^ dpos J (N0 + 1) := by positivity
  have e3 : (3 : ℝ) ^ dpos J (N0 + 1) *
      (Real.exp (-16) / (5 * Real.sqrt h) * (1 / (4 * (3 : ℝ) ^ dpos J (N0 + 1)))) =
      Real.exp (-16) / 20 / Real.sqrt h := by
    field_simp
    ring
  have hmain : Real.exp (-16) / 20 / Real.sqrt h ≤
      (3 : ℝ) ^ dpos J (N0 + 1) * HN J (N0) h a y0 := by
    rw [← e3]
    exact mul_le_mul_of_nonneg_left (hmF.trans hlow) h3Q.le
  -- the telescoping
  obtain ⟨M, hM, h1, h2⟩ := exists_stage J (N0) h hJ1 hQ
  have ht := tele_full J (N0) h a hN0 hh0 M hM h1 h2 hQ x
  rw [hx] at ht
  have hsum := sum_eN_le J (N0) (M + 1) hJ1 hN0 (by omega)
  have herr : (∑ N ∈ Finset.Ico (N0) (M + 1), eN J N) / Real.sqrt h ≤
      Real.exp (-16) / 20 / 2 / Real.sqrt h :=
    div_le_div_of_nonneg_right (hsum.trans hK) hsq.le
  have esplit : Real.exp (-16) / 20 / Real.sqrt h =
      Real.exp (-16) / 20 / 2 / Real.sqrt h + Real.exp (-16) / 20 / 2 / Real.sqrt h := by ring
  have hfin : Real.exp (-16) / 20 / 2 / Real.sqrt h ≤ (3 : ℝ) ^ h * jointSlice h a x := by
    linarith
  rw [div_le_iff₀ hsq] at hfin
  calc Real.exp (-16) / 20 / 2 ≤ (3 : ℝ) ^ h * jointSlice h a x * Real.sqrt h := hfin
    _ = (3 : ℝ) ^ h * Real.sqrt h * jointSlice h a x := by ring

end

end Erdos1135.ND.PositiveDensity
