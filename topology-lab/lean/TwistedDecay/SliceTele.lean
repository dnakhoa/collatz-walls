import TwistedDecay.SliceStage

/-!
# The stages with the block parameters, their errors, and the telescoping

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with the lab's `TwistedDecay` and `CollatzCore` files.

Stage (iv), continued. With the blocks of `SliceBlocks` (block `N` of length `J + N`, starting at
`dpos J N`), stage `N` uses the head of the first `N` blocks, the coarse level `k = J + N` and the
fine level `q = (J + N) + (J + N + 1)`, so that the coarse modulus of stage `N + 1` is the fine
modulus of stage `N`.

* `HN J N h a x`: the mass of words of length `h` and total `a` whose first `N` blocks are
  typical, at the residue `x` modulo `3 ^ dpos J (N + 1)`.
* `stage_step` (`N ≥ 44`, `dpos J (N + 2) ≤ h`):
  `3 ^ dpos J (N+1) · HN_N (π x) ≤ 3 ^ dpos J (N+2) · HN_{N+1} x + eN J N / √h`.
* `stage_last` (`dpos J (M+1) ≤ h ≤ dpos J (M+2)`):
  `3 ^ dpos J (M+1) · HN_M (π x) ≤ 3 ^ h · jointSlice h a x + eN J M / √h`.
* `eN_le`: `eN J N ≤ KJ J / N ^ 2` (summability), with
  `KJ J = 5 (B0 J + 1) (jointMixingCoefficient + 1440 · 800 ^ 6)`.
* `tele`: the telescoped inequality from stage `N0` to stage `N0 + 1 + m`.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao Collatz Collatz.Atoms
open Classical

noncomputable section

attribute [local irreducible] B0

theorem B0_add_one_nonneg (J : ℕ) : (0 : ℝ) ≤ (B0 J : ℝ) + 1 := by
  have := Nat.cast_nonneg (α := ℝ) (B0 J)
  linarith

theorem jmc_nonneg : 0 ≤ jointMixingCoefficient := by
  unfold jointMixingCoefficient
  have := jointSliceConstant_nonneg
  positivity

/-! ### The stage lemmas with general moduli -/

theorem stage_mixing' {d k q r L L' : ℕ} (hk : 1 ≤ k) (hkq : k ≤ q) (hL : d + q = L)
    (hL' : d + k = L') (hle : L' ≤ L) (Γ : Finset (List ℕ+))
    (hΓ : ∀ w ∈ Γ, w.length = d) (B0 : ℕ) (hB : ∀ w ∈ Γ, Bw w ≤ B0 * 2 ^ taoTupleWeight w)
    (Amin : ℕ) (hA : ∀ w ∈ Γ, Amin ≤ taoTupleWeight w) (a : ℕ) {μ : ℝ}
    (hμ : ∀ s, totLaw r s ≤ μ) (x : ZMod (3 ^ L)) :
    zmodPowFiberAverageScale k q *
        gmass (d + (q + r)) (fun as => as.take d ∈ Γ ∧ taoTupleWeight as = a) L'
          (taoZModThreeProjection hle x)
      ≤ gmass (d + (q + r)) (fun as => as.take d ∈ Γ ∧ taoTupleWeight as = a) L x +
        ((B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ Amin) * (Γ.image taoTupleWeight).card *
          (μ * (jointMixingCoefficient / (k : ℝ) ^ 6)) := by
  subst hL
  subst hL'
  exact stage_mixing hk hkq Γ hΓ B0 hB Amin hA a hμ x

theorem stage_bad' {d q r b L : ℕ} (hbq : b ≤ q) (hL : d + q = L) (Γ : Finset (List ℕ+))
    (hΓ : ∀ w ∈ Γ, w.length = d) (B0 : ℕ) (hB : ∀ w ∈ Γ, Bw w ≤ B0 * 2 ^ taoTupleWeight w)
    (Amin : ℕ) (hA : ∀ w ∈ Γ, Amin ≤ taoTupleWeight w) (a : ℕ) {μ : ℝ}
    (hμ : ∀ s, totLaw r s ≤ μ) (W : List ℕ+ → Prop) (x : ZMod (3 ^ L)) :
    gmass (d + (q + r))
        (fun as => as.take d ∈ Γ ∧ ¬ W ((as.drop d).take b) ∧ taoTupleWeight as = a) L x ≤
      ((B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ Amin) * (Γ.image taoTupleWeight).card *
        (μ * (pE b (fun u => ¬ W u)).toReal) := by
  subst hL
  exact stage_bad hbq Γ hΓ B0 hB Amin hA a hμ W x

theorem gmass_split (n : ℕ) (G P : List ℕ+ → Prop) (j : ℕ) (x : ZMod (3 ^ j)) :
    gmass n G j x =
      gmass n (fun as => G as ∧ P as) j x + gmass n (fun as => G as ∧ ¬ P as) j x := by
  simp only [gmass_eq]
  rw [← ENNReal.toReal_add (gmE_ne_top _ _ _ _) (gmE_ne_top _ _ _ _)]
  congr 1
  unfold gmE
  rw [← ENNReal.tsum_add]
  apply tsum_congr
  intro as
  by_cases hG : G as <;> by_cases hP : P as <;>
    by_cases hx : taoSection7OffsetZMod j as = x <;> simp [hG, hP, hx]

/-! ### Error normalisation -/

theorem three_pow_mul_beta_le (L B0 A : ℕ) (h : 3 ^ L ≤ 2 ^ A) :
    (3 : ℝ) ^ L * ((B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ A) ≤ B0 + 1 := by
  have h3 : (0 : ℝ) < 3 ^ L := by positivity
  have h' : (3 : ℝ) ^ L ≤ 2 ^ A := by exact_mod_cast h
  have e : (3 : ℝ) ^ L * (1 / 2 : ℝ) ^ A ≤ 1 := by
    rw [one_div_pow, mul_one_div, div_le_one (by positivity)]
    exact h'
  have e2 : (3 : ℝ) ^ L * ((B0 : ℝ) / 3 ^ L) = B0 := by
    field_simp
  rw [mul_add, e2]
  linarith

theorem err_norm {L B0 A : ℕ} (hLA : 3 ^ L ≤ 2 ^ A) {card D : ℝ} (hcard : card ≤ D)
    (hc0 : 0 ≤ card) {μ U : ℝ} (hμ0 : 0 ≤ μ) (hμ : μ ≤ U) {X : ℝ} (hX : 0 ≤ X) :
    (3 : ℝ) ^ L * (((B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ A) * card * (μ * X)) ≤
      ((B0 : ℝ) + 1) * D * (U * X) := by
  have hβ := three_pow_mul_beta_le L B0 A hLA
  have hD : 0 ≤ D := hc0.trans hcard
  have hB1 : (0 : ℝ) ≤ (B0 : ℝ) + 1 := by positivity
  calc (3 : ℝ) ^ L * (((B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ A) * card * (μ * X))
      = ((3 : ℝ) ^ L * ((B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ A)) * card * (μ * X) := by ring
    _ ≤ ((B0 : ℝ) + 1) * D * (U * X) := by
        apply mul_le_mul (mul_le_mul hβ hcard hc0 hB1) (mul_le_mul_of_nonneg_right hμ hX)
          (mul_nonneg hμ0 hX) (mul_nonneg hB1 hD)

/-! ### The stage parameters -/

/-- The least total of a good head of `N` blocks, rounded up. -/
def aMin (J N : ℕ) : ℕ := (9 * dpos J N + 4) / 5

theorem aMin_le (J N : ℕ) (w : List ℕ+) (h : Good J N w) : aMin J N ≤ taoTupleWeight w := by
  have := (good_total J N w h).1
  unfold aMin
  omega

theorem nine_le_aMin (J N : ℕ) : 9 * dpos J N ≤ 5 * aMin J N := by
  unfold aMin
  omega

theorem three_pow_le_two_pow_aMin (J N : ℕ) (hN : 44 ≤ N) :
    3 ^ dpos J (N + 2) ≤ 2 ^ aMin J N := by
  have h := exponent_bound_of J N hN (aMin J N) (nine_le_aMin J N)
  calc 3 ^ dpos J (N + 2) ≤ 3 ^ dpos J (N + 2) * 2 ^ N :=
        Nat.le_mul_of_pos_right _ (by positivity)
    _ ≤ 2 ^ aMin J N := h

/-- The stage mass: words of length `h` and total `a` whose first `N` blocks are typical, at the
residue `x` modulo `3 ^ dpos J (N + 1)`. -/
def HN (J N h a : ℕ) (x : ZMod (3 ^ dpos J (N + 1))) : ℝ :=
  gmass h (fun as => as.take (dpos J N) ∈ GoodSet J N ∧ taoTupleWeight as = a) (dpos J (N + 1)) x

/-- The stage error (multiplied by `√h`). -/
def eN (J N : ℕ) : ℝ :=
  ((B0 J : ℝ) + 1) * (2 * (dpos J N : ℝ) + 1) * (1 + (dpos J (N + 2) : ℝ)) *
    (jointMixingCoefficient / ((J + N : ℕ) : ℝ) ^ 6 + (pE (J + N) (fun u => ¬ Win J N u)).toReal)

theorem goodSet_props (J N : ℕ) :
    (∀ w ∈ GoodSet J N, w.length = dpos J N) ∧
    (∀ w ∈ GoodSet J N, Bw w ≤ B0 J * 2 ^ taoTupleWeight w) ∧
    (∀ w ∈ GoodSet J N, aMin J N ≤ taoTupleWeight w) :=
  ⟨fun w hw => good_length J N w (mem_goodSet.mp hw),
   fun w hw => Bw_good J N w (mem_goodSet.mp hw),
   fun w hw => aMin_le J N w (mem_goodSet.mp hw)⟩

theorem card_totals_le_real (J N : ℕ) :
    (((GoodSet J N).image taoTupleWeight).card : ℝ) ≤ 2 * (dpos J N : ℝ) + 1 := by
  have := card_totals_le J N
  exact_mod_cast this

theorem mem_goodSet_succ_take (J N : ℕ) (as : List ℕ+) :
    as.take (dpos J (N + 1)) ∈ GoodSet J (N + 1) ↔
      as.take (dpos J N) ∈ GoodSet J N ∧ Win J N ((as.drop (dpos J N)).take (J + N)) := by
  rw [mem_goodSet, mem_goodSet]
  have hle : dpos J N ≤ dpos J (N + 1) := dpos_mono J (Nat.le_succ N)
  show Good J N ((as.take (dpos J (N + 1))).take (dpos J N)) ∧
      Win J N ((as.take (dpos J (N + 1))).drop (dpos J N)) ↔ _
  rw [List.take_take, Nat.min_eq_left hle, List.drop_take, dpos_succ,
    Nat.add_sub_cancel_left]

theorem scale_mul (d k q : ℕ) :
    (3 : ℝ) ^ (d + q) * zmodPowFiberAverageScale k q = (3 : ℝ) ^ (d + k) := by
  unfold zmodPowFiberAverageScale
  push_cast
  rw [pow_add, pow_add]
  field_simp

theorem totLaw_le_mu (r Q h s : ℕ) (hh : r + Q = h) (hh0 : 0 < h) :
    totLaw r s ≤ (1 + (Q : ℝ)) / Real.sqrt h := by
  have hsq : 0 < Real.sqrt h := Real.sqrt_pos.mpr (by exact_mod_cast hh0)
  have := totLaw_mul_sqrt_le r Q s
  have e : (r : ℝ) + (Q : ℝ) = (h : ℝ) := by
    rw [← hh]
    push_cast
    ring
  rw [e] at this
  rw [le_div_iff₀ hsq]
  exact this

/-! ### One stage with the block parameters -/

theorem stage_step (J N h a : ℕ) (hN : 44 ≤ N) (hh : dpos J (N + 2) ≤ h) (hh0 : 0 < h)
    (x : ZMod (3 ^ dpos J (N + 2))) :
    (3 : ℝ) ^ dpos J (N + 1) * HN J N h a (taoZModThreeProjection (dpos_mono J (by omega)) x) ≤
      (3 : ℝ) ^ dpos J (N + 2) * HN J (N + 1) h a x + eN J N / Real.sqrt h := by
  unfold HN
  have hLq : dpos J N + (J + N + (J + (N + 1))) = dpos J (N + 2) := by
    rw [dpos_succ, dpos_succ]
    ring
  have hL' : dpos J N + (J + N) = dpos J (N + 1) := rfl
  have hle : dpos J (N + 1) ≤ dpos J (N + 2) := dpos_mono J (by omega)
  have hn : dpos J N + (J + N + (J + (N + 1)) + (h - dpos J (N + 2))) = h := by omega
  obtain ⟨hΓ, hB, hA⟩ := goodSet_props J N
  have hμ : ∀ s, totLaw (h - dpos J (N + 2)) s ≤ (1 + (dpos J (N + 2) : ℝ)) / Real.sqrt h :=
    fun s => totLaw_le_mu _ _ h s (by omega) hh0
  have hsq : 0 < Real.sqrt h := Real.sqrt_pos.mpr (by exact_mod_cast hh0)
  have hμ0 : (0 : ℝ) ≤ (1 + (dpos J (N + 2) : ℝ)) / Real.sqrt h := by positivity
  have hmix := stage_mixing' (r := h - dpos J (N + 2)) (by omega : 1 ≤ J + N)
    (by omega : J + N ≤ J + N + (J + (N + 1))) hLq hL' hle (GoodSet J N) hΓ (B0 J) hB
    (aMin J N) hA a hμ x
  have hbad := stage_bad' (r := h - dpos J (N + 2)) (b := J + N)
    (by omega : J + N ≤ J + N + (J + (N + 1))) hLq (GoodSet J N) hΓ (B0 J) hB (aMin J N) hA a
    hμ (Win J N) x
  rw [hn] at hmix hbad
  -- split off the atypical block
  have hsplit := gmass_split h (fun as => as.take (dpos J N) ∈ GoodSet J N ∧ taoTupleWeight as = a)
    (fun as => Win J N ((as.drop (dpos J N)).take (J + N))) (dpos J (N + 2)) x
  have hgood : gmass h (fun as => (as.take (dpos J N) ∈ GoodSet J N ∧ taoTupleWeight as = a) ∧
        Win J N ((as.drop (dpos J N)).take (J + N))) (dpos J (N + 2)) x =
      gmass h (fun as => as.take (dpos J (N + 1)) ∈ GoodSet J (N + 1) ∧ taoTupleWeight as = a)
        (dpos J (N + 2)) x := by
    apply gmass_congr
    intro as _
    rw [mem_goodSet_succ_take]
    tauto
  have hbad' : gmass h (fun as => (as.take (dpos J N) ∈ GoodSet J N ∧ taoTupleWeight as = a) ∧
        ¬ Win J N ((as.drop (dpos J N)).take (J + N))) (dpos J (N + 2)) x =
      gmass h (fun as => as.take (dpos J N) ∈ GoodSet J N ∧
        ¬ Win J N ((as.drop (dpos J N)).take (J + N)) ∧ taoTupleWeight as = a)
        (dpos J (N + 2)) x := by
    apply gmass_congr
    intro as _
    tauto
  rw [hgood, hbad'] at hsplit
  -- normalise
  have h3L : (0 : ℝ) < 3 ^ dpos J (N + 2) := by positivity
  have hsc : (3 : ℝ) ^ dpos J (N + 2) * zmodPowFiberAverageScale (J + N) (J + N + (J + (N + 1))) =
      (3 : ℝ) ^ dpos J (N + 1) := by
    rw [← hLq, ← hL', scale_mul]
  have hLA := three_pow_le_two_pow_aMin J N hN
  have hcard := card_totals_le_real J N
  have hX : 0 ≤ jointMixingCoefficient / ((J + N : ℕ) : ℝ) ^ 6 := by
    have := jmc_nonneg
    positivity
  have hY : 0 ≤ (pE (J + N) (fun u => ¬ Win J N u)).toReal := ENNReal.toReal_nonneg
  have hE1 := err_norm (B0 := B0 J) hLA hcard (Nat.cast_nonneg _) hμ0 (le_refl _) hX
  have hE2 := err_norm (B0 := B0 J) hLA hcard (Nat.cast_nonneg _) hμ0 (le_refl _) hY
  have heN : eN J N / Real.sqrt h =
      ((B0 J : ℝ) + 1) * (2 * (dpos J N : ℝ) + 1) *
          ((1 + (dpos J (N + 2) : ℝ)) / Real.sqrt h *
            (jointMixingCoefficient / ((J + N : ℕ) : ℝ) ^ 6)) +
        ((B0 J : ℝ) + 1) * (2 * (dpos J N : ℝ) + 1) *
          ((1 + (dpos J (N + 2) : ℝ)) / Real.sqrt h *
            (pE (J + N) (fun u => ¬ Win J N u)).toReal) := by
    unfold eN
    ring
  have m1 := mul_le_mul_of_nonneg_left hmix h3L.le
  have m2 := mul_le_mul_of_nonneg_left hbad h3L.le
  set g0 := gmass h (fun as => as.take (dpos J N) ∈ GoodSet J N ∧ taoTupleWeight as = a)
    (dpos J (N + 1)) (taoZModThreeProjection hle x)
  have hcomb : (3 : ℝ) ^ dpos J (N + 2) *
      (zmodPowFiberAverageScale (J + N) (J + N + (J + (N + 1))) * g0) =
      (3 : ℝ) ^ dpos J (N + 1) * g0 := by
    rw [← mul_assoc, hsc]
  rw [heN]
  nlinarith [m1, m2, hE1, hE2, hcomb, hsplit]

/-- The last, partial stage: from the modulus `3 ^ dpos J (M + 1)` to `3 ^ h`. -/
theorem stage_last (J M h a : ℕ) (hM : 44 ≤ M) (h1 : dpos J (M + 1) ≤ h)
    (h2 : h ≤ dpos J (M + 2)) (hh0 : 0 < h) (x : ZMod (3 ^ h)) :
    (3 : ℝ) ^ dpos J (M + 1) * HN J M h a (taoZModThreeProjection h1 x) ≤
      (3 : ℝ) ^ h * jointSlice h a x + eN J M / Real.sqrt h := by
  unfold HN
  have hsucc := dpos_succ J M
  have hL : dpos J M + (h - dpos J M) = h := by omega
  have hL' : dpos J M + (J + M) = dpos J (M + 1) := rfl
  have hn : dpos J M + (h - dpos J M + 0) = h := by omega
  obtain ⟨hΓ, hB, hA⟩ := goodSet_props J M
  have hsq : 0 < Real.sqrt h := Real.sqrt_pos.mpr (by exact_mod_cast hh0)
  have hμ : ∀ s, totLaw 0 s ≤ (1 + (dpos J (M + 2) : ℝ)) / Real.sqrt h := by
    intro s
    refine (totLaw_le_mu 0 h h s (by omega) hh0).trans ?_
    apply div_le_div_of_nonneg_right _ hsq.le
    have : (h : ℝ) ≤ (dpos J (M + 2) : ℝ) := by exact_mod_cast h2
    linarith
  have hμ0 : (0 : ℝ) ≤ (1 + (dpos J (M + 2) : ℝ)) / Real.sqrt h := by positivity
  have hmix := stage_mixing' (r := 0) (by omega : 1 ≤ J + M) (by omega : J + M ≤ h - dpos J M)
    hL hL' h1 (GoodSet J M) hΓ (B0 J) hB (aMin J M) hA a hμ x
  rw [hn] at hmix
  have hjs : gmass h (fun as => as.take (dpos J M) ∈ GoodSet J M ∧ taoTupleWeight as = a) h x ≤
      jointSlice h a x := by
    rw [jointSlice_eq_gmass]
    exact gmass_mono (fun as hh => hh.2) h x
  have h3L : (0 : ℝ) < 3 ^ h := by positivity
  have hsc : (3 : ℝ) ^ h * zmodPowFiberAverageScale (J + M) (h - dpos J M) =
      (3 : ℝ) ^ dpos J (M + 1) := by
    rw [← hL', ← scale_mul (dpos J M) (J + M) (h - dpos J M), hL]
  have hLA : 3 ^ h ≤ 2 ^ aMin J M :=
    (Nat.pow_le_pow_right (by norm_num) h2).trans (three_pow_le_two_pow_aMin J M hM)
  have hcard := card_totals_le_real J M
  have hX : 0 ≤ jointMixingCoefficient / ((J + M : ℕ) : ℝ) ^ 6 := by
    have := jmc_nonneg
    positivity
  have hY : 0 ≤ (pE (J + M) (fun u => ¬ Win J M u)).toReal := ENNReal.toReal_nonneg
  have hE1 := err_norm (B0 := B0 J) hLA hcard (Nat.cast_nonneg _) hμ0 (le_refl _) hX
  have heN : ((B0 J : ℝ) + 1) * (2 * (dpos J M : ℝ) + 1) *
          ((1 + (dpos J (M + 2) : ℝ)) / Real.sqrt h *
            (jointMixingCoefficient / ((J + M : ℕ) : ℝ) ^ 6)) ≤ eN J M / Real.sqrt h := by
    unfold eN
    have hdp : (0 : ℝ) ≤ 2 * (dpos J M : ℝ) + 1 := by positivity
    have hB1 : (0 : ℝ) ≤ ((B0 J : ℝ) + 1) * (2 * (dpos J M : ℝ) + 1) *
        ((1 + (dpos J (M + 2) : ℝ)) / Real.sqrt h) :=
      mul_nonneg (mul_nonneg (B0_add_one_nonneg J) hdp) hμ0
    have : ((B0 J : ℝ) + 1) * (2 * (dpos J M : ℝ) + 1) *
          ((1 + (dpos J (M + 2) : ℝ)) / Real.sqrt h *
            (jointMixingCoefficient / ((J + M : ℕ) : ℝ) ^ 6)) =
        ((B0 J : ℝ) + 1) * (2 * (dpos J M : ℝ) + 1) *
          ((1 + (dpos J (M + 2) : ℝ)) / Real.sqrt h) *
            (jointMixingCoefficient / ((J + M : ℕ) : ℝ) ^ 6) := by ring
    rw [this]
    have e2 : ((B0 J : ℝ) + 1) * (2 * (dpos J M : ℝ) + 1) * (1 + (dpos J (M + 2) : ℝ)) *
        (jointMixingCoefficient / ((J + M : ℕ) : ℝ) ^ 6 +
          (pE (J + M) (fun u => ¬ Win J M u)).toReal) / Real.sqrt h =
        ((B0 J : ℝ) + 1) * (2 * (dpos J M : ℝ) + 1) *
          ((1 + (dpos J (M + 2) : ℝ)) / Real.sqrt h) *
            (jointMixingCoefficient / ((J + M : ℕ) : ℝ) ^ 6 +
              (pE (J + M) (fun u => ¬ Win J M u)).toReal) := by ring
    rw [e2]
    exact mul_le_mul_of_nonneg_left (by linarith) hB1
  have m1 := mul_le_mul_of_nonneg_left hmix h3L.le
  have m2 := mul_le_mul_of_nonneg_left hjs h3L.le
  set g0 := gmass h (fun as => as.take (dpos J M) ∈ GoodSet J M ∧ taoTupleWeight as = a)
    (dpos J (M + 1)) (taoZModThreeProjection h1 x)
  have hcomb : (3 : ℝ) ^ h * (zmodPowFiberAverageScale (J + M) (h - dpos J M) * g0) =
      (3 : ℝ) ^ dpos J (M + 1) * g0 := by
    rw [← mul_assoc, hsc]
  nlinarith [m1, m2, hE1, heN, hcomb]

/-! ### Summability of the stage errors -/

/-- The constant of the error bound. -/
def KJ (J : ℕ) : ℝ := 5 * ((B0 J : ℝ) + 1) * (jointMixingCoefficient + 1440 * 800 ^ 6)

theorem KJ_nonneg (J : ℕ) : 0 ≤ KJ J := by
  unfold KJ
  have h1 := B0_add_one_nonneg J
  have h2 : (0 : ℝ) ≤ jointMixingCoefficient + 1440 * 800 ^ 6 := by
    have := jmc_nonneg
    positivity
  exact mul_nonneg (mul_nonneg (by norm_num) h1) h2

theorem exp_neg_div_le (x : ℝ) (hx : 0 < x) :
    Real.exp (-(x / 800)) ≤ 720 * 800 ^ 6 / x ^ 6 := by
  have hy : 0 ≤ x / 800 := by positivity
  have h1 := Real.pow_div_factorial_le_exp (x / 800) hy 6
  have hf : ((Nat.factorial 6 : ℕ) : ℝ) = 720 := by norm_num [Nat.factorial]
  rw [hf] at h1
  have hpos : 0 < (x / 800) ^ 6 / 720 := by positivity
  calc Real.exp (-(x / 800)) = 1 / Real.exp (x / 800) := by rw [Real.exp_neg, inv_eq_one_div]
    _ ≤ 1 / ((x / 800) ^ 6 / 720) := one_div_le_one_div_of_le hpos h1
    _ = 720 * 800 ^ 6 / x ^ 6 := by
        field_simp

theorem eN_le (J N : ℕ) (hJ : 1 ≤ J) (hN : 44 ≤ N) : eN J N ≤ KJ J / (N : ℝ) ^ 2 := by
  set n : ℝ := ((J + N : ℕ) : ℝ) with hn
  have hn0 : 0 < n := by
    simp only [hn]
    exact_mod_cast (by omega : 0 < J + N)
  have hnN : (N : ℝ) ≤ n := by
    simp only [hn]
    exact_mod_cast (by omega : N ≤ J + N)
  have hN0 : (0 : ℝ) < N := by exact_mod_cast (by omega : 0 < N)
  -- the polynomial factors
  have hd1 : 2 * dpos J N + 1 ≤ (J + N) ^ 2 := by
    have := two_mul_dpos J N
    nlinarith
  have hd2 : 1 + dpos J (N + 2) ≤ 5 * (J + N) ^ 2 := by
    have := two_mul_dpos J (N + 2)
    nlinarith
  have hd1' : 2 * (dpos J N : ℝ) + 1 ≤ n ^ 2 := by
    simp only [hn]
    exact_mod_cast hd1
  have hd2' : 1 + (dpos J (N + 2) : ℝ) ≤ 5 * n ^ 2 := by
    simp only [hn]
    exact_mod_cast hd2
  -- the probabilities
  have hp := pE_not_win_le J N (by omega)
  have hexp := exp_neg_div_le n hn0
  have hη : jointMixingCoefficient / n ^ 6 + (pE (J + N) (fun u => ¬ Win J N u)).toReal ≤
      (jointMixingCoefficient + 1440 * 800 ^ 6) / n ^ 6 := by
    have e : (jointMixingCoefficient + 1440 * 800 ^ 6) / n ^ 6 =
        jointMixingCoefficient / n ^ 6 + 2 * (720 * 800 ^ 6 / n ^ 6) := by ring
    rw [e]
    linarith
  have hJm := jmc_nonneg
  have hB : (0 : ℝ) ≤ (B0 J : ℝ) + 1 := B0_add_one_nonneg J
  have hη0 : 0 ≤ jointMixingCoefficient / n ^ 6 + (pE (J + N) (fun u => ¬ Win J N u)).toReal := by
    have : 0 ≤ (pE (J + N) (fun u => ¬ Win J N u)).toReal := ENNReal.toReal_nonneg
    positivity
  calc eN J N = ((B0 J : ℝ) + 1) * ((2 * (dpos J N : ℝ) + 1) * (1 + (dpos J (N + 2) : ℝ))) *
        (jointMixingCoefficient / n ^ 6 + (pE (J + N) (fun u => ¬ Win J N u)).toReal) := by
        unfold eN
        ring
    _ ≤ ((B0 J : ℝ) + 1) * (n ^ 2 * (5 * n ^ 2)) *
        ((jointMixingCoefficient + 1440 * 800 ^ 6) / n ^ 6) := by
        apply mul_le_mul (mul_le_mul_of_nonneg_left
          (mul_le_mul hd1' hd2' (by positivity) (by positivity)) hB) hη hη0
          (mul_nonneg hB (by positivity))
    _ = KJ J / n ^ 2 := by
        unfold KJ
        field_simp
    _ ≤ KJ J / (N : ℝ) ^ 2 := by
        have hK : 0 ≤ KJ J := KJ_nonneg J
        apply div_le_div_of_nonneg_left hK (by positivity)
        exact pow_le_pow_left₀ hN0.le hnN 2

theorem sum_Ico_inv_sq_le (N0 m : ℕ) (h1 : 1 ≤ N0) :
    ∑ N ∈ Finset.Ico N0 (N0 + m), 1 / (N : ℝ) ^ 2 ≤ 2 / N0 - 2 / ((N0 + m : ℕ) : ℝ) := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [show N0 + (m + 1) = (N0 + m) + 1 by omega, Finset.sum_Ico_succ_top (by omega)]
    have ht : (1 : ℝ) ≤ ((N0 + m : ℕ) : ℝ) := by exact_mod_cast (by omega : 1 ≤ N0 + m)
    set t : ℝ := ((N0 + m : ℕ) : ℝ) with htdef
    have e : (((N0 + m + 1 : ℕ)) : ℝ) = t + 1 := by
      simp only [htdef]
      push_cast
      ring
    rw [e]
    have key : 1 / t ^ 2 + 2 / (t + 1) ≤ 2 / t := by
      rw [div_add_div _ _ (by positivity) (by positivity), div_le_div_iff₀ (by positivity)
        (by positivity)]
      nlinarith
    linarith

theorem sum_eN_le (J N0 M : ℕ) (hJ : 1 ≤ J) (hN0 : 44 ≤ N0) (hM : N0 ≤ M) :
    ∑ N ∈ Finset.Ico N0 M, eN J N ≤ 2 * KJ J / N0 := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le hM
  have hK : 0 ≤ KJ J := KJ_nonneg J
  calc ∑ N ∈ Finset.Ico N0 (N0 + m), eN J N
      ≤ ∑ N ∈ Finset.Ico N0 (N0 + m), KJ J * (1 / (N : ℝ) ^ 2) := by
        apply Finset.sum_le_sum
        intro N hN
        have := (Finset.mem_Ico.mp hN).1
        rw [mul_one_div]
        exact eN_le J N hJ (by omega)
    _ = KJ J * ∑ N ∈ Finset.Ico N0 (N0 + m), 1 / (N : ℝ) ^ 2 := by rw [Finset.mul_sum]
    _ ≤ KJ J * (2 / N0) := by
        apply mul_le_mul_of_nonneg_left _ hK
        have := sum_Ico_inv_sq_le N0 m (by omega)
        have h2 : (0 : ℝ) ≤ 2 / ((N0 + m : ℕ) : ℝ) := by positivity
        linarith
    _ = 2 * KJ J / N0 := by ring

/-! ### The telescoping -/

theorem tele (J N0 h a : ℕ) (hN0 : 44 ≤ N0) (hh0 : 0 < h) :
    ∀ m, dpos J (N0 + 1 + m + 1) ≤ h → ∀ x : ZMod (3 ^ dpos J (N0 + 1 + m + 1)),
      (3 : ℝ) ^ dpos J (N0 + 1) * HN J N0 h a (taoZModThreeProjection (dpos_mono J (by omega)) x) ≤
        (3 : ℝ) ^ dpos J (N0 + 1 + m + 1) * HN J (N0 + 1 + m) h a x +
          (∑ N ∈ Finset.Ico N0 (N0 + 1 + m), eN J N) / Real.sqrt h := by
  intro m
  induction m with
  | zero =>
    intro hh x
    have := stage_step J N0 h a hN0 hh hh0 x
    simpa using this
  | succ m ih =>
    intro hh x
    have hh' : dpos J (N0 + 1 + m + 1) ≤ h := (dpos_mono J (by omega)).trans hh
    have hle : dpos J (N0 + 1 + m + 1) ≤ dpos J (N0 + 1 + m + 1 + 1) := dpos_mono J (by omega)
    have h1 := ih hh' (taoZModThreeProjection hle x)
    have h2 := stage_step J (N0 + 1 + m) h a (by omega) hh hh0 x
    rw [taoZModThreeProjection_comp_apply] at h1
    have hs : ∑ N ∈ Finset.Ico N0 (N0 + 1 + (m + 1)), eN J N =
        ∑ N ∈ Finset.Ico N0 (N0 + 1 + m), eN J N + eN J (N0 + 1 + m) :=
      Finset.sum_Ico_succ_top (by omega : N0 ≤ N0 + 1 + m) _
    rw [hs, add_div]
    show (3 : ℝ) ^ dpos J (N0 + 1) * HN J N0 h a (taoZModThreeProjection (dpos_mono J (by omega)) x)
      ≤ (3 : ℝ) ^ dpos J (N0 + 1 + m + 2) * HN J (N0 + 1 + m + 1) h a x +
        ((∑ N ∈ Finset.Ico N0 (N0 + 1 + m), eN J N) / Real.sqrt h + eN J (N0 + 1 + m) / Real.sqrt h)
    linarith [h1, h2]

end

end Erdos1135.ND.PositiveDensity
