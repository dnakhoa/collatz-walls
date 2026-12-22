import TwistedDecay.JointAdjacent
import CollatzCore.FromAtoms

/-!
# From a lower bound for the joint law to the atom count, and to the linear count

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with the `CollatzCore` files of this lab (compiled here under the development's toolchain).

`SliceLower c d0` is one inequality about the joint law of (Syracuse offset mod `3 ^ d`, total
valuation): for `d ≥ d0`, a total `A` with `(A - 2 d) ^ 2 ≤ d` and a unit `y` modulo `3 ^ d`,

  `jointSlice d A y ≥ c / (3 ^ d * (√d + 1))`.

It is the statement of Theorem 36.6 of the ledger in the language of the development. **It is not
proved here.** What is proved:

* `two_pow_mul_offsetPrefix_reverse`: the development's offset of a reversed word, times `2 ^ total`,
  is the integer offset `Bv` of `CollatzCore/Atoms.lean`;
* `exists_words_of_jointSlice`: `jointSlice d A y` is `2 ^ (-A)` times the number of words of
  length `d` and total `A` with offset `y`;
* `atomCount_of_sliceLower`: `SliceLower c d0 → AtomCount (c / 2) d0`;
* `linearCount_of_sliceLower`: `SliceLower c d0 → LinearCount (c / 176) (22 * 2 ^ d0)`, the statement
  of Theorem 36.7.

So the uniform linear count of predecessors follows, in one project, from the single inequality
`SliceLower`. Nothing here proves that inequality, and nothing here proves the Collatz conjecture.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao Collatz Collatz.Atoms

noncomputable section

/-- The lower bound for the joint law at a fixed total near `2 d` (the statement of Theorem 36.6
of the ledger, in the language of the development). Not proved here. -/
def SliceLower (c : ℝ) (d0 : ℕ) : Prop :=
  ∀ d A : ℕ, d0 ≤ d → ((A : ℤ) - 2 * (d : ℤ)) ^ 2 ≤ (d : ℤ) →
    ∀ y : ZMod (3 ^ d), IsUnit y →
      c / ((3 : ℝ) ^ d * (Real.sqrt d + 1)) ≤ jointSlice d A y

theorem isUnit_two_pow_zmod (N k : ℕ) : IsUnit ((2 : ZMod (3 ^ N)) ^ k) := by
  have h : IsUnit (2 : ZMod (3 ^ N)) := by
    simpa using
      (ZMod.unitOfCoprime 2 (Nat.Coprime.pow_right N (by decide : Nat.Coprime 2 3))).isUnit
  exact h.pow k

/-- The total of a word, as a sum of natural numbers. -/
theorem taoTupleWeight_eq_sum_map_val (as : List ℕ+) :
    taoTupleWeight as = (as.map PNat.val).sum := by
  induction as with
  | nil => simp
  | cons a l ih =>
    rw [taoTupleWeight_cons, ih]
    rfl

/-- The offset of the development, for the reversed word and times `2 ^ total`, is the integer
offset `Bv` (in every modulus `3 ^ N`). -/
theorem two_pow_mul_offsetPrefix_reverse (N : ℕ) (as : List ℕ+) :
    (2 : ZMod (3 ^ N)) ^ taoTupleWeight as * taoSection7OffsetPrefix N as.length as.reverse =
      ((Bv (as.map PNat.val) : ℕ) : ZMod (3 ^ N)) := by
  induction as with
  | nil => simp [taoSection7OffsetPrefix, Bv]
  | cons a l ih =>
    have hlen : (a :: l).length = l.length + 1 := rfl
    rw [hlen]
    unfold taoSection7OffsetPrefix at ih ⊢
    rw [Finset.sum_range_succ]
    have h1 : ∀ i ∈ Finset.range l.length,
        taoSection7OffsetSummand N (a :: l).reverse i = taoSection7OffsetSummand N l.reverse i := by
      intro i hi
      have hi' : i + 1 ≤ l.reverse.length := by
        rw [List.length_reverse]
        exact Finset.mem_range.mp hi
      unfold taoSection7OffsetSummand
      rw [List.reverse_cons, List.take_append_of_le_length hi']
    rw [Finset.sum_congr rfl h1]
    have h2 : taoSection7OffsetSummand N (a :: l).reverse l.length =
        (3 : ZMod (3 ^ N)) ^ l.length * ((2 : ZMod (3 ^ N)) ^ taoTupleWeight (a :: l))⁻¹ := by
      unfold taoSection7OffsetSummand
      have htake : (a :: l).reverse.take (l.length + 1) = (a :: l).reverse := by
        apply List.take_of_length_le
        simp
      rw [htake, taoTupleWeight_reverse]
    rw [h2]
    have hu := ZMod.mul_inv_of_unit _ (isUnit_two_pow_zmod N (taoTupleWeight (a :: l)))
    have hpow : (2 : ZMod (3 ^ N)) ^ taoTupleWeight (a :: l) =
        (2 : ZMod (3 ^ N)) ^ (a : ℕ) * (2 : ZMod (3 ^ N)) ^ taoTupleWeight l := by
      rw [taoTupleWeight_cons, pow_add]
    calc (2 : ZMod (3 ^ N)) ^ taoTupleWeight (a :: l) *
          (∑ i ∈ Finset.range l.length, taoSection7OffsetSummand N l.reverse i +
            (3 : ZMod (3 ^ N)) ^ l.length * ((2 : ZMod (3 ^ N)) ^ taoTupleWeight (a :: l))⁻¹)
        = (2 : ZMod (3 ^ N)) ^ taoTupleWeight (a :: l) *
            (∑ i ∈ Finset.range l.length, taoSection7OffsetSummand N l.reverse i) +
          (3 : ZMod (3 ^ N)) ^ l.length *
            ((2 : ZMod (3 ^ N)) ^ taoTupleWeight (a :: l) *
              ((2 : ZMod (3 ^ N)) ^ taoTupleWeight (a :: l))⁻¹) := by ring
      _ = (2 : ZMod (3 ^ N)) ^ (a : ℕ) *
            ((2 : ZMod (3 ^ N)) ^ taoTupleWeight l *
              ∑ i ∈ Finset.range l.length, taoSection7OffsetSummand N l.reverse i) +
          (3 : ZMod (3 ^ N)) ^ l.length := by rw [hu, mul_one, hpow, mul_assoc]
      _ = ((Bv ((a :: l).map PNat.val) : ℕ) : ZMod (3 ^ N)) := by
          rw [ih]
          simp [Bv]

/-- The joint law at total `A` and offset `y` is `2 ^ (-A)` times the number of words of length
`d` and total `A` whose offset is `y`. -/
theorem exists_words_of_jointSlice (d A : ℕ) (y : ZMod (3 ^ d)) :
    ∃ W0 : Finset (List ℕ+),
      (∀ as ∈ W0, as.length = d ∧ taoTupleWeight as = A ∧ taoSection7OffsetZMod d as = y) ∧
      jointSlice d A y = (W0.card : ℝ) * (1 / 2 : ℝ) ^ A := by
  classical
  obtain ⟨g, hg⟩ : ∃ g : List ℕ+ → ℝ, ∀ as, g as =
      if as.length = d ∧ taoTupleWeight as = A ∧ taoSection7OffsetZMod d as = y
        then (1 / 2 : ℝ) ^ A else 0 := ⟨_, fun _ => rfl⟩
  have hpos : (0 : ℝ) < (1 / 2 : ℝ) ^ A := by positivity
  -- pointwise, `g` is the term of the sum that defines the slice
  have hterm : ∀ as : List ℕ+, taoTupleWeight as = A ∧ taoSection7OffsetZMod d as = y →
      ((geom2PNatListPMF d) as).toReal = g as := by
    intro as hc
    by_cases hl : as.length = d
    · have hm := geom2PNatListPMF_apply_length_toReal_eq_weight as
      rw [hl, hc.1] at hm
      rw [hm, hg, if_pos ⟨hl, hc⟩]
    · rw [geom2PNatListPMF_apply_eq_zero_of_length_ne d as hl, hg,
        if_neg (fun h => hl h.1)]
      simp
  have hzero : ∀ as : List ℕ+, ¬ (taoTupleWeight as = A ∧ taoSection7OffsetZMod d as = y) →
      g as = 0 := by
    intro as hc
    rw [hg, if_neg (fun h => hc h.2)]
  have hslice : jointSlice d A y = ∑' as, g as := by
    rw [jointSlice_eq_gated, taoGatedSubmass_eq_tsum]
    refine tsum_congr (fun as => ?_)
    by_cases hc : taoTupleWeight as = A ∧ taoSection7OffsetZMod d as = y
    · rw [if_pos hc, hterm as hc]
    · rw [if_neg hc, hzero as hc]
  have hsum : Summable g := by
    refine Summable.of_nonneg_of_le (fun as => ?_) (fun as => ?_)
      (ENNReal.summable_toReal (PMF.tsum_coe_ne_top (geom2PNatListPMF d)))
    · rw [hg]
      split_ifs
      · exact hpos.le
      · exact le_refl _
    · by_cases hc : taoTupleWeight as = A ∧ taoSection7OffsetZMod d as = y
      · rw [hterm as hc]
      · rw [hzero as hc]
        exact ENNReal.toReal_nonneg
  have hfin : {as : List ℕ+ |
      as.length = d ∧ taoTupleWeight as = A ∧ taoSection7OffsetZMod d as = y}.Finite := by
    have hev := hsum.tendsto_cofinite_zero.eventually (gt_mem_nhds hpos)
    rw [Filter.eventually_cofinite] at hev
    refine hev.subset ?_
    intro as has
    simp only [Set.mem_setOf_eq, not_lt]
    rw [hg, if_pos (show as.length = d ∧ taoTupleWeight as = A ∧ taoSection7OffsetZMod d as = y from has)]
  have h0 : ∀ as ∉ hfin.toFinset, g as = 0 := by
    intro as has
    rw [hg, if_neg (fun h : as.length = d ∧ taoTupleWeight as = A ∧ taoSection7OffsetZMod d as = y =>
      has (hfin.mem_toFinset.mpr h))]
  have h1 : ∀ as ∈ hfin.toFinset, g as = (1 / 2 : ℝ) ^ A := by
    intro as has
    rw [hg, if_pos (show as.length = d ∧ taoTupleWeight as = A ∧ taoSection7OffsetZMod d as = y from
      hfin.mem_toFinset.mp has)]
  refine ⟨hfin.toFinset, fun as has => hfin.mem_toFinset.mp has, ?_⟩
  rw [hslice, tsum_eq_sum h0, Finset.sum_congr rfl h1, Finset.sum_const, nsmul_eq_mul]

/-- The lower bound for the joint law gives the atom count of `CollatzCore/FromAtoms.lean`. -/
theorem atomCount_of_sliceLower {c : ℚ} {d0 : ℕ} (h : SliceLower (c : ℝ) d0) :
    AtomCount (c / 2) d0 := by
  intro d A a hd hA _ha2 ha3
  classical
  have hunit : IsUnit ((a : ℕ) : ZMod (3 ^ d)) := by
    have hcop : Nat.Coprime a (3 ^ d) :=
      Nat.Coprime.pow_right d ((Nat.Prime.coprime_iff_not_dvd Nat.prime_three).mpr ha3).symm
    simpa using (ZMod.unitOfCoprime a hcop).isUnit
  obtain ⟨W0, hW0, hcard⟩ := exists_words_of_jointSlice d A ((a : ℕ) : ZMod (3 ^ d))
  have hlow := h d A hd hA _ hunit
  obtain ⟨φ, hφdef⟩ : ∃ φ : List ℕ+ → List ℕ, ∀ as, φ as = as.reverse.map PNat.val :=
    ⟨_, fun _ => rfl⟩
  have hφ : Function.Injective φ := by
    intro x y hxy
    rw [hφdef, hφdef] at hxy
    exact List.reverse_injective (List.map_injective_iff.mpr PNat.coe_injective hxy)
  refine ⟨W0.image φ, ?_, ?_⟩
  · intro vs hvs
    obtain ⟨as, has, rfl⟩ := Finset.mem_image.mp hvs
    obtain ⟨hlen, hw, hoff⟩ := hW0 as has
    have hwr : taoTupleWeight as.reverse = A := by rw [taoTupleWeight_reverse, hw]
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [hφdef, List.length_map, List.length_reverse, hlen]
    · rw [hφdef, ← taoTupleWeight_eq_sum_map_val]
      exact hwr
    · intro v hv
      rw [hφdef] at hv
      obtain ⟨u, _, rfl⟩ := List.mem_map.mp hv
      exact Nat.succ_le_of_lt u.pos
    · have key := two_pow_mul_offsetPrefix_reverse d as.reverse
      rw [List.reverse_reverse, List.length_reverse, hlen, hwr,
        ← taoSection7OffsetZMod_eq_offsetPrefix, hoff, ← hφdef] at key
      have hz : ((2 ^ A * (a : ℤ) - (Bv (φ as) : ℤ) : ℤ) : ZMod (3 ^ d)) = 0 := by
        push_cast
        rw [key]
        exact sub_self _
      have hdvd := (ZMod.intCast_zmod_eq_zero_iff_dvd _ _).mp hz
      exact_mod_cast hdvd
  · rw [Finset.card_image_of_injective _ hφ]
    rw [hcard] at hlow
    have h3 : (0 : ℝ) < (3 : ℝ) ^ d := by positivity
    have hsq : (0 : ℝ) ≤ Real.sqrt d := Real.sqrt_nonneg _
    have hden : (0 : ℝ) < (3 : ℝ) ^ d * (Real.sqrt d + 1) := by positivity
    have hs : Real.sqrt d ≤ (Nat.sqrt d : ℝ) + 1 := Real.real_sqrt_le_nat_sqrt_succ
    have hK : (0 : ℝ) ≤ (W0.card : ℝ) := Nat.cast_nonneg _
    have hns : (0 : ℝ) ≤ (Nat.sqrt d : ℝ) := Nat.cast_nonneg _
    have h2 : (c : ℝ) ≤ (W0.card : ℝ) * (1 / 2 : ℝ) ^ A * ((3 : ℝ) ^ d * (Real.sqrt d + 1)) :=
      (div_le_iff₀ hden).mp hlow
    have h2A : (1 / 2 : ℝ) ^ A * (2 : ℝ) ^ A = 1 := by
      rw [← mul_pow]
      norm_num
    have h4 : (c : ℝ) * (2 : ℝ) ^ A ≤ (W0.card : ℝ) * ((3 : ℝ) ^ d * (Real.sqrt d + 1)) := by
      calc (c : ℝ) * (2 : ℝ) ^ A
          ≤ (W0.card : ℝ) * (1 / 2 : ℝ) ^ A * ((3 : ℝ) ^ d * (Real.sqrt d + 1)) * (2 : ℝ) ^ A :=
            mul_le_mul_of_nonneg_right h2 (by positivity)
        _ = (W0.card : ℝ) * ((3 : ℝ) ^ d * (Real.sqrt d + 1)) *
              ((1 / 2 : ℝ) ^ A * (2 : ℝ) ^ A) := by ring
        _ = (W0.card : ℝ) * ((3 : ℝ) ^ d * (Real.sqrt d + 1)) := by rw [h2A, mul_one]
    have h5 : (W0.card : ℝ) * ((3 : ℝ) ^ d * (Real.sqrt d + 1)) ≤
        (W0.card : ℝ) * ((3 : ℝ) ^ d * (2 * ((Nat.sqrt d : ℝ) + 1))) := by
      apply mul_le_mul_of_nonneg_left _ hK
      apply mul_le_mul_of_nonneg_left _ h3.le
      linarith
    have hR : ((c / 2 * (2 : ℚ) ^ A : ℚ) : ℝ) ≤
        (((W0.card : ℚ) * (3 : ℚ) ^ d * ((Nat.sqrt d : ℚ) + 1) : ℚ) : ℝ) := by
      push_cast
      have h6 := le_trans h4 h5
      linarith
    exact_mod_cast hR

/-- The statement of Theorem 36.7 from the single inequality `SliceLower`. -/
theorem linearCount_of_sliceLower {c : ℚ} (hc : 0 < c) {d0 : ℕ}
    (h : SliceLower (c : ℝ) d0) : LinearCount (c / 2 / 88) (22 * 2 ^ d0) :=
  linearCount_of_atomCount (by positivity) (atomCount_of_sliceLower h)

end

end Erdos1135.ND.PositiveDensity
