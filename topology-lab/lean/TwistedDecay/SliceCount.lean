import TwistedDecay.SliceCore

/-!
# The joint counting lemma (ledger Lemma 36.4)

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with the lab's `TwistedDecay` and `CollatzCore` files.

Stage (ii). Let `Γ` be a finite set of heads of length `d`, with integer offsets
`Bw w ≤ B0 * 2 ^ (total w)` and totals at least `Amin`. For every non-negative `Φ` on
`ZMod (3 ^ q) × ℕ` and every residue `x` modulo `3 ^ (d + q)`,

  `∑_{w ∈ Γ} 2 ^ (- total w) ∑_z [hit w z = x] Φ z (total w)
      ≤ (B0 / 3 ^ (d + q) + 2 ^ (- Amin)) ∑_{A ∈ totals Γ} ∑_z Φ z A`.

At one total the heads hitting `x` from one `z` have pairwise different integer offsets
(`Bv_injective`), all in one class modulo `3 ^ (d + q)` and in `[0, B0 * 2 ^ A]`
(`card_class_le`).
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao Collatz Collatz.Atoms
open Classical

noncomputable section

/-- The integer offset `B(w)` of a head (ledger Section 35, item 2), through `Bv` of
`CollatzCore/Atoms.lean`, which reads the word in orbit order. -/
def Bw (w : List ℕ+) : ℕ := Bv (w.reverse.map PNat.val)

theorem two_pow_mul_offsetPrefix_eq_Bw (L : ℕ) (w : List ℕ+) :
    (2 : ZMod (3 ^ L)) ^ taoTupleWeight w * taoSection7OffsetPrefix L w.length w =
      ((Bw w : ℕ) : ZMod (3 ^ L)) := by
  have h := two_pow_mul_offsetPrefix_reverse L w.reverse
  rw [List.reverse_reverse, List.length_reverse, taoTupleWeight_reverse] at h
  exact h

theorem sum_map_val_reverse (w : List ℕ+) :
    (w.reverse.map PNat.val).sum = taoTupleWeight w := by
  rw [← taoTupleWeight_eq_sum_map_val, taoTupleWeight_reverse]

theorem Bw_injective {w1 w2 : List ℕ+} (hl : w1.length = w2.length)
    (hs : taoTupleWeight w1 = taoTupleWeight w2) (hB : Bw w1 = Bw w2) : w1 = w2 := by
  have hpos : ∀ w : List ℕ+, ∀ a ∈ w.reverse.map PNat.val, 1 ≤ a := by
    intro w a ha
    obtain ⟨u, _, rfl⟩ := List.mem_map.mp ha
    exact Nat.succ_le_of_lt u.pos
  have h := Bv_injective _ _ (hpos w1) (hpos w2) (by simp [hl])
    (by rw [sum_map_val_reverse, sum_map_val_reverse, hs]) hB
  exact List.reverse_injective (List.map_injective_iff.mpr PNat.coe_injective h)

/-- A head hitting `x` from `z` has its integer offset in one class modulo `3 ^ L`. -/
theorem Bw_emod_of_hit {d q L : ℕ} (w : List ℕ+) (hw : w.length = d) (z : ZMod (3 ^ q))
    (x : ZMod (3 ^ L)) (h : hit L d w z = x) :
    (Bw w : ℤ) % ((3 ^ L : ℕ) : ℤ) =
      (((2 ^ taoTupleWeight w * x.val : ℕ) : ℤ) - ((3 ^ d * z.val : ℕ) : ℤ)) %
        ((3 ^ L : ℕ) : ℤ) := by
  have hu := two_pow_mul_inv L (taoTupleWeight w)
  have h2 : ((Bw w : ℕ) : ZMod (3 ^ L)) + (3 : ZMod (3 ^ L)) ^ d * ((z.val : ℕ) : ZMod (3 ^ L)) =
      (2 : ZMod (3 ^ L)) ^ taoTupleWeight w * x := by
    rw [← h, ← two_pow_mul_offsetPrefix_eq_Bw, hw]
    unfold hit
    rw [mul_add]
    congr 1
    calc (3 : ZMod (3 ^ L)) ^ d * ((z.val : ℕ) : ZMod (3 ^ L))
        = (3 : ZMod (3 ^ L)) ^ d * ((2 : ZMod (3 ^ L)) ^ taoTupleWeight w *
            ((2 : ZMod (3 ^ L)) ^ taoTupleWeight w)⁻¹) * ((z.val : ℕ) : ZMod (3 ^ L)) := by
          rw [hu, mul_one]
      _ = (2 : ZMod (3 ^ L)) ^ taoTupleWeight w * ((3 : ZMod (3 ^ L)) ^ d *
            ((2 : ZMod (3 ^ L)) ^ taoTupleWeight w)⁻¹ * ((z.val : ℕ) : ZMod (3 ^ L))) := by ring
  have h3 : (((Bw w : ℕ) : ℤ) : ZMod (3 ^ L)) =
      ((((2 ^ taoTupleWeight w * x.val : ℕ) : ℤ) - ((3 ^ d * z.val : ℕ) : ℤ) : ℤ) :
        ZMod (3 ^ L)) := by
    push_cast
    rw [ZMod.natCast_zmod_val, ← h2]
    ring
  exact (ZMod.intCast_eq_intCast_iff _ _ _).mp h3

/-- **The counting step.** At one total `A`, at most `B0 * 2 ^ A / 3 ^ L + 1` heads hit `x` from
one `z`. -/
theorem card_hit_le {d q L : ℕ} (Γ : Finset (List ℕ+)) (hΓ : ∀ w ∈ Γ, w.length = d)
    (B0 : ℕ) (hB : ∀ w ∈ Γ, Bw w ≤ B0 * 2 ^ taoTupleWeight w) (A : ℕ) (x : ZMod (3 ^ L))
    (z : ZMod (3 ^ q)) :
    ((((Γ.filter (fun w => taoTupleWeight w = A)).filter (fun w => hit L d w z = x)).card : ℕ) :
      ℝ) ≤ (B0 : ℝ) * 2 ^ A / 3 ^ L + 1 := by
  set S := (Γ.filter (fun w => taoTupleWeight w = A)).filter (fun w => hit L d w z = x)
  have hmem : ∀ w ∈ S, w ∈ Γ ∧ taoTupleWeight w = A ∧ hit L d w z = x := by
    intro w hw
    simp only [S, Finset.mem_filter] at hw
    exact ⟨hw.1.1, hw.1.2, hw.2⟩
  have hinj : Set.InjOn (fun w => (Bw w : ℤ)) (S : Set (List ℕ+)) := by
    intro w1 h1 w2 h2 heq
    obtain ⟨g1, a1, _⟩ := hmem w1 h1
    obtain ⟨g2, a2, _⟩ := hmem w2 h2
    apply Bw_injective (by rw [hΓ w1 g1, hΓ w2 g2]) (by rw [a1, a2])
    exact_mod_cast (show (Bw w1 : ℤ) = Bw w2 from heq)
  have hcs := card_class_le (S.image (fun w => (Bw w : ℤ))) (3 ^ L) (by positivity) 0
    (B0 * 2 ^ A) ((((2 ^ A * x.val : ℕ) : ℤ) - ((3 ^ d * z.val : ℕ) : ℤ)) % ((3 ^ L : ℕ) : ℤ))
    (by
      intro b hb
      obtain ⟨w, hw, rfl⟩ := Finset.mem_image.mp hb
      obtain ⟨g, a, hh⟩ := hmem w hw
      refine ⟨by positivity, ?_, ?_⟩
      · have := hB w g
        rw [a] at this
        simp only [zero_add]
        exact_mod_cast this
      · have := Bw_emod_of_hit w (hΓ w g) z x hh
        rw [a] at this
        exact this)
  rw [Finset.card_image_of_injOn hinj] at hcs
  calc (S.card : ℝ) ≤ (((B0 * 2 ^ A) / 3 ^ L : ℕ) : ℝ) + 1 := by exact_mod_cast hcs
    _ ≤ ((B0 * 2 ^ A : ℕ) : ℝ) / ((3 ^ L : ℕ) : ℝ) + 1 := by
        gcongr
        exact Nat.cast_div_le
    _ = (B0 : ℝ) * 2 ^ A / 3 ^ L + 1 := by push_cast; ring

/-- **Lemma 36.4 (joint counting), pointwise form.** -/
theorem count_bound {d q L : ℕ} (Γ : Finset (List ℕ+))
    (hΓ : ∀ w ∈ Γ, w.length = d) (B0 : ℕ) (hB : ∀ w ∈ Γ, Bw w ≤ B0 * 2 ^ taoTupleWeight w)
    (Amin : ℕ) (hA : ∀ w ∈ Γ, Amin ≤ taoTupleWeight w) (x : ZMod (3 ^ L))
    (Φ : ZMod (3 ^ q) → ℕ → ℝ) (hΦ : ∀ z A, 0 ≤ Φ z A) :
    ∑ w ∈ Γ, (1 / 2 : ℝ) ^ taoTupleWeight w *
        ∑ z : ZMod (3 ^ q), (if hit L d w z = x then Φ z (taoTupleWeight w) else 0) ≤
      ((B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ Amin) *
        ∑ A ∈ Γ.image taoTupleWeight, ∑ z : ZMod (3 ^ q), Φ z A := by
  rw [← Finset.sum_fiberwise_of_maps_to (g := taoTupleWeight) (t := Γ.image taoTupleWeight)
    (fun w hw => Finset.mem_image_of_mem _ hw), Finset.mul_sum]
  apply Finset.sum_le_sum
  intro A hAT
  have hAmin : Amin ≤ A := by
    obtain ⟨w, hw, rfl⟩ := Finset.mem_image.mp hAT
    exact hA w hw
  set ΓA := Γ.filter (fun w => taoTupleWeight w = A)
  have e1 : ∑ w ∈ ΓA, (1 / 2 : ℝ) ^ taoTupleWeight w *
        ∑ z : ZMod (3 ^ q), (if hit L d w z = x then Φ z (taoTupleWeight w) else 0) =
      ∑ z : ZMod (3 ^ q), Φ z A * (1 / 2 : ℝ) ^ A *
        (((ΓA.filter (fun w => hit L d w z = x)).card : ℕ) : ℝ) := by
    have e0 : ∀ w ∈ ΓA, (1 / 2 : ℝ) ^ taoTupleWeight w *
        ∑ z : ZMod (3 ^ q), (if hit L d w z = x then Φ z (taoTupleWeight w) else 0) =
        ∑ z : ZMod (3 ^ q), (if hit L d w z = x then Φ z A * (1 / 2 : ℝ) ^ A else 0) := by
      intro w hw
      have hwA : taoTupleWeight w = A := (Finset.mem_filter.mp hw).2
      rw [hwA, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro z _
      split_ifs <;> ring
    rw [Finset.sum_congr rfl e0, Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro z _
    rw [Finset.card_filter, Nat.cast_sum, Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro w _
    split_ifs <;> simp
  rw [e1]
  have hfac : ((B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ Amin) * ∑ z : ZMod (3 ^ q), Φ z A =
      ∑ z : ZMod (3 ^ q), Φ z A * ((B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ Amin) := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro z _
    ring
  rw [hfac]
  apply Finset.sum_le_sum
  intro z _
  rw [mul_assoc]
  apply mul_le_mul_of_nonneg_left _ (hΦ z A)
  have hc := card_hit_le Γ hΓ B0 hB A x z
  have h2 : (0 : ℝ) < 2 ^ A := by positivity
  have h3 : (0 : ℝ) < 3 ^ L := by positivity
  calc (1 / 2 : ℝ) ^ A * (((ΓA.filter (fun w => hit L d w z = x)).card : ℕ) : ℝ)
      ≤ (1 / 2 : ℝ) ^ A * ((B0 : ℝ) * 2 ^ A / 3 ^ L + 1) :=
        mul_le_mul_of_nonneg_left hc (by positivity)
    _ = (B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ A := by
        rw [mul_add, mul_one, ← mul_div_assoc, mul_comm ((1 / 2 : ℝ) ^ A), mul_assoc,
          ← mul_pow]
        norm_num
    _ ≤ (B0 : ℝ) / 3 ^ L + (1 / 2 : ℝ) ^ Amin := by
        exact add_le_add (le_refl _) (pow_le_pow_of_le_one (by norm_num : (0 : ℝ) ≤ 1 / 2) (by norm_num : (1 / 2 : ℝ) ≤ 1) hAmin)

end

end Erdos1135.ND.PositiveDensity
