import TwistedDecay.SliceMain
import TwistedDecay.TwoGenerates

/-!
# `SliceLower` and the linear count

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with the lab's `TwistedDecay` and `CollatzCore` files.

Stage (vi). `main_lower` (in `SliceMain`) bounds the joint law from below on the residues above
one class `y0` modulo `3 ^ Q`. One more letter reaches every unit residue: the offset of `v :: w`
is `2⁻ᵛ (1 + 3 · offset w)`, and `2` generates the units modulo `3 ^ (1 + Q)`
(`Collatz.TwoGen.exists_inv_two_pow_eq`), so a letter `v ≤ 2 · 3 ^ Q` carries `y0` to the class
of any unit. This costs a factor `2 ^ (2 · 3 ^ Q)` in the constant.

* `sliceLower_exists : ∃ c : ℚ, 0 < c ∧ ∃ d0 : ℕ, SliceLower (c : ℝ) d0`;
* `linearCount_exists : ∃ (c : ℚ) (C : ℕ), 0 < c ∧ Collatz.LinearCount c C`, through
  `linearCount_of_sliceLower` (`AtomsBridge`).
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao Collatz Collatz.Atoms
open Classical

noncomputable section

theorem wt_single (v : ℕ+) : taoTupleWeight [v] = (v : ℕ) := by simp

theorem offsetPrefix_one (L : ℕ) (v : ℕ+) :
    taoSection7OffsetPrefix L 1 [v] = ((2 : ZMod (3 ^ L)) ^ (v : ℕ))⁻¹ := by
  unfold taoSection7OffsetPrefix taoSection7OffsetSummand
  simp

theorem hit_one (L : ℕ) (v : ℕ+) {q : ℕ} (z : ZMod (3 ^ q)) :
    hit L 1 [v] z = ((2 : ZMod (3 ^ L)) ^ (v : ℕ))⁻¹ * (1 + 3 * ((z.val : ℕ) : ZMod (3 ^ L))) := by
  unfold hit
  rw [offsetPrefix_one, wt_single]
  ring

theorem isUnit_one_add_three (n : ℕ) (t : ZMod (3 ^ n)) : IsUnit (1 + 3 * t) := by
  apply IsNilpotent.isUnit_one_add
  refine ⟨n, ?_⟩
  rw [mul_pow]
  have h : (3 : ZMod (3 ^ n)) ^ n = 0 := by
    have := ZMod.natCast_self (3 ^ n)
    push_cast at this
    exact this
  rw [h, zero_mul]

/-- **The one-letter step.** -/
theorem one_letter (n A : ℕ) (v : ℕ+) (hvA : (v : ℕ) ≤ A) (Q : ℕ) (hQn : Q ≤ n)
    (y0 : ZMod (3 ^ Q)) (y : ZMod (3 ^ (n + 1))) (hle : 1 + Q ≤ n + 1)
    (hy : hit (1 + Q) 1 [v] y0 = taoZModThreeProjection hle y) :
    ∃ z : ZMod (3 ^ n), taoZModThreeProjection hQn z = y0 ∧
      (1 / 2 : ℝ) ^ (v : ℕ) * jointSlice n (A - v) z ≤ jointSlice (n + 1) A y := by
  obtain ⟨z, hz, hzp⟩ := exists_hit (d := 1) (k := Q) (q := n) (L := n + 1) (L' := 1 + Q)
    (by omega) rfl hQn hle [v] y y0 hy
  refine ⟨z, hzp, ?_⟩
  have hΓ : ∀ w ∈ ({[v]} : Finset (List ℕ+)), w.length = 1 := by
    intro w hw
    rw [Finset.mem_singleton] at hw
    subst hw
    rfl
  have ht := gmass_head_tail (d := 1) (m := n) (q := n) (L := n + 1) (by omega) {[v]} hΓ
    (fun _ => True) A y
  rw [Finset.sum_singleton, wt_single, Nat.add_comm 1 n] at ht
  have hterm : gmass n (fun u => True ∧ (v : ℕ) + taoTupleWeight u = A) n z ≤
      ∑ z' : ZMod (3 ^ n), (if hit (n + 1) 1 [v] z' = y then
        gmass n (fun u => True ∧ (v : ℕ) + taoTupleWeight u = A) n z' else 0) := by
    calc gmass n (fun u => True ∧ (v : ℕ) + taoTupleWeight u = A) n z
        = (if hit (n + 1) 1 [v] z = y then
            gmass n (fun u => True ∧ (v : ℕ) + taoTupleWeight u = A) n z else 0) :=
          (if_pos hz).symm
      _ ≤ _ := by
          apply Finset.single_le_sum (f := fun z' : ZMod (3 ^ n) =>
            if hit (n + 1) 1 [v] z' = y then
              gmass n (fun u => True ∧ (v : ℕ) + taoTupleWeight u = A) n z' else 0)
            _ (Finset.mem_univ z)
          intro z' _
          dsimp only
          split_ifs
          · exact gmass_nonneg _ _ _ _
          · exact le_refl 0
  have hjs : jointSlice n (A - v) z =
      gmass n (fun u => True ∧ (v : ℕ) + taoTupleWeight u = A) n z := by
    rw [jointSlice_eq_gmass]
    apply gmass_congr
    intro u _
    constructor
    · intro h
      exact ⟨trivial, by omega⟩
    · intro h
      have := h.2
      omega
  have hmono : gmass (n + 1)
      (fun as => as.take 1 ∈ ({[v]} : Finset (List ℕ+)) ∧ True ∧ taoTupleWeight as = A) (n + 1) y ≤
      jointSlice (n + 1) A y := by
    rw [jointSlice_eq_gmass]
    exact gmass_mono (fun as h => h.2.2) _ _
  have hpow : (0 : ℝ) ≤ (1 / 2 : ℝ) ^ (v : ℕ) := by positivity
  rw [hjs]
  calc (1 / 2 : ℝ) ^ (v : ℕ) * gmass n (fun u => True ∧ (v : ℕ) + taoTupleWeight u = A) n z
      ≤ (1 / 2 : ℝ) ^ (v : ℕ) * ∑ z' : ZMod (3 ^ n), (if hit (n + 1) 1 [v] z' = y then
          gmass n (fun u => True ∧ (v : ℕ) + taoTupleWeight u = A) n z' else 0) :=
        mul_le_mul_of_nonneg_left hterm hpow
    _ = gmass (n + 1)
      (fun as => as.take 1 ∈ ({[v]} : Finset (List ℕ+)) ∧ True ∧ taoTupleWeight as = A) (n + 1) y :=
        ht.symm
    _ ≤ jointSlice (n + 1) A y := hmono

/-- **`SliceLower` holds for some positive rational constant.** -/
theorem sliceLower_exists : ∃ c : ℚ, 0 < c ∧ ∃ d0 : ℕ, SliceLower (c : ℝ) d0 := by
  obtain ⟨Q, y0, c1, hc1, hmain⟩ := main_lower
  obtain ⟨h0, hh0⟩ := hmain (2 * 3 ^ Q)
  have hcr : (0 : ℝ) < 3 * c1 / 2 ^ (2 * 3 ^ Q) := by positivity
  obtain ⟨c, hc0, hcl⟩ := exists_rat_btwn hcr
  refine ⟨c, by exact_mod_cast hc0, h0 + Q + 2 * 3 ^ Q + 2, ?_⟩
  intro d A hd hA y hy
  obtain ⟨n, rfl⟩ : ∃ n, d = n + 1 := ⟨d - 1, by omega⟩
  have hQn : Q ≤ n := by omega
  have hle : 1 + Q ≤ n + 1 := by omega
  -- the letter
  have hu1 : IsUnit (1 + 3 * ((y0.val : ℕ) : ZMod (3 ^ (1 + Q)))) := isUnit_one_add_three _ _
  have hinv : IsUnit (1 + 3 * ((y0.val : ℕ) : ZMod (3 ^ (1 + Q))))⁻¹ :=
    ⟨⟨_, _, ZMod.inv_mul_of_unit _ hu1, ZMod.mul_inv_of_unit _ hu1⟩, rfl⟩
  have hyu : IsUnit (taoZModThreeProjection hle y) := hy.map (taoZModThreeProjection hle)
  obtain ⟨j, hj1, hj2, hj⟩ := Collatz.TwoGen.exists_inv_two_pow_eq (k := 1 + Q) (by omega)
    (taoZModThreeProjection hle y * (1 + 3 * ((y0.val : ℕ) : ZMod (3 ^ (1 + Q))))⁻¹)
    (hyu.mul hinv)
  rw [show 1 + Q - 1 = Q by omega] at hj2
  have hhit : hit (1 + Q) 1 [(⟨j, hj1⟩ : ℕ+)] y0 = taoZModThreeProjection hle y := by
    rw [hit_one]
    show ((2 : ZMod (3 ^ (1 + Q))) ^ j)⁻¹ * _ = _
    rw [hj, mul_assoc, ZMod.inv_mul_of_unit _ hu1, mul_one]
  -- the total is at least `d`
  have hAd : n + 1 ≤ A := by
    have hA' : ((A : ℤ) - 2 * ((n : ℤ) + 1)) ^ 2 ≤ ((n : ℤ) + 1) ^ 2 := by
      push_cast at hA
      have : (n : ℤ) + 1 ≤ ((n : ℤ) + 1) ^ 2 := by nlinarith
      linarith
    have := (abs_le_of_sq_le_sq' hA' (by positivity)).1
    have h2 : ((n + 1 : ℕ) : ℤ) ≤ (A : ℤ) := by push_cast; linarith
    exact_mod_cast h2
  have hvA : ((⟨j, hj1⟩ : ℕ+) : ℕ) ≤ A := by
    show j ≤ A
    omega
  obtain ⟨z, hz, hstep⟩ := one_letter n A ⟨j, hj1⟩ hvA Q hQn y0 y hle hhit
  change (1 / 2 : ℝ) ^ j * jointSlice n (A - j) z ≤ jointSlice (n + 1) A y at hstep
  -- the window for `n` and `A - j`
  have hD : (((A - j : ℕ) : ℤ) - 2 * n) ^ 2 ≤ 2 * ((n : ℤ) + 1) + 2 * ((2 * 3 ^ Q : ℕ) : ℤ) ^ 2 := by
    rw [Nat.cast_sub (by omega)]
    push_cast at hA ⊢
    have hV : (2 : ℤ) ≤ 2 * 3 ^ Q := by
      have : (1 : ℤ) ≤ 3 ^ Q := one_le_pow₀ (by norm_num)
      linarith
    have hj2' : (j : ℤ) ≤ 2 * 3 ^ Q := by exact_mod_cast hj2
    have hj1' : (1 : ℤ) ≤ j := by exact_mod_cast hj1
    have hE : (2 - (j : ℤ)) ^ 2 ≤ (2 * 3 ^ Q) ^ 2 :=
      sq_le_sq' (by linarith) (by linarith)
    have e : (A : ℤ) - j - 2 * n = ((A : ℤ) - 2 * ((n : ℤ) + 1)) + (2 - (j : ℤ)) := by ring
    rw [e]
    have q1 : (((A : ℤ) - 2 * ((n : ℤ) + 1)) + (2 - (j : ℤ))) ^ 2 ≤
        2 * ((A : ℤ) - 2 * ((n : ℤ) + 1)) ^ 2 + 2 * (2 - (j : ℤ)) ^ 2 := by
      nlinarith [sq_nonneg (((A : ℤ) - 2 * ((n : ℤ) + 1)) - (2 - (j : ℤ)))]
    linarith
  have hmn := hh0 n (A - j) (by omega) hD hQn z hz
  -- assembling the constant
  have hJn : 0 ≤ jointSlice n (A - j) z := by
    rw [jointSlice_eq_gmass]
    exact gmass_nonneg _ _ _ _
  have hB : (1 / 2 : ℝ) ^ (2 * 3 ^ Q) ≤ (1 / 2 : ℝ) ^ j :=
    pow_le_pow_of_le_one (by norm_num) (by norm_num) hj2
  have hB0 : (0 : ℝ) ≤ (1 / 2 : ℝ) ^ (2 * 3 ^ Q) := by positivity
  have F3 : (1 / 2 : ℝ) ^ (2 * 3 ^ Q) * jointSlice n (A - j) z ≤ jointSlice (n + 1) A y :=
    (mul_le_mul_of_nonneg_right hB hJn).trans hstep
  have F1 : (c : ℝ) ≤ 3 * c1 * (1 / 2 : ℝ) ^ (2 * 3 ^ Q) := by
    rw [one_div_pow, mul_one_div]
    exact hcl.le
  have F4 : Real.sqrt (n : ℝ) ≤ Real.sqrt ((n : ℝ) + 1) + 1 := by
    have := Real.sqrt_le_sqrt (show (n : ℝ) ≤ (n : ℝ) + 1 by linarith)
    linarith
  have h3n : (0 : ℝ) < 3 ^ n := by positivity
  have hsn := Real.sqrt_nonneg (n : ℝ)
  have hJ1 : 0 ≤ jointSlice (n + 1) A y := by
    rw [jointSlice_eq_gmass]
    exact gmass_nonneg _ _ _ _
  have hden : (0 : ℝ) < 3 ^ (n + 1) * (Real.sqrt ((n + 1 : ℕ) : ℝ) + 1) := by positivity
  rw [div_le_iff₀ hden]
  push_cast
  calc (c : ℝ) ≤ 3 * c1 * (1 / 2 : ℝ) ^ (2 * 3 ^ Q) := F1
    _ ≤ 3 * (3 ^ n * Real.sqrt n * jointSlice n (A - j) z) * (1 / 2 : ℝ) ^ (2 * 3 ^ Q) := by
        apply mul_le_mul_of_nonneg_right _ hB0
        linarith
    _ = 3 ^ (n + 1) * Real.sqrt n * ((1 / 2 : ℝ) ^ (2 * 3 ^ Q) * jointSlice n (A - j) z) := by
        ring
    _ ≤ 3 ^ (n + 1) * Real.sqrt n * jointSlice (n + 1) A y :=
        mul_le_mul_of_nonneg_left F3 (by positivity)
    _ ≤ 3 ^ (n + 1) * (Real.sqrt ((n : ℝ) + 1) + 1) * jointSlice (n + 1) A y := by
        apply mul_le_mul_of_nonneg_right _ hJ1
        exact mul_le_mul_of_nonneg_left F4 (by positivity)
    _ = jointSlice (n + 1) A y * (3 ^ (n + 1) * (Real.sqrt ((n : ℝ) + 1) + 1)) := by ring

/-- **The linear count** (the statement of the ledger's Theorem 36.7), through `AtomsBridge`. -/
theorem linearCount_exists : ∃ (c : ℚ) (C : ℕ), 0 < c ∧ Collatz.LinearCount c C := by
  obtain ⟨c, hc, d0, h⟩ := sliceLower_exists
  exact ⟨c / 2 / 88, 22 * 2 ^ d0, by positivity, linearCount_of_sliceLower hc h⟩

end

end Erdos1135.ND.PositiveDensity

#print axioms Erdos1135.ND.PositiveDensity.sliceLower_exists
#print axioms Erdos1135.ND.PositiveDensity.linearCount_exists
