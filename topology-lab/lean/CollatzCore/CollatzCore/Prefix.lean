import Mathlib
import CollatzCore.Ballot

/-!
# Two deterministic steps of the monotonicity lemma (conditioning on a ballot prefix)

* `Ballot.delete_false_take`: if a word with one extra even letter is ballot on its first `N`
  letters, then the word without that letter is ballot on its first `N` letters. This is the
  comparison used by the coupling that shows the survival probability `ψ(n)` is non-increasing
  in the gap `n`.
* `tail_ratio`: for weights `p ≥ 0` and a non-increasing `ψ ≥ 0`,
  `(∑_{n ≥ b} p ψ) (∑_{n ≥ a} p) ≤ (∑_{n ≥ b} p) (∑_{n ≥ a} p ψ)` for `a ≤ b`,
  which is how a non-increasing `ψ` gives part (a) of the lemma.

Not formalised: the coupling itself (the first gap is uniform given the total gap) and the
identification of the conditional law with `p ψ`.
-/

namespace Collatz.Ballot

open Finset

variable {wt : Bool → ℝ}

theorem psum_cons (x : Bool) (l : List Bool) : psum wt (x :: l) = wt x + psum wt l := by
  simp [psum]

/-- One more letter lowers the weight by at most `wt false`, the smallest letter weight. -/
theorem psum_take_succ_ge (h0 : wt false ≤ 0) (hmin : ∀ x, wt false ≤ wt x) (b : List Bool) (n : ℕ) :
    psum wt (b.take n) + wt false ≤ psum wt (b.take (n + 1)) := by
  induction b generalizing n with
  | nil => simpa using h0
  | cons x t ih =>
    cases n with
    | zero =>
      simp only [List.take_zero, psum_nil, zero_add, List.take_succ_cons, psum_cons, add_zero]
      exact hmin x
    | succ m =>
      simp only [List.take_succ_cons, psum_cons]
      have := ih m
      linarith

/-- **Deleting an even letter.** If `a ++ false :: b` is ballot on its first `N` letters, then
`a ++ b` is ballot on its first `N` letters. -/
theorem Ballot.delete_false_take (h0 : wt false ≤ 0) (hmin : ∀ x, wt false ≤ wt x)
    {a b : List Bool} (N : ℕ) (h : Ballot wt ((a ++ false :: b).take N)) :
    Ballot wt ((a ++ b).take N) := by
  intro j h1 h2
  rw [List.length_take, List.length_append] at h2
  have hjN : j ≤ N := le_trans h2 (min_le_left _ _)
  have hjl : j ≤ a.length + b.length := le_trans h2 (min_le_right _ _)
  rw [List.take_take, min_eq_left hjN]
  -- prefixes of the longer word, read through the truncation
  have key : ∀ i, 1 ≤ i → i ≤ N → i ≤ a.length + b.length + 1 →
      0 < psum wt ((a ++ false :: b).take i) := by
    intro i hi1 hiN hil
    have := h i hi1 (by
      rw [List.length_take, List.length_append, List.length_cons]
      exact le_min hiN (by omega))
    rwa [List.take_take, min_eq_left hiN] at this
  rcases le_or_gt j a.length with hj | hj
  · rw [List.take_append_of_le_length hj]
    have := key j h1 hjN (by omega)
    rwa [List.take_append_of_le_length hj] at this
  · obtain ⟨i, rfl⟩ : ∃ i, j = a.length + (i + 1) := ⟨j - a.length - 1, by omega⟩
    have e1 : (a ++ b).take (a.length + (i + 1)) = a ++ b.take (i + 1) := by
      rw [List.take_append, List.take_of_length_le (by omega), Nat.add_sub_cancel_left]
    have e2 : (a ++ false :: b).take (a.length + (i + 1)) = a ++ false :: b.take i := by
      rw [List.take_append, List.take_of_length_le (by omega), Nat.add_sub_cancel_left,
        List.take_succ_cons]
    rw [e1, psum_append]
    by_cases hN : a.length + (i + 1) + 1 ≤ N
    · -- the prefix one letter longer is still inside the truncation
      have e3 : (a ++ false :: b).take (a.length + ((i + 1) + 1)) = a ++ false :: b.take (i + 1) := by
        rw [List.take_append, List.take_of_length_le (by omega), Nat.add_sub_cancel_left,
          List.take_succ_cons]
      have := key (a.length + ((i + 1) + 1)) (by omega) (by omega) (by omega)
      rw [e3, psum_append, psum_cons] at this
      linarith
    · -- the last prefix: compare with the prefix of the same length
      have := key (a.length + (i + 1)) h1 hjN (by omega)
      rw [e2, psum_append, psum_cons] at this
      have h3 := psum_take_succ_ge h0 hmin b i
      linarith

/-- **Tail ratio.** For `p ≥ 0` and a non-increasing `ψ ≥ 0`, the `p ψ`-mass of a higher tail is
a smaller fraction of the `p ψ`-mass of a lower tail than the corresponding `p`-masses. -/
theorem tail_ratio (p ψ : ℕ → ℝ) (hp : ∀ n, 0 ≤ p n) (hψ : Antitone ψ) (hψ0 : ∀ n, 0 ≤ ψ n)
    {a b N : ℕ} (hab : a ≤ b) (hbN : b ≤ N) :
    (∑ n ∈ Ico b N, p n * ψ n) * (∑ n ∈ Ico a N, p n) ≤
      (∑ n ∈ Ico b N, p n) * (∑ n ∈ Ico a N, p n * ψ n) := by
  have hsplit1 : ∑ n ∈ Ico a N, p n = ∑ n ∈ Ico a b, p n + ∑ n ∈ Ico b N, p n :=
    (sum_Ico_consecutive _ hab hbN).symm
  have hsplit2 : ∑ n ∈ Ico a N, p n * ψ n =
      ∑ n ∈ Ico a b, p n * ψ n + ∑ n ∈ Ico b N, p n * ψ n :=
    (sum_Ico_consecutive _ hab hbN).symm
  have hT : ∑ n ∈ Ico b N, p n * ψ n ≤ (∑ n ∈ Ico b N, p n) * ψ b := by
    rw [sum_mul]
    apply sum_le_sum
    intro n hn
    exact mul_le_mul_of_nonneg_left (hψ (mem_Ico.mp hn).1) (hp n)
  have hA : (∑ n ∈ Ico a b, p n) * ψ b ≤ ∑ n ∈ Ico a b, p n * ψ n := by
    rw [sum_mul]
    apply sum_le_sum
    intro n hn
    exact mul_le_mul_of_nonneg_left (hψ (mem_Ico.mp hn).2.le) (hp n)
  have hT0 : 0 ≤ ∑ n ∈ Ico b N, p n := sum_nonneg (fun n _ => hp n)
  have hA0 : 0 ≤ ∑ n ∈ Ico a b, p n := sum_nonneg (fun n _ => hp n)
  have hTψ0 : 0 ≤ ∑ n ∈ Ico b N, p n * ψ n := sum_nonneg (fun n _ => mul_nonneg (hp n) (hψ0 n))
  rw [hsplit1, hsplit2]
  have h1 : (∑ n ∈ Ico b N, p n * ψ n) * (∑ n ∈ Ico a b, p n) ≤
      (∑ n ∈ Ico b N, p n) * ψ b * (∑ n ∈ Ico a b, p n) :=
    mul_le_mul_of_nonneg_right hT hA0
  have h2 : (∑ n ∈ Ico b N, p n) * ((∑ n ∈ Ico a b, p n) * ψ b) ≤
      (∑ n ∈ Ico b N, p n) * (∑ n ∈ Ico a b, p n * ψ n) :=
    mul_le_mul_of_nonneg_left hA hT0
  nlinarith [h1, h2]

end Collatz.Ballot
