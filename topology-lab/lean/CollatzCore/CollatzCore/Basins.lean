import CollatzCore.Basic

/-!
Basins of the map `T` are disjoint: the counting form of the two-density reduction (ledger Section 31).

If `a` does not reach `1`, no integer reaches both `a` and `1`.  Hence for every `x`

    #{m <= x : m reaches a} + #{m <= x : m reaches 1} <= x + 1,

and the conjecture follows from any pair of counting statements that contradicts this for each `a`
(for instance: the integers reaching `1` have density one, and the integers reaching `a` have positive
upper density).  Neither counting statement is proved anywhere in this repository or, to our knowledge,
in the literature.
-/

namespace Collatz

/-- `b` lies on the forward orbit of `a`. -/
def Reaches (a b : ℕ) : Prop := ∃ k, T^[k] a = b

/-- Two points on one orbit: one of them reaches the other. -/
theorem Reaches.comparable {m a b : ℕ} (ha : Reaches m a) (hb : Reaches m b) :
    Reaches a b ∨ Reaches b a := by
  obtain ⟨i, rfl⟩ := ha
  obtain ⟨j, rfl⟩ := hb
  rcases le_total i j with h | h
  · left; exact ⟨j - i, by rw [← Function.iterate_add_apply, Nat.sub_add_cancel h]⟩
  · right; exact ⟨i - j, by rw [← Function.iterate_add_apply, Nat.sub_add_cancel h]⟩

/-- The orbit of `1` is `{1, 2}`. -/
theorem iterate_one_mem (k : ℕ) : T^[k] 1 = 1 ∨ T^[k] 1 = 2 := by
  induction k with
  | zero => left; rfl
  | succ k ih =>
    rw [Function.iterate_succ_apply']
    rcases ih with h | h
    · right; rw [h]; exact T_one
    · left; rw [h]; exact T_two

theorem reaches_one_of_one_reaches {a : ℕ} (h : Reaches 1 a) : Reaches a 1 := by
  obtain ⟨k, rfl⟩ := h
  rcases iterate_one_mem k with h | h
  · exact ⟨0, h⟩
  · exact ⟨1, by rw [Function.iterate_one, h]; exact T_two⟩

/-- If `a` does not reach `1`, then nothing that reaches `a` reaches `1`. -/
theorem basins_disjoint {a m : ℕ} (ha : ¬ Reaches a 1) (hma : Reaches m a) : ¬ Reaches m 1 := by
  intro hm1
  rcases hma.comparable hm1 with h | h
  · exact ha h
  · exact ha (reaches_one_of_one_reaches h)

open Classical in
/-- Counting form: the predecessors of `a` and of `1` below `x` do not overlap. -/
theorem count_le {a : ℕ} (ha : ¬ Reaches a 1) (x : ℕ) :
    ((Finset.range (x + 1)).filter (fun m => Reaches m a)).card
      + ((Finset.range (x + 1)).filter (fun m => Reaches m 1)).card ≤ x + 1 := by
  have hd : Disjoint ((Finset.range (x + 1)).filter (fun m => Reaches m a))
      ((Finset.range (x + 1)).filter (fun m => Reaches m 1)) := by
    rw [Finset.disjoint_filter]
    intro m _ hma
    exact basins_disjoint ha hma
  rw [← Finset.card_union_of_disjoint hd]
  calc _ ≤ (Finset.range (x + 1)).card := Finset.card_le_card (by
        intro m hm
        simp only [Finset.mem_union, Finset.mem_filter] at hm
        rcases hm with h | h <;> exact h.1)
    _ = x + 1 := Finset.card_range _

open Classical in
/-- The two-density reduction, in counting form: if for every positive `a` some `x` has more than
`x + 1` integers below it reaching `a` or reaching `1` (counted with multiplicity), then every positive
integer reaches `1`. -/
theorem collatz_of_counts
    (h : ∀ a, 0 < a → ∃ x, x + 1 <
      ((Finset.range (x + 1)).filter (fun m => Reaches m a)).card
        + ((Finset.range (x + 1)).filter (fun m => Reaches m 1)).card) :
    CollatzConjecture := by
  intro a ha
  by_contra hna
  obtain ⟨x, hx⟩ := h a ha
  have := count_le (a := a) (show ¬ Reaches a 1 from hna) x
  omega

/-- `T` keeps positive integers positive. -/
theorem T_pos {n : ℕ} (hn : 0 < n) : 0 < T n := by
  rcases Nat.mod_two_eq_zero_or_one n with h | h
  · have := T_even h; omega
  · have := T_odd h; omega

theorem iterate_pos {n : ℕ} (hn : 0 < n) (k : ℕ) : 0 < T^[k] n := by
  induction k with
  | zero => exact hn
  | succ k ih => rw [Function.iterate_succ_apply']; exact T_pos ih

/-- Every positive orbit contains an integer that is not divisible by 3: halve until odd, and the
image of an odd number under `T` is never a multiple of 3. -/
theorem exists_iterate_not_three_dvd (n : ℕ) (hn : 0 < n) : ∃ k, ¬ 3 ∣ T^[k] n := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    by_cases h3 : 3 ∣ n
    · rcases Nat.mod_two_eq_zero_or_one n with h | h
      · have hT := T_even h
        obtain ⟨k, hk⟩ := ih (T n) (by omega) (T_pos hn)
        exact ⟨k + 1, by rw [Function.iterate_succ_apply]; exact hk⟩
      · have hT := T_odd h
        refine ⟨1, ?_⟩
        rw [Function.iterate_one]
        omega
    · exact ⟨0, h3⟩

open Classical in
/-- The two-density reduction with the hypothesis only where the two density statements supply it:
for `a` not divisible by 3.  (For `3 ∣ a` the integers reaching `a` are `a, 2a, 4a, …`, of density
zero, so `collatz_of_counts` asks for more than the reduction provides.) -/
theorem collatz_of_counts_units
    (h : ∀ a, 0 < a → ¬ 3 ∣ a → ∃ x, x + 1 <
      ((Finset.range (x + 1)).filter (fun m => Reaches m a)).card
        + ((Finset.range (x + 1)).filter (fun m => Reaches m 1)).card) :
    CollatzConjecture := by
  intro n hn
  by_contra hna
  obtain ⟨k, hk⟩ := exists_iterate_not_three_dvd n hn
  have hpos : 0 < T^[k] n := iterate_pos hn k
  have hnot : ¬ Reaches (T^[k] n) 1 := by
    rintro ⟨j, hj⟩
    exact hna ⟨j + k, by rw [Function.iterate_add_apply]; exact hj⟩
  obtain ⟨x, hx⟩ := h (T^[k] n) hpos hk
  have := count_le hnot x
  omega

/-! ## Antichains (ledger Section 36, item 14)

If no element of a finite set `s` reaches another, the sets of integers reaching its elements are pairwise
disjoint. So a lower bound `c * x / a` for the number of integers up to `x` that reach `a`, for each `a`
in `s`, bounds the sum of `c / a` over `s`. No such lower bound is proved in this repository's Lean code. -/

open Classical in
/-- Counting form for an antichain: the predecessors below `x` of its elements do not overlap. -/
theorem antichain_count_le (s : Finset ℕ)
    (hs : ∀ a ∈ s, ∀ b ∈ s, a ≠ b → ¬ Reaches a b) (x : ℕ) :
    ∑ a ∈ s, ((Finset.range (x + 1)).filter (fun m => Reaches m a)).card ≤ x + 1 := by
  have hd : ∀ a ∈ s, ∀ b ∈ s, a ≠ b →
      Disjoint ((Finset.range (x + 1)).filter (fun m => Reaches m a))
        ((Finset.range (x + 1)).filter (fun m => Reaches m b)) := by
    intro a ha b hb hab
    rw [Finset.disjoint_filter]
    intro m _ hma hmb
    rcases hma.comparable hmb with h | h
    · exact hs a ha b hb hab h
    · exact hs b hb a ha (Ne.symm hab) h
  rw [← Finset.card_biUnion hd]
  calc _ ≤ (Finset.range (x + 1)).card := Finset.card_le_card (by
        intro m hm
        simp only [Finset.mem_biUnion, Finset.mem_filter] at hm
        obtain ⟨_, _, h, _⟩ := hm
        exact h)
    _ = x + 1 := Finset.card_range _

open Classical in
/-- If at least `c * x / a` integers up to `x` reach `a`, for every `a` in an antichain `s`, then the sum
of `c * x / a` over `s` is at most `x + 1`. -/
theorem antichain_recip_le (s : Finset ℕ)
    (hs : ∀ a ∈ s, ∀ b ∈ s, a ≠ b → ¬ Reaches a b) (x : ℕ) (c : ℚ)
    (hc : ∀ a ∈ s, c * x / a ≤
      (((Finset.range (x + 1)).filter (fun m => Reaches m a)).card : ℚ)) :
    ∑ a ∈ s, c * x / a ≤ x + 1 := by
  have h1 := Finset.sum_le_sum hc
  have h2 : (∑ a ∈ s, (((Finset.range (x + 1)).filter (fun m => Reaches m a)).card : ℚ))
      ≤ (x : ℚ) + 1 := by
    exact_mod_cast antichain_count_le s hs x
  exact h1.trans h2

end Collatz
