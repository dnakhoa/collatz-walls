import CollatzCore.Siblings
import Mathlib.Tactic

/-!
# From a linear count of predecessors to a bound on reciprocals (ledger Section 36, item 20)

`LinearCount c C` is the *statement* of Theorem 36.7 of the ledger with constants `c`, `C`: for every
odd `a` not divisible by 3 and every `x ≥ C * a`, at least `c * x / a` odd integers up to `x` reach `a`.
**It is a hypothesis here.** It is not proved in this repository's Lean code; the ledger derives it
from an unrefereed input (Proposition 36.3).

Given it, Theorem 36.12 of the ledger follows: if `G` is closed under `T` and `F` is a finite set of
odd points `y` of `G` with `3 * y + 1 ∉ G`, then `∑ y ∈ F, 1 / y ≤ 17 / (2 * c)`. The odd periodic
points are the case `G = Per`.

Nothing here says anything about whether a cycle other than `1, 2` or a divergent orbit exists.
-/

namespace Collatz

open Classical in
/-- The statement of Theorem 36.7 of the ledger, with constants `c` and `C`. A hypothesis. -/
def LinearCount (c : ℚ) (C : ℕ) : Prop :=
  ∀ a : ℕ, a % 2 = 1 → ¬ 3 ∣ a → ∀ x : ℕ, C * a ≤ x →
    c * x / a ≤ (((Finset.range (x + 1)).filter (fun m => m % 2 = 1 ∧ Reaches m a)).card : ℚ)

theorem card_odd_range (n : ℕ) : ((Finset.range n).filter (fun m => m % 2 = 1)).card = n / 2 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.range_add_one, Finset.filter_insert]
    split_ifs with h
    · rw [Finset.card_insert_of_notMem (by simp), ih]; omega
    · rw [ih]; omega

open Classical in
/-- Counting form for an antichain, odd predecessors only. -/
theorem antichain_odd_count_le (s : Finset ℕ)
    (hs : ∀ a ∈ s, ∀ b ∈ s, a ≠ b → ¬ Reaches a b) (x : ℕ) :
    ∑ a ∈ s, ((Finset.range (x + 1)).filter (fun m => m % 2 = 1 ∧ Reaches m a)).card
      ≤ (x + 1) / 2 := by
  have hd : ∀ a ∈ s, ∀ b ∈ s, a ≠ b →
      Disjoint ((Finset.range (x + 1)).filter (fun m => m % 2 = 1 ∧ Reaches m a))
        ((Finset.range (x + 1)).filter (fun m => m % 2 = 1 ∧ Reaches m b)) := by
    intro a ha b hb hab
    rw [Finset.disjoint_filter]
    intro m _ hma hmb
    rcases hma.2.comparable hmb.2 with h | h
    · exact hs a ha b hb hab h
    · exact hs b hb a ha (Ne.symm hab) h
  rw [← Finset.card_biUnion hd, ← card_odd_range (x + 1)]
  apply Finset.card_le_card
  intro m hm
  simp only [Finset.mem_biUnion, Finset.mem_filter] at hm ⊢
  obtain ⟨_, _, h, h2, _⟩ := hm
  exact ⟨h, h2⟩

/-- Every odd `y` has a sibling not divisible by 3 and at most `17 * y`: `4 * y + 1` or `16 * y + 5`. -/
theorem exists_sib_not_three_dvd {y : ℕ} (hy : y % 2 = 1) :
    ∃ z e, Sib z y e ∧ ¬ 3 ∣ z ∧ z ≤ 17 * y := by
  by_cases h : (4 * y + 1) % 3 = 0
  · exact ⟨16 * y + 5, 2, ⟨by omega, hy, by norm_num, by ring⟩, by omega, by omega⟩
  · exact ⟨4 * y + 1, 1, ⟨by omega, hy, le_rfl, by ring⟩, by omega, by omega⟩

/-- An antichain of odd numbers not divisible by 3 has reciprocal sum at most `1 / (2 * c)`,
given the linear count. (Corollary 36.10 of the ledger.) -/
theorem antichain_recip_sum_le {c : ℚ} (hc : 0 < c) {C : ℕ} (H : LinearCount c C) (s : Finset ℕ)
    (hodd : ∀ a ∈ s, a % 2 = 1) (h3 : ∀ a ∈ s, ¬ 3 ∣ a)
    (hs : ∀ a ∈ s, ∀ b ∈ s, a ≠ b → ¬ Reaches a b) :
    ∑ a ∈ s, (1 : ℚ) / a ≤ 1 / (2 * c) := by
  classical
  have hall : ∀ x : ℕ, C * (∑ a ∈ s, a) ≤ x →
      2 * c * (∑ a ∈ s, (1 : ℚ) / a) * x ≤ x + 1 := by
    intro x hx
    have h1 : ∑ a ∈ s, c * x / a ≤
        ∑ a ∈ s, (((Finset.range (x + 1)).filter
          (fun m => m % 2 = 1 ∧ Reaches m a)).card : ℚ) := by
      refine Finset.sum_le_sum (fun a ha => H a (hodd a ha) (h3 a ha) x ?_)
      exact (Nat.mul_le_mul_left C (Finset.single_le_sum (fun _ _ => Nat.zero_le _) ha)).trans hx
    have h2 : (∑ a ∈ s, (((Finset.range (x + 1)).filter
          (fun m => m % 2 = 1 ∧ Reaches m a)).card : ℚ)) ≤ ((x : ℚ) + 1) / 2 := by
      have hnat := antichain_odd_count_le s hs x
      have hcast : (((x + 1) / 2 : ℕ) : ℚ) ≤ ((x : ℚ) + 1) / 2 := by
        have h := Nat.div_mul_le_self (x + 1) 2
        have h' : (((x + 1) / 2 : ℕ) : ℚ) * 2 ≤ (x : ℚ) + 1 := by exact_mod_cast h
        rw [le_div_iff₀ (by norm_num)]
        exact h'
      refine le_trans ?_ hcast
      exact_mod_cast hnat
    have h3' : ∑ a ∈ s, c * x / a = c * x * ∑ a ∈ s, (1 : ℚ) / a := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl (fun a _ => by rw [mul_one_div])
    have h4 := h1.trans h2
    rw [h3'] at h4
    linarith
  by_contra hlt
  rw [not_le] at hlt
  have hpos : (0 : ℚ) < 2 * c := by positivity
  have h1 : 1 < (∑ a ∈ s, (1 : ℚ) / a) * (2 * c) := (div_lt_iff₀ hpos).mp hlt
  have hd : 0 < (∑ a ∈ s, (1 : ℚ) / a) * (2 * c) - 1 := by linarith
  obtain ⟨n, hn⟩ := exists_nat_gt (1 / ((∑ a ∈ s, (1 : ℚ) / a) * (2 * c) - 1))
  have hn' : 1 < (n : ℚ) * ((∑ a ∈ s, (1 : ℚ) / a) * (2 * c) - 1) := (div_lt_iff₀ hd).mp hn
  have hx := hall (n + C * (∑ a ∈ s, a)) (Nat.le_add_left _ _)
  have hge : (n : ℚ) ≤ ((n + C * (∑ a ∈ s, a) : ℕ) : ℚ) := by
    exact_mod_cast Nat.le_add_right _ _
  have hmul := mul_le_mul_of_nonneg_right hge hd.le
  nlinarith

/-- Theorem 36.12 of the ledger, given the linear count: the clean odd points of a set closed
under `T` have reciprocal sum at most `17 / (2 * c)`. -/
theorem recip_sum_le_of_linearCount {c : ℚ} (hc : 0 < c) {C : ℕ} (H : LinearCount c C)
    {G : Set ℕ} (hG : ∀ g ∈ G, T g ∈ G) (F : Finset ℕ)
    (hF : ∀ y ∈ F, y % 2 = 1 ∧ y ∈ G ∧ 3 * y + 1 ∉ G) :
    ∑ y ∈ F, (1 : ℚ) / y ≤ 17 / (2 * c) := by
  classical
  have key : ∀ y : ℕ, ∃ z : ℕ, y % 2 = 1 → (∃ e, Sib z y e) ∧ ¬ 3 ∣ z ∧ z ≤ 17 * y := by
    intro y
    by_cases h : y % 2 = 1
    · obtain ⟨z, e, h1, h2, h3⟩ := exists_sib_not_three_dvd h
      exact ⟨z, fun _ => ⟨⟨e, h1⟩, h2, h3⟩⟩
    · exact ⟨0, fun h' => absurd h' h⟩
  choose z hz using key
  have hinj : ∀ y ∈ F, ∀ y' ∈ F, z y = z y' → y = y' := by
    intro y hy y' hy' hzz
    obtain ⟨e, he⟩ := (hz y (hF y hy).1).1
    obtain ⟨e', he'⟩ := (hz y' (hF y' hy').1).1
    rw [← hzz] at he'
    exact (sib_injective_of_invariant hG (hF y hy).2.1 (hF y' hy').2.1 (hF y hy).2.2
      (hF y' hy').2.2 he he').1
  have hanti : ∑ a ∈ F.image z, (1 : ℚ) / a ≤ 1 / (2 * c) := by
    refine antichain_recip_sum_le hc H _ ?_ ?_ ?_
    · intro a ha
      obtain ⟨y, hy, rfl⟩ := Finset.mem_image.mp ha
      obtain ⟨e, he⟩ := (hz y (hF y hy).1).1
      exact he.zodd
    · intro a ha
      obtain ⟨y, hy, rfl⟩ := Finset.mem_image.mp ha
      exact (hz y (hF y hy).1).2.1
    · intro a ha b hb hab
      obtain ⟨y, hy, rfl⟩ := Finset.mem_image.mp ha
      obtain ⟨y', hy', rfl⟩ := Finset.mem_image.mp hb
      obtain ⟨e, he⟩ := (hz y (hF y hy).1).1
      obtain ⟨e', he'⟩ := (hz y' (hF y' hy').1).1
      exact sib_not_reaches_of_invariant hG (hF y hy).2.1 (hF y' hy').2.2 he he' hab
  rw [Finset.sum_image hinj] at hanti
  have hterm : ∀ y ∈ F, (1 : ℚ) / y ≤ 17 * ((1 : ℚ) / (z y)) := by
    intro y hy
    obtain ⟨e, he⟩ := (hz y (hF y hy).1).1
    have hzle : (z y : ℚ) ≤ 17 * y := by exact_mod_cast (hz y (hF y hy).1).2.2
    have hzpos : (0 : ℚ) < z y := by
      have : 0 < z y := by have := he.zodd; omega
      exact_mod_cast this
    have hypos : (0 : ℚ) < y := by
      have : 0 < y := by have := (hF y hy).1; omega
      exact_mod_cast this
    rw [div_le_iff₀ hypos, show (17 : ℚ) * (1 / (z y)) * y = 17 * y / z y by ring,
      le_div_iff₀ hzpos]
    linarith
  calc ∑ y ∈ F, (1 : ℚ) / y ≤ ∑ y ∈ F, 17 * ((1 : ℚ) / (z y)) := Finset.sum_le_sum hterm
    _ = 17 * ∑ y ∈ F, (1 : ℚ) / (z y) := by rw [Finset.mul_sum]
    _ ≤ 17 * (1 / (2 * c)) := by
        exact mul_le_mul_of_nonneg_left hanti (by norm_num)
    _ = 17 / (2 * c) := by rw [mul_one_div]

/-- All odd periodic points together: any finite set of them has reciprocal sum at most
`17 / (2 * c)`, given the linear count. -/
theorem recip_sum_periodic_le {c : ℚ} (hc : 0 < c) {C : ℕ} (H : LinearCount c C) (F : Finset ℕ)
    (hF : ∀ y ∈ F, y % 2 = 1 ∧ y ∈ Per) :
    ∑ y ∈ F, (1 : ℚ) / y ≤ 17 / (2 * c) :=
  recip_sum_le_of_linearCount hc H per_invariant F (fun y hy =>
    ⟨(hF y hy).1, (hF y hy).2, three_mul_add_one_not_per (hF y hy).1 (hF y hy).2⟩)

/-- Since `1` is an odd periodic point, the constant of the linear count is at most `17 / 2`. -/
theorem linearCount_const_le {c : ℚ} (hc : 0 < c) {C : ℕ} (H : LinearCount c C) : c ≤ 17 / 2 := by
  have hper : (1 : ℕ) ∈ Per := ⟨2, by norm_num, by decide⟩
  have h := recip_sum_periodic_le hc H {1} (fun y hy => by
    rw [Finset.mem_singleton] at hy; subst hy; exact ⟨by norm_num, hper⟩)
  rw [Finset.sum_singleton, Nat.cast_one, div_one, le_div_iff₀ (by positivity)] at h
  linarith

end Collatz
