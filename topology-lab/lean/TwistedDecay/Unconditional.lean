import TwistedDecay.SliceLower
import CollatzCore.CycleReciprocals

/-!
# The consequences of the linear count, without hypothesis (ledger Section 36, items 20 and 24)

`linearCount_exists` (in `SliceLower.lean`) proves the linear count of Theorem 36.7, so the
reciprocal bounds of `CollatzCore` hold with no hypothesis, with a constant that is not explicit:

* `recip_sum_periodic_bounded`: the reciprocals of the odd periodic points of `T` have a bounded
  sum (over every finite set of them, by one constant);
* `cycles_log_sum_bounded`: over every finite family of distinct cycles of the odd-step map with
  elements at least 2, the sum of `A log 2 - L log 3` is bounded by one constant;
* `card_mul_gapLB_bounded`: the number of such cycles with exactly `L` odd elements, times
  `Λ_L = ⌈L log₂ 3⌉ log 2 - L log 3`, is bounded by the same constant.

None of these excludes a cycle other than `1, 2`, or a divergent orbit.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Finset

theorem recip_sum_periodic_bounded : ∃ B : ℚ, ∀ F : Finset ℕ,
    (∀ y ∈ F, y % 2 = 1 ∧ y ∈ Collatz.Per) → ∑ y ∈ F, (1 : ℚ) / y ≤ B := by
  obtain ⟨c, C, hc, H⟩ := linearCount_exists
  exact ⟨17 / (2 * c), fun F hF => Collatz.recip_sum_periodic_le hc H F hF⟩

theorem cycles_log_sum_bounded : ∃ B : ℝ, ∀ (J : Finset ℕ) (K : ℕ → ℕ) (x v : ℕ → ℕ → ℕ),
    (∀ j ∈ J, 0 < K j ∧ Collatz.CycleLength.Cycle (K j) 2 (x j) (v j)) →
    (∀ j ∈ J, ∀ i, i ≤ K j → x j i % 2 = 1) →
    (∀ j ∈ J, ∀ i, i < K j → ∀ i', i' < K j → x j i = x j i' → i = i') →
    (∀ j ∈ J, ∀ j' ∈ J, j ≠ j' → ∀ i, i < K j → ∀ i', i' < K j' → x j i ≠ x j' i') →
    ∑ j ∈ J, (((∑ i ∈ range (K j), v j i : ℕ) : ℝ) * Real.log 2 - (K j : ℝ) * Real.log 3)
      ≤ B := by
  obtain ⟨c, C, hc, H⟩ := linearCount_exists
  exact ⟨(17 / (2 * (c : ℝ)) - 1) / 3, fun J K x v h1 h2 h3 h4 =>
    Collatz.CycleLength.cycles_log_sum_le hc H J K x v h1 h2 h3 h4⟩

theorem card_mul_gapLB_bounded : ∃ B : ℝ, ∀ (J : Finset ℕ) (L : ℕ), 0 < L →
    ∀ (x v : ℕ → ℕ → ℕ),
    (∀ j ∈ J, Collatz.CycleLength.Cycle L 2 (x j) (v j)) →
    (∀ j ∈ J, ∀ i, i ≤ L → x j i % 2 = 1) →
    (∀ j ∈ J, ∀ i, i < L → ∀ i', i' < L → x j i = x j i' → i = i') →
    (∀ j ∈ J, ∀ j' ∈ J, j ≠ j' → ∀ i, i < L → ∀ i', i' < L → x j i ≠ x j' i') →
    (J.card : ℝ) * Collatz.CycleLength.gapLB L ≤ B := by
  obtain ⟨c, C, hc, H⟩ := linearCount_exists
  exact ⟨(17 / (2 * (c : ℝ)) - 1) / 3, fun J L hL x v h1 h2 h3 h4 =>
    Collatz.CycleLength.card_mul_gapLB_le hc H J hL x v h1 h2 h3 h4⟩

end Erdos1135.ND.PositiveDensity
