import TwistedDecay.AtomsBridge
import CollatzCore.CycleReciprocals

/-!
# What the slice bound gives (ledger Section 36, items 20 and 24)

Each statement here has the single inequality `SliceLower c d0` as its hypothesis. **`SliceLower` is
not proved in this file.** With it:

* `linearCount_of_sliceLower` (in `AtomsBridge.lean`): the linear count of Theorem 36.7;
* `recip_sum_periodic_of_sliceLower`: every finite set of odd periodic points of `T` has reciprocal
  sum at most `17 / (2 * (c / 2 / 88))`;
* `cycles_log_sum_of_sliceLower`: for every finite family of pairwise disjoint cycles of the odd-step
  map with odd elements, all at least 2, the sum of `A log 2 - L log 3` over the family is at most
  `(17 / (2 * (c / 2 / 88)) - 1) / 3`.

None of these says whether a cycle other than `1, 2` or a divergent orbit exists.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Collatz Finset

theorem recip_sum_periodic_of_sliceLower {c : ℚ} (hc : 0 < c) {d0 : ℕ}
    (h : SliceLower (c : ℝ) d0) (F : Finset ℕ) (hF : ∀ y ∈ F, y % 2 = 1 ∧ y ∈ Per) :
    ∑ y ∈ F, (1 : ℚ) / y ≤ 17 / (2 * (c / 2 / 88)) :=
  recip_sum_periodic_le (by positivity) (linearCount_of_sliceLower hc h) F hF

theorem cycles_log_sum_of_sliceLower {c : ℚ} (hc : 0 < c) {d0 : ℕ}
    (h : SliceLower (c : ℝ) d0)
    (J : Finset ℕ) (K : ℕ → ℕ) (x v : ℕ → ℕ → ℕ)
    (hcyc : ∀ j ∈ J, 0 < K j ∧ CycleLength.Cycle (K j) 2 (x j) (v j))
    (hodd : ∀ j ∈ J, ∀ i, i ≤ K j → x j i % 2 = 1)
    (hinj : ∀ j ∈ J, ∀ i, i < K j → ∀ i', i' < K j → x j i = x j i' → i = i')
    (hdisj : ∀ j ∈ J, ∀ j' ∈ J, j ≠ j' → ∀ i, i < K j → ∀ i', i' < K j' → x j i ≠ x j' i') :
    ∑ j ∈ J, (((∑ i ∈ range (K j), v j i : ℕ) : ℝ) * Real.log 2 - (K j : ℝ) * Real.log 3)
      ≤ (17 / (2 * ((c / 2 / 88 : ℚ) : ℝ)) - 1) / 3 :=
  CycleLength.cycles_log_sum_le (by positivity) (linearCount_of_sliceLower hc h) J K x v
    hcyc hodd hinj hdisj

end Erdos1135.ND.PositiveDensity
