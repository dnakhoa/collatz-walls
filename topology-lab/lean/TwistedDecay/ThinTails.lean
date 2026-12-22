import TwistedDecay.SliceLower
import CollatzCore.Assumptions

/-!
# Hypothesis O ("thin tails") and what it gives (ledger Section 37)

**Hypothesis O is an assumption. It is not proved here, and nobody has proved it.**

`ThinTails`: for every `ε > 0` there is `M1` such that for every `M ≥ M1`, at arbitrarily large
`x`, fewer than `ε · x / (M + 1)` odd `n ≤ x` have an orbit that stays above `M` for ever.

With the linear count `linearCount_exists` (proved in `SliceLower.lean`, from the joint mixing
theorem), Hypothesis O gives:

* `finitely_many_classes_of_thinTails`: there is `M0` such that every positive integer's orbit
  meets the orbit of some `b ≤ M0`. (Reading, not a Lean statement: so there are finitely many
  cycles, and every orbit, divergent or not, joins one of finitely many orbits.) `M0` is not
  explicit: it depends on the constant of the linear count, which is astronomically small.
* `collatz_of_merges_and_check` (no hypothesis, for every `M0`): if every orbit meets the orbit of
  some `b ≤ M0`, the conjecture follows from the check that every `n ≤ M0` reaches 1.
* `collatz_of_thinTails_and_check`: both at once, for one `M0`. All the content is in the first
  conjunct; a statement `∃ M0, (check up to M0 → conjecture)` alone would hold with no
  hypothesis (take `M0` a counterexample), which is why this one is stated with the merge property.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Classical

/-- Hypothesis O ("thin tails"). An assumption. -/
def ThinTails : Prop :=
  ∀ ε : ℚ, 0 < ε → ∃ M1 : ℕ, ∀ M : ℕ, M1 ≤ M → ∀ X : ℕ, ∃ x : ℕ, X ≤ x ∧
    (((Finset.range (x + 1)).filter
        (fun n => n % 2 = 1 ∧ ∀ k, M < Collatz.T^[k] n)).card : ℚ)
      < ε * x / ((M : ℚ) + 1)

theorem stayAboveRate_of_thinTails (hT : ThinTails) {c : ℚ} (hc : 0 < c) (C : ℕ) :
    ∃ M0 : ℕ, Collatz.StayAboveRate c C M0 := by
  obtain ⟨M1, hM1⟩ := hT (c / 2) (by positivity)
  refine ⟨M1, fun M hM => ?_⟩
  obtain ⟨x, hx, hlt⟩ := hM1 M hM (2 * C * (M + 1))
  refine ⟨x, hx, ?_⟩
  calc _ < c / 2 * x / ((M : ℚ) + 1) := hlt
    _ = c * x / (2 * ((M : ℚ) + 1)) := by
      have hM1 : (M : ℚ) + 1 ≠ 0 := by positivity
      field_simp

/-- Given Hypothesis O: every orbit meets the orbit of a positive integer below one bound. -/
theorem finitely_many_classes_of_thinTails (hT : ThinTails) :
    ∃ M0 : ℕ, ∀ n : ℕ, 0 < n →
      ∃ b, 0 < b ∧ b ≤ M0 ∧ ∃ i j, Collatz.T^[i] n = Collatz.T^[j] b := by
  obtain ⟨c, C, hc, H⟩ := linearCount_exists
  obtain ⟨M0, R⟩ := stayAboveRate_of_thinTails hT hc C
  exact ⟨M0, Collatz.merges_of_rate hc H R⟩

/-- No hypothesis: merging below `M0` and a check up to `M0` give the conjecture. -/
theorem collatz_of_merges_and_check {M0 : ℕ}
    (hm : ∀ n : ℕ, 0 < n → ∃ b, 0 < b ∧ b ≤ M0 ∧ ∃ i j, Collatz.T^[i] n = Collatz.T^[j] b)
    (hver : ∀ n, 0 < n → n ≤ M0 → Collatz.Reaches n 1) : Collatz.CollatzConjecture := by
  intro n hn
  obtain ⟨b, hb, hbM, i, j, e⟩ := hm n hn
  have h1 : Collatz.Reaches (Collatz.T^[j] b) 1 :=
    Collatz.reaches_one_of_reaches ⟨j, rfl⟩ (hver b hb hbM)
  exact Collatz.reaches_trans ⟨i, e⟩ h1

/-- Given Hypothesis O: one bound `M0` below which every orbit merges, so that the conjecture
is the check up to `M0`. The content is the first conjunct. -/
theorem collatz_of_thinTails_and_check (hT : ThinTails) :
    ∃ M0 : ℕ, (∀ n : ℕ, 0 < n → ∃ b, 0 < b ∧ b ≤ M0 ∧ ∃ i j, Collatz.T^[i] n = Collatz.T^[j] b) ∧
      ((∀ n, 0 < n → n ≤ M0 → Collatz.Reaches n 1) → Collatz.CollatzConjecture) := by
  obtain ⟨M0, hm⟩ := finitely_many_classes_of_thinTails hT
  exact ⟨M0, hm, collatz_of_merges_and_check hm⟩

end Erdos1135.ND.PositiveDensity
