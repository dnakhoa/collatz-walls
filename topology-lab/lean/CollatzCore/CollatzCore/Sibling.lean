import CollatzCore.Basic

/-!
# The sibling map `3x - 1` is `3x + 1` conjugated by negation (ledger Section 38, item 19)

* `Tm_neg`          : `Tm (-n) = -(T n)` for every integer `n`;
* `Tm_iterate_neg`  : `Tm^[k] (-n) = -(T^[k] n)`;
* `Tm_cycle_five`   : `Tm^[3] 5 = 5`, the cycle `5 → 7 → 10 → 5` of `3x - 1`;
* `T_cycle_neg_five`: `T^[3] (-5) = -5`, the same cycle seen from `3x + 1`.

So any statement about `3x + 1` that is insensitive to the sign of the starting point holds
equally for a map with extra cycles.  Classical.  Nothing here bears on whether the Collatz
conjecture is true.
-/

namespace Collatz.Int

/-- The accelerated `3x - 1` map on the integers. -/
def Tm (n : ℤ) : ℤ := if n % 2 = 0 then n / 2 else (3 * n - 1) / 2

theorem Tm_neg (n : ℤ) : Tm (-n) = -(T n) := by
  unfold Tm T
  rcases Int.emod_two_eq_zero_or_one n with h | h
  · rw [if_pos (by omega), if_pos h]; omega
  · rw [if_neg (by omega), if_neg (by omega)]; omega

theorem Tm_iterate_neg (n : ℤ) (k : ℕ) : Tm^[k] (-n) = -(T^[k] n) := by
  induction k with
  | zero => rfl
  | succ k ih => rw [Function.iterate_succ_apply', Function.iterate_succ_apply', ih, Tm_neg]

theorem Tm_cycle_five : Tm^[3] 5 = 5 := by decide

theorem T_cycle_neg_five : T^[3] (-5) = -5 := by
  have h := Tm_iterate_neg (-5) 3
  rw [neg_neg, Tm_cycle_five] at h
  omega

end Collatz.Int

