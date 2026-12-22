import CollatzCore.Floor

/-!
# Elementary cycle inequalities (ledger Section 38, item 19)

For a positive integer `n` with `T^[k] n = n`, `k ≥ 1`, and `a = oddCount n k`:

* `cycle_pow_lt`   : `3^a < 2^k`;
* `cycle_eq`       : `n * (2^k - 3^a) = carry n k`;
* `cycle_lt_pow`   : if moreover `n < 2^k` then `n < 3^a`.

The first is where the sign of the `+1` enters: for the map `3x - 1` the inequality is
reversed, and that map has cycles.  All three are classical (Böhm–Sontacchi, Crandall).
Nothing here bears on whether the Collatz conjecture is true.
-/

namespace Collatz

theorem cycle_pow_lt (n k : ℕ) (hn : 0 < n) (hk : 1 ≤ k) (hc : T^[k] n = n) :
    3 ^ (oddCount n k) < 2 ^ k := by
  have hle : 3 ^ (oddCount n k) ≤ 2 ^ k := by
    by_contra h
    have := ballot_above n k hn (not_le.mp h)
    omega
  have hne : 3 ^ (oddCount n k) ≠ 2 ^ k := by
    intro h
    have h3 := three_pow_mod_two (oddCount n k)
    have h2 : 2 ^ k % 2 = 0 := by
      obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
      rw [pow_succ]; omega
    omega
  exact lt_of_le_of_ne hle hne

theorem cycle_eq (n k : ℕ) (hc : T^[k] n = n) :
    n * (2 ^ k - 3 ^ (oddCount n k)) = carry n k := by
  have ha := affine n k
  rw [hc] at ha
  rw [Nat.mul_sub, Nat.mul_comm n (2 ^ k), Nat.mul_comm n (3 ^ (oddCount n k))]
  omega

theorem cycle_lt_pow (n k : ℕ) (hk : n < 2 ^ k) (hc : T^[k] n = n) :
    n < 3 ^ (oddCount n k) := by
  have := iterate_lt_pow k n hk
  rwa [hc] at this

end Collatz

