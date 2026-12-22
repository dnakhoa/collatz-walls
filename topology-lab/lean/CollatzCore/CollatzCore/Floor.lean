import CollatzCore.Basic

/-!
# The floor identity (ledger Section 38, item 19)

For every `n` and `k`, with `a = oddCount n k` the number of odd steps among the first `k`:

* `iterate_lt_pow`  : if `r < 2^k` then `T^[k] r < 3^(oddCount r k)`;
* `floor_identity`  : `T^[k] n / 3^(oddCount n k) = n / 2^k`.

So `k` steps keep the high part `n / 2^k` and replace the low `k` binary digits by a number
below `3^a`.  Elementary, in the circle of Terras and Everett; it holds for every integer and
carries no information about a single orbit.  Nothing here bears on whether the Collatz
conjecture is true.
-/

namespace Collatz

theorem iterate_lt_pow (k : ℕ) : ∀ r, r < 2 ^ k → T^[k] r < 3 ^ (oddCount r k) := by
  induction k with
  | zero =>
    intro r hr
    have h0 : r = 0 := by simpa using hr
    subst h0
    simp [oddCount]
  | succ k ih =>
    intro r hr
    have hdecomp : r % 2 ^ k + 2 ^ k * (r / 2 ^ k) = r := Nat.mod_add_div r (2 ^ k)
    have hb : r / 2 ^ k ≤ 1 := by
      have : r / 2 ^ k < 2 := by
        apply Nat.div_lt_of_lt_mul
        rw [pow_succ] at hr
        exact hr
      omega
    have hr0 : r % 2 ^ k < 2 ^ k := Nat.mod_lt _ (by positivity)
    have hper := periodic (r % 2 ^ k) (r / 2 ^ k) k
    have hodd := oddCount_periodic (r % 2 ^ k) (r / 2 ^ k) k k le_rfl
    rw [hdecomp] at hper hodd
    have hih := ih (r % 2 ^ k) hr0
    rw [← hodd] at hih hper
    -- y = T^[k] r < 2 * 3^a
    have hmul : 3 ^ oddCount r k * (r / 2 ^ k) ≤ 3 ^ oddCount r k := by
      calc 3 ^ oddCount r k * (r / 2 ^ k) ≤ 3 ^ oddCount r k * 1 :=
            Nat.mul_le_mul_left _ hb
        _ = 3 ^ oddCount r k := by ring
    have hy : T^[k] r < 2 * 3 ^ oddCount r k := by omega
    have hstep : T^[k + 1] r = T (T^[k] r) := Function.iterate_succ_apply' T k r
    have hcount : oddCount r (k + 1) = oddCount r k + (T^[k] r) % 2 := rfl
    rw [hstep, hcount]
    rcases Nat.mod_two_eq_zero_or_one (T^[k] r) with h | h
    · have h2 := T_even h
      rw [h, Nat.add_zero]
      omega
    · have h2 := T_odd h
      rw [h, pow_succ]
      omega

theorem floor_identity (n k : ℕ) : T^[k] n / 3 ^ (oddCount n k) = n / 2 ^ k := by
  have hdecomp : n % 2 ^ k + 2 ^ k * (n / 2 ^ k) = n := Nat.mod_add_div n (2 ^ k)
  have hr0 : n % 2 ^ k < 2 ^ k := Nat.mod_lt _ (by positivity)
  have hper := periodic (n % 2 ^ k) (n / 2 ^ k) k
  have hodd := oddCount_periodic (n % 2 ^ k) (n / 2 ^ k) k k le_rfl
  rw [hdecomp] at hper hodd
  have hlt := iterate_lt_pow k (n % 2 ^ k) hr0
  rw [← hodd] at hlt hper
  have hpos : 0 < 3 ^ oddCount n k := by positivity
  rw [hper, Nat.add_mul_div_left _ _ hpos, Nat.div_eq_of_lt hlt, Nat.zero_add]

/-- A general upper bound without the carry: `T^k n < 3^a (n / 2^k + 1)`. -/
theorem iterate_lt_general (n k : ℕ) :
    T^[k] n < 3 ^ (oddCount n k) * (n / 2 ^ k + 1) := by
  have hpos : 0 < 3 ^ oddCount n k := by positivity
  have h := floor_identity n k
  have := Nat.lt_succ_self (T^[k] n / 3 ^ oddCount n k)
  rw [Nat.div_lt_iff_lt_mul hpos] at this
  rw [h] at this
  rw [Nat.mul_comm]
  exact this

/-- Descent from the bit length alone: if `3^a ≤ n < 2^k`, where `a` is the number of odd
steps among the first `k`, then `T^k n < n`. -/
theorem descends_of_lt_pow (n k : ℕ) (hk : n < 2 ^ k) (ha : 3 ^ (oddCount n k) ≤ n) :
    T^[k] n < n :=
  lt_of_lt_of_le (iterate_lt_pow k n hk) ha

end Collatz
