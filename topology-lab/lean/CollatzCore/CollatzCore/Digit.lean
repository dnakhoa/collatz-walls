import CollatzCore.Basic
import Mathlib.Data.Nat.ModEq

/-!
# The digit identity (ledger Section 38, item 19, tenth look)

Let `k = oddCount n J` and `c = carry n J`, so `2^J * T^[J] n = 3^k * n + c`.  Let `X` represent
`c / 2^J` modulo `3^(k+a)`, and write `X = T^[J] n + 3^k * u`.  Then

* `digit_identity` : `n + 2^J * u ≡ 0 [MOD 3^a]`.

So the residue of `n` modulo `3^a` is, up to the unit `-2^J`, the block `u` of ternary digits
of `c / 2^J` in positions `k, …, k+a-1`.  Elementary.  Nothing here bears on whether the
Collatz conjecture is true.
-/

namespace Collatz

theorem digit_identity (n J a X u : ℕ)
    (hX : 2 ^ J * X ≡ carry n J [MOD 3 ^ (oddCount n J + a)])
    (hu : X = T^[J] n + 3 ^ (oddCount n J) * u) :
    n + 2 ^ J * u ≡ 0 [MOD 3 ^ a] := by
  have ha := affine n J
  have h1 : 3 ^ (oddCount n J) * (n + 2 ^ J * u) + carry n J
      ≡ 3 ^ (oddCount n J) * 0 + carry n J [MOD 3 ^ (oddCount n J) * 3 ^ a] := by
    rw [← pow_add]
    have e : 3 ^ (oddCount n J) * (n + 2 ^ J * u) + carry n J = 2 ^ J * X := by
      rw [hu, Nat.mul_add (2 ^ J), ha]; ring
    rw [e]; simpa using hX
  have h2 := Nat.ModEq.add_right_cancel' (carry n J) h1
  exact Nat.ModEq.mul_left_cancel' (by positivity) h2

end Collatz

