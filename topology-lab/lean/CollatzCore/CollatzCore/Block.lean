import Mathlib

/-!
Block identities behind the multi-block cycle lemmas (ledger Sections 21, 22 and 31).

A *block* of the map `T` starting at an odd `x` is `k` odd steps followed by `r` even steps:
`x + 1 = m * 2^k` with `m` odd, then `m * 3^k - 1 = 2^r * x'`.  Eliminating `m` gives the block equation

    3^k * (x + 1) = 2^(k + r) * x' + 2^k.

This file proves the telescoped forms for two and three consecutive blocks, and the size bound that the
height recursion `u' <= u + (log2 3 - 1) k - r + eps` is the logarithm of.
Nothing here is a statement about all integers: each lemma is an identity or an inequality between the
quantities of finitely many given blocks.
-/

namespace Collatz.Block

/-- The block equation follows from the two defining relations of a block. -/
theorem block_eq {x x' m : ℤ} {k r : ℕ} (h1 : x + 1 = m * 2 ^ k) (h2 : m * 3 ^ k - 1 = 2 ^ r * x') :
    3 ^ k * (x + 1) = 2 ^ (k + r) * x' + 2 ^ k := by
  rw [pow_add, h1]
  linear_combination (2 : ℤ) ^ k * h2

/-- Two consecutive blocks, telescoped. -/
theorem two_blocks {x0 x1 x2 : ℤ} {k0 r0 k1 r1 : ℕ}
    (h0 : 3 ^ k0 * (x0 + 1) = 2 ^ (k0 + r0) * x1 + 2 ^ k0)
    (h1 : 3 ^ k1 * (x1 + 1) = 2 ^ (k1 + r1) * x2 + 2 ^ k1) :
    2 ^ (k0 + r0 + (k1 + r1)) * x2 + 2 ^ (k0 + r0 + k1)
      = 3 ^ k1 * (3 ^ k0 * (x0 + 1) - 2 ^ k0 + 2 ^ (k0 + r0)) := by
  rw [pow_add (2 : ℤ) (k0 + r0) (k1 + r1), pow_add (2 : ℤ) (k0 + r0) k1]
  linear_combination (-(2 : ℤ) ^ (k0 + r0)) * h1 - (3 : ℤ) ^ k1 * h0

/-- Three consecutive blocks, telescoped. -/
theorem three_blocks {x0 x1 x2 x3 : ℤ} {k0 r0 k1 r1 k2 r2 : ℕ}
    (h0 : 3 ^ k0 * (x0 + 1) = 2 ^ (k0 + r0) * x1 + 2 ^ k0)
    (h1 : 3 ^ k1 * (x1 + 1) = 2 ^ (k1 + r1) * x2 + 2 ^ k1)
    (h2 : 3 ^ k2 * (x2 + 1) = 2 ^ (k2 + r2) * x3 + 2 ^ k2) :
    2 ^ (k0 + r0 + (k1 + r1) + (k2 + r2)) * x3 + 2 ^ (k0 + r0 + (k1 + r1) + k2)
      = 3 ^ k2 * (3 ^ k1 * (3 ^ k0 * (x0 + 1) - 2 ^ k0 + 2 ^ (k0 + r0))
          - 2 ^ (k0 + r0 + k1) + 2 ^ (k0 + r0 + (k1 + r1))) := by
  have h01 := two_blocks h0 h1
  rw [pow_add (2 : ℤ) (k0 + r0 + (k1 + r1)) (k2 + r2), pow_add (2 : ℤ) (k0 + r0 + (k1 + r1)) k2]
  linear_combination (-(2 : ℤ) ^ (k0 + r0 + (k1 + r1))) * h2 + (3 : ℤ) ^ k2 * h01

/-- Size bound for one block: `2^(k+r) (x' + 1) < 3^k (x + 1) + 2^(k+r)`.
Dividing by `2^(k+r) x'` gives `(x'+1)/(x+1) < (3^k / 2^(k+r)) (1 + 1/x') ...`, the multiplicative form of the
height recursion. -/
theorem block_size {x x' : ℤ} {k r : ℕ} (h : 3 ^ k * (x + 1) = 2 ^ (k + r) * x' + 2 ^ k) :
    2 ^ (k + r) * (x' + 1) < 3 ^ k * (x + 1) + 2 ^ (k + r) := by
  have hk : (0 : ℤ) < 2 ^ k := by positivity
  nlinarith [hk]

/-- The next start is below the previous one times `3^k / 2^(k+r)`: `2^(k+r) x' < 3^k (x + 1)`. -/
theorem block_lt {x x' : ℤ} {k r : ℕ} (h : 3 ^ k * (x + 1) = 2 ^ (k + r) * x' + 2 ^ k) :
    2 ^ (k + r) * x' < 3 ^ k * (x + 1) := by
  have hk : (0 : ℤ) < 2 ^ k := by positivity
  linarith

/-- Positivity is inherited: if a block ends at a positive `x'`, the block equation shows `x + 1 > 0`. -/
theorem block_pos {x x' : ℤ} {k r : ℕ} (h : 3 ^ k * (x + 1) = 2 ^ (k + r) * x' + 2 ^ k) (hx' : 0 ≤ x') :
    0 < x + 1 := by
  have hk : (0 : ℤ) < 2 ^ k := by positivity
  have h2 : (0 : ℤ) ≤ 2 ^ (k + r) * x' := mul_nonneg (by positivity) hx'
  have h3 : (0 : ℤ) < 3 ^ k := by positivity
  by_contra hneg
  have : 3 ^ k * (x + 1) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos h3.le (not_lt.mp hneg)
  linarith

/-- Two blocks, size form: the second start after two blocks satisfies
`2^(K + R) x2 < 3^(k1) (3^(k0) (x0 + 1) + 2^(k0 + r0))`, `K = k0 + k1`, `R = r0 + r1`.
The extra `2^(k0 + r0)` is the source of the additive error term in the height recursion. -/
theorem two_blocks_lt {x0 x1 x2 : ℤ} {k0 r0 k1 r1 : ℕ}
    (h0 : 3 ^ k0 * (x0 + 1) = 2 ^ (k0 + r0) * x1 + 2 ^ k0)
    (h1 : 3 ^ k1 * (x1 + 1) = 2 ^ (k1 + r1) * x2 + 2 ^ k1) :
    2 ^ (k0 + r0 + (k1 + r1)) * x2 < 3 ^ k1 * (3 ^ k0 * (x0 + 1) + 2 ^ (k0 + r0)) := by
  have h := two_blocks h0 h1
  have p : (0 : ℤ) < 2 ^ (k0 + r0 + k1) := by positivity
  have q : (0 : ℤ) < 3 ^ k1 * 2 ^ k0 := by positivity
  nlinarith [p, q]

end Collatz.Block
