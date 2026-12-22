import Mathlib.Tactic

/-!
# Class locks in the backward tree (ledger Section 33, item 5)

Nodes of the Krasikov–Lagarias tree are residues `m ≡ 2 (mod 3)`; their class is `m mod 9 ∈ {2, 5, 8}`.
A class-5 node has no child of its own; its chain point `4m` (class 2) has the child `(16m - 2)/3` and
`16m` (class 8) has the child `(32m - 1)/3`.

* `child_rel`     : the two children are `c₁` and `2 c₁ + 1`.
* `child_classes` : their classes are `(2,5)`, `(5,2)` or `(8,8)`; in particular never both 5.
* `chain_class`   : along the chain `m → 4m` the classes cycle `5 → 2 → 8 → 5`.
* `digit_shift`   : changing the root by `t · 3^(d+1)` moves a depth-`d` node with `J` halvings by
                    `3 t 2^J`, which is `3t` modulo 9 for even `J` and `-3t` for odd `J`.
-/

namespace Collatz.Lock

theorem child_rel (m : ℤ) (h : m % 9 = 5) :
    (16 * m - 2) % 3 = 0 ∧ (32 * m - 1) % 3 = 0 ∧
      (32 * m - 1) / 3 = 2 * ((16 * m - 2) / 3) + 1 := by
  omega

theorem child_classes (m : ℤ) (h : m % 9 = 5) :
    ((16 * m - 2) / 3 % 9 = 2 ∧ (32 * m - 1) / 3 % 9 = 5) ∨
    ((16 * m - 2) / 3 % 9 = 5 ∧ (32 * m - 1) / 3 % 9 = 2) ∨
    ((16 * m - 2) / 3 % 9 = 8 ∧ (32 * m - 1) / 3 % 9 = 8) := by
  omega

theorem not_both_thin (m : ℤ) (h : m % 9 = 5) :
    ¬ ((16 * m - 2) / 3 % 9 = 5 ∧ (32 * m - 1) / 3 % 9 = 5) := by
  omega

theorem chain_class (m : ℤ) :
    (m % 9 = 5 → 4 * m % 9 = 2) ∧ (m % 9 = 2 → 4 * m % 9 = 8) ∧ (m % 9 = 8 → 4 * m % 9 = 5) := by
  omega

theorem three_mul_two_pow (J : ℕ) :
    (3 * 2 ^ J : ℤ) % 9 = if Even J then 3 else 6 := by
  induction J with
  | zero => simp
  | succ n ih =>
    have h2 : (3 * 2 ^ (n + 1) : ℤ) = 2 * (3 * 2 ^ n) := by ring
    rw [h2]
    have hpar : Even (n + 1) ↔ ¬ Even n := Nat.even_add_one
    by_cases hn : Even n
    · have h1 : ¬ Even (n + 1) := by rw [hpar]; exact not_not.mpr hn
      simp only [hn, h1, ↓reduceIte] at ih ⊢
      omega
    · have h1 : Even (n + 1) := hpar.mpr hn
      simp only [hn, h1, ↓reduceIte] at ih ⊢
      omega

/-- The arithmetic behind `node_class_shift`: adding `t * (3 * 2 ^ J)` moves a residue by `±3t`
modulo 9, the sign being the parity of `J`.  (On its own this says nothing about tree nodes.) -/
theorem digit_shift (x t : ℤ) (J : ℕ) :
    (x + t * (3 * 2 ^ J)) % 9 = if Even J then (x + 3 * t) % 9 else (x - 3 * t) % 9 := by
  have h := three_mul_two_pow J
  by_cases hJ : Even J
  · simp only [hJ, ↓reduceIte] at h ⊢
    obtain ⟨q, hq⟩ : ∃ q : ℤ, (3 * 2 ^ J : ℤ) = 9 * q + 3 := ⟨(3 * 2 ^ J) / 9, by omega⟩
    rw [hq]
    have e : x + t * (9 * q + 3) = (x + 3 * t) + 9 * (t * q) := by ring
    rw [e, Int.add_mul_emod_self_left]
  · simp only [hJ, ↓reduceIte] at h ⊢
    obtain ⟨q, hq⟩ : ∃ q : ℤ, (3 * 2 ^ J : ℤ) = 9 * q + 6 := ⟨(3 * 2 ^ J) / 9, by omega⟩
    rw [hq]
    have e : x + t * (9 * q + 6) = (x - 3 * t) + 9 * (t * q + t) := by ring
    rw [e, Int.add_mul_emod_self_left]

/-- A node of the backward tree at depth `d` with `J` halvings is `x` with `3 ^ d * x = 2 ^ J * a - C`
(`a` the root, `C` the offset of its path).  Changing the root by `t * 3 ^ (d + 1)` along the same
path moves the node by `3 * 2 ^ J * t`. -/
theorem node_shift {a x x' C t : ℤ} {d J : ℕ}
    (h : 3 ^ d * x = 2 ^ J * a - C) (h' : 3 ^ d * x' = 2 ^ J * (a + t * 3 ^ (d + 1)) - C) :
    x' = x + t * (3 * 2 ^ J) := by
  have h3 : (3 : ℤ) ^ d ≠ 0 := pow_ne_zero d (by norm_num)
  have e : (3 : ℤ) ^ d * x' = 3 ^ d * (x + t * (3 * 2 ^ J)) := by
    rw [h', mul_add (3 ^ d : ℤ) x, h, pow_succ]; ring
  exact mul_left_cancel₀ h3 e

/-- One ternary digit of the root moves the class modulo 9 of a node on a fixed path by `±3t`, the
sign being the parity of the node's number of halvings.  (That the path itself, to depth `d`, depends
only on the root modulo `3 ^ (d + 1)` is not formalised here.) -/
theorem node_class_shift {a x x' C t : ℤ} {d J : ℕ}
    (h : 3 ^ d * x = 2 ^ J * a - C) (h' : 3 ^ d * x' = 2 ^ J * (a + t * 3 ^ (d + 1)) - C) :
    x' % 9 = if Even J then (x + 3 * t) % 9 else (x - 3 * t) % 9 := by
  rw [node_shift h h']; exact digit_shift x t J

/-! ### Arithmetic used in the ledger's Section 34 -/

/-- Local to global: if `2M ≡ 3b + 1` modulo `3 ^ (k + 1)` with `b ≡ 2 (mod 3)` and `k ≥ 1`, then `M` is
of class 8 and its child `(2M - 1)/3` is congruent to `b` modulo `3 ^ k`. -/
theorem child_hits {M b c q : ℤ} {k : ℕ} (hk : 1 ≤ k) (hb : b % 3 = 2)
    (h : 2 * M = 3 * b + 1 + 3 ^ (k + 1) * q) (hc : 3 * c = 2 * M - 1) :
    c = b + 3 ^ k * q ∧ M % 9 = 8 := by
  obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
  have e1 : (3 : ℤ) ^ (j + 1 + 1) * q = 9 * (3 ^ j * q) := by ring
  have e2 : (3 : ℤ) ^ (j + 1) * q = 3 * (3 ^ j * q) := by ring
  rw [e1] at h
  rw [e2]
  generalize (3 : ℤ) ^ j * q = z at h ⊢
  constructor <;> omega

/-- The diagonal term of the second moment has coefficient exactly 1 (the `L²` threshold). -/
theorem diag_coeff : (16 / 15 : ℚ) * ((1 / 3) * ((3 / 2) ^ 2 + (3 / 4) ^ 2)) = 1 := by norm_num

/-- The constant `2/7` of the cross term: the sums of `4 ^ (-d)` over `d ≡ 1, 2, 0 (mod 3)`, `d ≥ 1`,
are `16/63`, `4/63`, `1/63`, and the classes of `M, 4M, 16M` cycle `2 → 8 → 5`. -/
theorem cross_const :
    (32 / 15 : ℚ) * ((1 / 3) * ((3 / 4) * ((3 / 2) * (16 / 63) + (3 / 4) * (1 / 63))
      + (3 / 2) * ((3 / 4) * (4 / 63) + (3 / 2) * (1 / 63)))) = 2 / 7 := by norm_num

/-- The transfer operator preserves the mean: `(4/3) * (1/3) * (3/4 + 3/2) = 1`. -/
theorem mean_coeff : (4 / 3 : ℚ) * ((1 / 3) * (3 / 4 + 3 / 2)) = 1 := by norm_num

/-! ### The sibling map `S x = 4x + 1` (Section 34, Proposition 34.E) and the lift constants (item 9) -/

/-- `x` and `4x + 1` have the same image under every Syracuse step. -/
theorem sibling_step (x : ℤ) : 3 * (4 * x + 1) + 1 = 4 * (3 * x + 1) := by ring

/-- `S` is multiplication by 4 in the variable `3x + 1`. -/
theorem sibling_iterate (k : ℕ) (x : ℤ) :
    3 * ((fun y : ℤ => 4 * y + 1)^[k] x) + 1 = 4 ^ k * (3 * x + 1) := by
  induction k generalizing x with
  | zero => simp
  | succ n ih =>
    have h := ih (4 * x + 1)
    rw [Function.iterate_succ_apply]
    show 3 * ((fun y : ℤ => 4 * y + 1)^[n] (4 * x + 1)) + 1 = 4 ^ (n + 1) * (3 * x + 1)
    rw [h]; ring

/-- The composition behind the sibling identity: if `z = (3x + 1)/2^b` and `y = (2^a z - 1)/3` with
`a = b + 2k`, then `y = S^k x`. -/
theorem sibling_compose {x y z : ℤ} {a b k : ℕ} (hab : a = b + 2 * k)
    (hz : 2 ^ b * z = 3 * x + 1) (hy : 3 * y + 1 = 2 ^ a * z) :
    y = (fun t : ℤ => 4 * t + 1)^[k] x := by
  have e : (2 : ℤ) ^ (b + 2 * k) = 2 ^ b * 4 ^ k := by
    rw [pow_add, pow_mul]; norm_num
  have h1 : 3 * y + 1 = 4 ^ k * (3 * x + 1) := by
    rw [hy, hab, e, ← hz]; ring
  have h2 := sibling_iterate k x
  linarith

/-- The coefficient of `S^k`: the sum over `b ≥ 1` of `3 · 4^(-b)` is 1 (partial sums). -/
theorem sibling_coeff (n : ℕ) :
    3 * ∑ b ∈ Finset.range n, (1 / 4 : ℚ) ^ (b + 1) = 1 - (1 / 4) ^ n := by
  induction n with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, mul_add, ih]; ring

/-- The pole: `-1` is of class 8 and is its own child `(2M - 1)/3`. -/
theorem pole_fixed : 3 * (-1 : ℤ) = 2 * (-1) - 1 ∧ (-1 : ℤ) % 9 = 8 := by decide

/-- `Z₁ - 1` on the classes 2, 5, 8 is `1/7, -5/7, 4/7`: mean 0 and mean square `2/7`. -/
theorem lift_values :
    (8 / 7 : ℚ) - 1 = 1 / 7 ∧ (2 / 7 : ℚ) - 1 = -5 / 7 ∧ (11 / 7 : ℚ) - 1 = 4 / 7 := by norm_num

theorem lift_mean : (1 / 7 : ℚ) + -5 / 7 + 4 / 7 = 0 := by norm_num

theorem lift_sq : ((1 / 7 : ℚ) ^ 2 + (-5 / 7) ^ 2 + (4 / 7) ^ 2) / 3 = 2 / 7 := by norm_num

/-- A residue at least `7/2` times the minimum cannot produce a new minimum: every lift is at least
`2/7` of it. -/
theorem heavy_lift {z m l : ℚ} (hz : 7 / 2 * m ≤ z) (hl : 2 / 7 * z ≤ l) : m ≤ l := by linarith

end Collatz.Lock
