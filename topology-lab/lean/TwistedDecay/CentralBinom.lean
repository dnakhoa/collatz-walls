import Mathlib

/-!
# Two-sided bounds for the central binomial coefficient, in the integers

Needs only Mathlib. These are the elementary bounds behind "the law of the total valuation of `s`
letters has no atom above `1 / √s`, and has atoms of that size near its centre" (ledger Section 36,
Proposition 36.5 (d)):

* `centralBinom_sq_mul_le`: `C(2n, n) ^ 2 * (3 n + 1) ≤ 16 ^ n`, so `C(2n, n) ≤ 4 ^ n / √(3 n + 1)`;
* `sixteen_pow_le_mul_centralBinom_sq`: `16 ^ n ≤ 4 n * C(2n, n) ^ 2` for `n ≥ 1`, so
  `C(2n, n) ≥ 4 ^ n / (2 √n)`;
* `choose_sq_mul_le`: `C(n, k) ^ 2 * (n + 1) ≤ 4 ^ n` for every `k`, so `C(n, k) ≤ 2 ^ n / √(n + 1)`;
* `four_pow_le_middle`: `4 ^ n ≤ C(n, n / 2) ^ 2 * (2 n + 2)`;
* `exp_mul_middle_le_choose`: if `(n - 2 k) ^ 2 ≤ J n`, `k ≤ n / 2` and `n ≥ 16 J`, then
  `C(n, k) ≥ e ^ (-2 J) C(n, n / 2)` (the lower half of the local limit theorem, with a crude
  constant).

Both central bounds are proved by induction from `(n + 1) C(2n + 2, n + 1) = 2 (2n + 1) C(2n, n)`.
-/

namespace Collatz.Binom

open Nat

theorem centralBinom_sq_mul_le (n : ℕ) : centralBinom n ^ 2 * (3 * n + 1) ≤ 16 ^ n := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h := Nat.succ_mul_centralBinom_succ n
    have key : (n + 1) ^ 2 * (centralBinom (n + 1) ^ 2 * (3 * (n + 1) + 1)) ≤
        (n + 1) ^ 2 * 16 ^ (n + 1) := by
      have e : (n + 1) ^ 2 * (centralBinom (n + 1) ^ 2 * (3 * (n + 1) + 1)) =
          ((n + 1) * centralBinom (n + 1)) ^ 2 * (3 * n + 4) := by ring
      rw [e, h]
      have p : (2 * n + 1) ^ 2 * (3 * n + 4) ≤ 4 * (n + 1) ^ 2 * (3 * n + 1) := by
        nlinarith [Nat.zero_le n]
      calc (2 * (2 * n + 1) * centralBinom n) ^ 2 * (3 * n + 4)
          = 4 * centralBinom n ^ 2 * ((2 * n + 1) ^ 2 * (3 * n + 4)) := by ring
        _ ≤ 4 * centralBinom n ^ 2 * (4 * (n + 1) ^ 2 * (3 * n + 1)) := Nat.mul_le_mul_left _ p
        _ = 16 * (n + 1) ^ 2 * (centralBinom n ^ 2 * (3 * n + 1)) := by ring
        _ ≤ 16 * (n + 1) ^ 2 * 16 ^ n := Nat.mul_le_mul_left _ ih
        _ = (n + 1) ^ 2 * 16 ^ (n + 1) := by ring
    exact Nat.le_of_mul_le_mul_left key (by positivity)

theorem sixteen_pow_le_mul_centralBinom_sq (n : ℕ) (hn : 1 ≤ n) :
    16 ^ n ≤ 4 * n * centralBinom n ^ 2 := by
  induction n, hn using Nat.le_induction with
  | base => decide
  | succ n hn ih =>
    have h := Nat.succ_mul_centralBinom_succ n
    have key : ((n + 1) ^ 2 * n) * 16 ^ (n + 1) ≤
        ((n + 1) ^ 2 * n) * (4 * (n + 1) * centralBinom (n + 1) ^ 2) := by
      have e : ((n + 1) ^ 2 * n) * (4 * (n + 1) * centralBinom (n + 1) ^ 2) =
          4 * (n + 1) * n * ((n + 1) * centralBinom (n + 1)) ^ 2 := by ring
      rw [e, h]
      have p : 4 * n * (n + 1) * n ≤ (2 * n + 1) ^ 2 * n := by nlinarith [Nat.zero_le n]
      calc ((n + 1) ^ 2 * n) * 16 ^ (n + 1) = 16 * (n + 1) ^ 2 * n * 16 ^ n := by ring
        _ ≤ 16 * (n + 1) ^ 2 * n * (4 * n * centralBinom n ^ 2) := Nat.mul_le_mul_left _ ih
        _ = 16 * (n + 1) * centralBinom n ^ 2 * (4 * n * (n + 1) * n) := by ring
        _ ≤ 16 * (n + 1) * centralBinom n ^ 2 * ((2 * n + 1) ^ 2 * n) := Nat.mul_le_mul_left _ p
        _ = 4 * (n + 1) * n * (2 * (2 * n + 1) * centralBinom n) ^ 2 := by ring
    exact Nat.le_of_mul_le_mul_left key (by positivity)

/-- The middle coefficient of an odd row is half the next central coefficient. -/
theorem two_mul_choose_odd_middle (j : ℕ) :
    2 * (2 * j + 1).choose j = centralBinom (j + 1) := by
  rw [Nat.centralBinom_eq_two_mul_choose, show 2 * (j + 1) = (2 * j + 1) + 1 by ring,
    Nat.choose_succ_succ', Nat.choose_symm_half]
  ring

/-- No binomial coefficient of row `n` exceeds `2 ^ n / √(n + 1)`. -/
theorem choose_sq_mul_le (n k : ℕ) : n.choose k ^ 2 * (n + 1) ≤ 4 ^ n := by
  have hmid : n.choose k ≤ n.choose (n / 2) := Nat.choose_le_middle k n
  have hsq : n.choose k ^ 2 * (n + 1) ≤ n.choose (n / 2) ^ 2 * (n + 1) :=
    Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hmid 2)
  refine le_trans hsq ?_
  obtain ⟨j, rfl | rfl⟩ := Nat.even_or_odd' n
  · have h := centralBinom_sq_mul_le j
    have e : (2 * j) / 2 = j := by omega
    rw [e, ← Nat.centralBinom_eq_two_mul_choose]
    calc centralBinom j ^ 2 * (2 * j + 1)
        ≤ centralBinom j ^ 2 * (3 * j + 1) := Nat.mul_le_mul_left _ (by omega)
      _ ≤ 16 ^ j := h
      _ = 4 ^ (2 * j) := by
          rw [pow_mul]
          norm_num
  · have h := centralBinom_sq_mul_le (j + 1)
    have e : (2 * j + 1) / 2 = j := by omega
    rw [e]
    rw [← two_mul_choose_odd_middle] at h
    have h' : 4 * ((2 * j + 1).choose j ^ 2 * (2 * j + 1 + 1)) ≤ 4 * 4 ^ (2 * j + 1) := by
      calc 4 * ((2 * j + 1).choose j ^ 2 * (2 * j + 1 + 1))
          ≤ 4 * ((2 * j + 1).choose j ^ 2 * (3 * (j + 1) + 1)) := by
            apply Nat.mul_le_mul_left
            apply Nat.mul_le_mul_left
            omega
        _ = (2 * (2 * j + 1).choose j) ^ 2 * (3 * (j + 1) + 1) := by ring
        _ ≤ 16 ^ (j + 1) := h
        _ = 4 * 4 ^ (2 * j + 1) := by
            rw [show (16 : ℕ) = 4 ^ 2 by norm_num, ← pow_mul]
            ring
    exact Nat.le_of_mul_le_mul_left h' (by norm_num)

/-- The middle coefficient of row `n` is at least `2 ^ n / √(2 n + 2)`. -/
theorem four_pow_le_middle (n : ℕ) : 4 ^ n ≤ n.choose (n / 2) ^ 2 * (2 * n + 2) := by
  obtain ⟨j, rfl | rfl⟩ := Nat.even_or_odd' n
  · have e : (2 * j) / 2 = j := by omega
    rw [e, ← Nat.centralBinom_eq_two_mul_choose]
    rcases Nat.eq_zero_or_pos j with rfl | hj
    · simp
    · have h := sixteen_pow_le_mul_centralBinom_sq j hj
      have h0 := Nat.zero_le (centralBinom j ^ 2)
      calc 4 ^ (2 * j) = 16 ^ j := by
            rw [pow_mul]
            norm_num
        _ ≤ 4 * j * centralBinom j ^ 2 := h
        _ ≤ centralBinom j ^ 2 * (2 * (2 * j) + 2) := by nlinarith
  · have e : (2 * j + 1) / 2 = j := by omega
    rw [e]
    have h := sixteen_pow_le_mul_centralBinom_sq (j + 1) (by omega)
    rw [← two_mul_choose_odd_middle] at h
    have h4 : 4 * 4 ^ (2 * j + 1) ≤
        4 * ((2 * j + 1).choose j ^ 2 * (2 * (2 * j + 1) + 2)) := by
      calc 4 * 4 ^ (2 * j + 1) = 16 ^ (j + 1) := by
            rw [show (16 : ℕ) = 4 ^ 2 by norm_num, ← pow_mul]
            ring
        _ ≤ 4 * (j + 1) * (2 * (2 * j + 1).choose j) ^ 2 := h
        _ = 4 * ((2 * j + 1).choose j ^ 2 * (2 * (2 * j + 1) + 2)) := by ring
    exact Nat.le_of_mul_le_mul_left h4 (by norm_num)

/-- Near the middle of row `n` the coefficients are comparable with the middle one: if
`(n - 2 k) ^ 2 ≤ J n` (and `n ≥ 16 J`), then `C(n, k) ≥ e ^ (-2 J) C(n, n / 2)`. -/
theorem exp_mul_middle_le_choose (n k J : ℕ) (hk : k ≤ n / 2)
    (hJ : (n - 2 * k) ^ 2 ≤ J * n) (hn : 16 * J ≤ n) (hn0 : 0 < n) :
    Real.exp (-(2 * (J : ℝ))) * (n.choose (n / 2) : ℝ) ≤ (n.choose k : ℝ) := by
  have h2kN : 2 * k ≤ n := by omega
  have hnR : (0 : ℝ) < n := by exact_mod_cast hn0
  have h2k : (2 : ℝ) * k ≤ n := by exact_mod_cast h2kN
  obtain ⟨u, hu⟩ : ∃ u : ℝ, u = 2 * ((n : ℝ) - 2 * k) / n := ⟨_, rfl⟩
  have hun : u * (n : ℝ) = 2 * ((n : ℝ) - 2 * k) := by
    rw [hu]
    exact div_mul_cancel₀ _ hnR.ne'
  have hu0 : 0 ≤ u := by
    rw [hu]
    apply div_nonneg _ hnR.le
    linarith
  have hJR : ((n : ℝ) - 2 * k) ^ 2 ≤ J * n := by
    have hc : ((n - 2 * k : ℕ) : ℝ) = (n : ℝ) - 2 * k := by
      rw [Nat.cast_sub h2kN]
      push_cast
      ring
    rw [← hc]
    exact_mod_cast hJ
  have hquarter : (n : ℝ) - 2 * k ≤ n / 4 := by
    have h16 : (16 : ℝ) * J ≤ n := by exact_mod_cast hn
    by_contra hcon
    push_neg at hcon
    nlinarith
  have hu_half : u ≤ 1 / 2 := by
    rw [hu, div_le_iff₀ hnR]
    linarith
  have hstep1 : Real.exp (-(2 * u)) ≤ 1 - u := by
    have h1 : 1 + 2 * u ≤ Real.exp (2 * u) := by linarith [Real.add_one_le_exp (2 * u)]
    have h2 : 1 ≤ Real.exp (2 * u) * (1 - u) := by
      have h3 : (1 + 2 * u) * (1 - u) ≤ Real.exp (2 * u) * (1 - u) :=
        mul_le_mul_of_nonneg_right h1 (by linarith)
      nlinarith
    have hone : Real.exp (-(2 * u)) * Real.exp (2 * u) = 1 := by
      rw [← Real.exp_add]
      simp
    calc Real.exp (-(2 * u)) = Real.exp (-(2 * u)) * 1 := (mul_one _).symm
      _ ≤ Real.exp (-(2 * u)) * (Real.exp (2 * u) * (1 - u)) :=
          mul_le_mul_of_nonneg_left h2 (Real.exp_pos _).le
      _ = (Real.exp (-(2 * u)) * Real.exp (2 * u)) * (1 - u) := by ring
      _ = 1 - u := by rw [hone, one_mul]
  have h1u : 0 ≤ 1 - u := by linarith
  have hind : ∀ t : ℕ, t ≤ n / 2 - k →
      (1 - u) ^ t * (n.choose (n / 2) : ℝ) ≤ (n.choose (n / 2 - t) : ℝ) := by
    intro t
    induction t with
    | zero =>
      intro _
      simp
    | succ t ih =>
      intro ht
      have ih' := ih (by omega)
      obtain ⟨j, hj⟩ : ∃ j : ℕ, j = n / 2 - t := ⟨_, rfl⟩
      rw [← hj] at ih'
      have hj1 : k + 1 ≤ j := by omega
      have hrec : n.choose (j - 1) * (n - (j - 1)) = n.choose j * j := by
        have h := Nat.choose_succ_right_eq n (j - 1)
        rw [show j - 1 + 1 = j by omega] at h
        exact h.symm
      have e1 : n / 2 - (t + 1) = j - 1 := by omega
      rw [e1, pow_succ]
      have hposN : 0 < n - (j - 1) := by omega
      have hpos : (0 : ℝ) < ((n - (j - 1) : ℕ) : ℝ) := by exact_mod_cast hposN
      have hrecR : (n.choose (j - 1) : ℝ) * ((n - (j - 1) : ℕ) : ℝ) = (n.choose j : ℝ) * j := by
        exact_mod_cast hrec
      have hfrac : (1 - u) * ((n - (j - 1) : ℕ) : ℝ) ≤ (j : ℝ) := by
        have hle : ((n - (j - 1) : ℕ) : ℝ) ≤ (n : ℝ) - k := by
          have h1 : n - (j - 1) ≤ n - k := by omega
          have hk' : k ≤ n := by omega
          have h2 : ((n - (j - 1) : ℕ) : ℝ) ≤ ((n - k : ℕ) : ℝ) := by exact_mod_cast h1
          rwa [Nat.cast_sub hk'] at h2
        have hk2 : 0 ≤ (n : ℝ) - k - n / 2 := by linarith
        have hprod := mul_nonneg hu0 hk2
        have hkj : (k : ℝ) + 1 ≤ j := by exact_mod_cast hj1
        calc (1 - u) * ((n - (j - 1) : ℕ) : ℝ) ≤ (1 - u) * ((n : ℝ) - k) :=
              mul_le_mul_of_nonneg_left hle h1u
          _ = ((n : ℝ) - k) - u * ((n : ℝ) - k) := by ring
          _ ≤ k := by nlinarith
          _ ≤ j := by linarith
      have hCj : (1 - u) * (n.choose j : ℝ) ≤ (n.choose (j - 1) : ℝ) := by
        have hcj : (0 : ℝ) ≤ (n.choose j : ℝ) := Nat.cast_nonneg _
        have hm : (1 - u) * (n.choose j : ℝ) * ((n - (j - 1) : ℕ) : ℝ) ≤
            (n.choose (j - 1) : ℝ) * ((n - (j - 1) : ℕ) : ℝ) := by
          rw [hrecR]
          calc (1 - u) * (n.choose j : ℝ) * ((n - (j - 1) : ℕ) : ℝ)
              = (n.choose j : ℝ) * ((1 - u) * ((n - (j - 1) : ℕ) : ℝ)) := by ring
            _ ≤ (n.choose j : ℝ) * j := mul_le_mul_of_nonneg_left hfrac hcj
        exact le_of_mul_le_mul_right hm hpos
      calc (1 - u) ^ t * (1 - u) * (n.choose (n / 2) : ℝ)
          = (1 - u) * ((1 - u) ^ t * (n.choose (n / 2) : ℝ)) := by ring
        _ ≤ (1 - u) * (n.choose j : ℝ) := mul_le_mul_of_nonneg_left ih' h1u
        _ ≤ (n.choose (j - 1) : ℝ) := hCj
  have hfin := hind (n / 2 - k) le_rfl
  rw [show n / 2 - (n / 2 - k) = k by omega] at hfin
  have hexp : Real.exp (-(2 * (J : ℝ))) ≤ (1 - u) ^ (n / 2 - k) := by
    have h1 : Real.exp (-(2 * u)) ^ (n / 2 - k) ≤ (1 - u) ^ (n / 2 - k) :=
      pow_le_pow_left₀ (Real.exp_pos _).le hstep1 _
    have h2 : Real.exp (((n / 2 - k : ℕ) : ℝ) * (-(2 * u))) =
        Real.exp (-(2 * u)) ^ (n / 2 - k) := Real.exp_nat_mul _ _
    have hδ : ((n / 2 - k : ℕ) : ℝ) ≤ ((n : ℝ) - 2 * k) / 2 := by
      have h3 : 2 * (n / 2 - k) ≤ n - 2 * k := by omega
      have h4 : ((2 * (n / 2 - k) : ℕ) : ℝ) ≤ ((n - 2 * k : ℕ) : ℝ) := by exact_mod_cast h3
      rw [Nat.cast_sub h2kN] at h4
      push_cast at h4
      linarith
    have huδ : ((n / 2 - k : ℕ) : ℝ) * u ≤ J := by
      calc ((n / 2 - k : ℕ) : ℝ) * u ≤ (((n : ℝ) - 2 * k) / 2) * u :=
            mul_le_mul_of_nonneg_right hδ hu0
        _ = ((n : ℝ) - 2 * k) ^ 2 / n := by
            rw [hu]
            ring
        _ ≤ J := by
            rw [div_le_iff₀ hnR]
            exact hJR
    calc Real.exp (-(2 * (J : ℝ)))
        ≤ Real.exp (((n / 2 - k : ℕ) : ℝ) * (-(2 * u))) := by
          apply Real.exp_le_exp.mpr
          nlinarith
      _ = Real.exp (-(2 * u)) ^ (n / 2 - k) := h2
      _ ≤ (1 - u) ^ (n / 2 - k) := h1
  calc Real.exp (-(2 * (J : ℝ))) * (n.choose (n / 2) : ℝ)
      ≤ (1 - u) ^ (n / 2 - k) * (n.choose (n / 2) : ℝ) :=
        mul_le_mul_of_nonneg_right hexp (Nat.cast_nonneg _)
    _ ≤ (n.choose k : ℝ) := hfin

end Collatz.Binom
