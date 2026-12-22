import Mathlib

/-!
# A lower bound for the length of a cycle (classical; Eliahou 1993 in a simple form)

A cycle of the odd-step map through positive integers `x 0, …, x (K - 1)`, with
`3 * x i + 1 = 2 ^ v i * x (i + 1)` and `x K = x 0`, has total valuation `A = ∑ v i`. If every element
is at least `m`, then `3 ^ K < 2 ^ A` and `2 ^ A * m ^ K ≤ (3 * m + 1) ^ K`: the ratio `A / K` lies
between `log2 3` and `log2 (3 + 1 / m)`. Two neighbouring fractions `p / q < log2 3 < p' / q'`
(`p' * q = p * q' + 1`) with `p' / q'` above `log2 (3 + 1 / m)` then force `K ≥ q + q'`.

Everything is a statement about natural numbers. The hypothesis that every element of a cycle other
than the cycle of 1 exceeds a bound comes from the published computer verifications and is not
formalised here.
-/

namespace Collatz.CycleLength

open Finset

/-- The arithmetic core: `K = u * q' + v * q` with `u, v ≥ 1`. -/
theorem length_ge_of_ratio (K A m p q p' q' : ℕ)
    (h1 : 3 ^ K < 2 ^ A) (h2 : 2 ^ A * m ^ K ≤ (3 * m + 1) ^ K)
    (hlo : 2 ^ p < 3 ^ q) (hC : (3 * m + 1) ^ q' < 2 ^ p' * m ^ q')
    (hdet : p' * q = p * q' + 1) : q + q' ≤ K := by
  have hK : 1 ≤ K := by
    rcases Nat.eq_zero_or_pos K with h0 | h0
    · subst h0
      simp only [pow_zero, mul_one] at h1 h2
      omega
    · exact h0
  have hq : 1 ≤ q := by
    rcases Nat.eq_zero_or_pos q with h0 | h0
    · subst h0
      have : 0 < 2 ^ p := by positivity
      simp only [pow_zero] at hlo
      omega
    · exact h0
  -- (1) p * K < q * A
  have e1 : p * K < A * q := by
    have a1 : (2 ^ p) ^ K < (3 ^ q) ^ K := Nat.pow_lt_pow_left hlo (by omega)
    have a2 : (3 ^ K) ^ q < (2 ^ A) ^ q := Nat.pow_lt_pow_left h1 (by omega)
    have a3 : (2 : ℕ) ^ (p * K) < 2 ^ (A * q) := by
      calc (2 : ℕ) ^ (p * K) = (2 ^ p) ^ K := by rw [pow_mul]
        _ < (3 ^ q) ^ K := a1
        _ = (3 ^ K) ^ q := by rw [← pow_mul, ← pow_mul, Nat.mul_comm q K]
        _ < (2 ^ A) ^ q := a2
        _ = 2 ^ (A * q) := by rw [pow_mul]
    exact (Nat.pow_lt_pow_iff_right (by norm_num)).mp a3
  -- (2) A * q' < p' * K
  have e2 : A * q' < p' * K := by
    have b1 : (2 ^ A * m ^ K) ^ q' ≤ ((3 * m + 1) ^ K) ^ q' := Nat.pow_le_pow_left h2 _
    have b2 : ((3 * m + 1) ^ q') ^ K < (2 ^ p' * m ^ q') ^ K := Nat.pow_lt_pow_left hC (by omega)
    have b3 : 2 ^ (A * q') * m ^ (K * q') < 2 ^ (p' * K) * m ^ (K * q') := by
      calc 2 ^ (A * q') * m ^ (K * q') = (2 ^ A * m ^ K) ^ q' := by
            rw [mul_pow, ← pow_mul, ← pow_mul]
        _ ≤ ((3 * m + 1) ^ K) ^ q' := b1
        _ = ((3 * m + 1) ^ q') ^ K := by rw [← pow_mul, ← pow_mul, Nat.mul_comm K q']
        _ < (2 ^ p' * m ^ q') ^ K := b2
        _ = 2 ^ (p' * K) * m ^ (K * q') := by
            rw [mul_pow, ← pow_mul, ← pow_mul, Nat.mul_comm q' K]
    have b4 : (2 : ℕ) ^ (A * q') < 2 ^ (p' * K) :=
      Nat.lt_of_mul_lt_mul_right b3
    exact (Nat.pow_lt_pow_iff_right (by norm_num)).mp b4
  -- (3) combine with the determinant
  have f1 : (p * K + 1) * q' ≤ A * q * q' := Nat.mul_le_mul_right q' e1
  have f2 : (A * q' + 1) * q ≤ p' * K * q := Nat.mul_le_mul_right q e2
  have f3 : p' * K * q = (p * q' + 1) * K := by rw [← hdet]; ring
  clear h1 h2 hlo hC e1 e2
  rw [f3] at f2
  have g1 : (p * K + 1) * q' = p * K * q' + q' := by ring
  have g2 : (A * q' + 1) * q = A * q * q' + q := by ring
  have g3 : (p * q' + 1) * K = p * K * q' + K := by ring
  rw [g1] at f1
  rw [g2, g3] at f2
  omega

/-- Bernoulli in the form used: `(1 + 1 / t) ^ n ≤ 1 + 2 * n / t` when `2 * n ≤ t`. -/
theorem bernoulli_two (t : ℕ) : ∀ n : ℕ, 2 * n ≤ t → (t + 1) ^ n * t ≤ t ^ n * (t + 2 * n) := by
  intro n
  induction n with
  | zero => intro _; simp
  | succ n ih =>
    intro h
    have ih' := ih (by omega)
    have h2 : 2 * n ≤ t := by omega
    calc (t + 1) ^ (n + 1) * t = (t + 1) * ((t + 1) ^ n * t) := by ring
      _ ≤ (t + 1) * (t ^ n * (t + 2 * n)) := Nat.mul_le_mul_left _ ih'
      _ = t ^ n * (t * t + (2 * n + 1) * t + 2 * n) := by ring
      _ ≤ t ^ n * (t * t + (2 * n + 1) * t + t) := by
          apply Nat.mul_le_mul_left; omega
      _ = t ^ (n + 1) * (t + 2 * (n + 1)) := by ring

/-- The upper convergent clears `log2 (3 + 1 / m)`, from one inequality between large integers. -/
theorem upper_clear (m p' q' : ℕ) (hm : 0 < m) (h2q : 2 * q' ≤ 3 * m)
    (hup : 3 ^ q' * (3 * m + 2 * q') < 2 ^ p' * (3 * m)) :
    (3 * m + 1) ^ q' < 2 ^ p' * m ^ q' := by
  have hb := bernoulli_two (3 * m) q' h2q
  have h3 : (3 * m + 1) ^ q' * (3 * m) < 2 ^ p' * m ^ q' * (3 * m) := by
    calc (3 * m + 1) ^ q' * (3 * m) ≤ (3 * m) ^ q' * (3 * m + 2 * q') := hb
      _ = m ^ q' * (3 ^ q' * (3 * m + 2 * q')) := by rw [mul_pow]; ring
      _ < m ^ q' * (2 ^ p' * (3 * m)) := Nat.mul_lt_mul_of_pos_left hup (by positivity)
      _ = 2 ^ p' * m ^ q' * (3 * m) := by ring
  exact Nat.lt_of_mul_lt_mul_right h3

theorem prod_three_lt (x : ℕ → ℕ) : ∀ K : ℕ, (∀ i, i < K + 1 → 0 < x i) →
    ∏ i ∈ range (K + 1), 3 * x i < ∏ i ∈ range (K + 1), (3 * x i + 1) := by
  intro K
  induction K with
  | zero => intro _; simp
  | succ K ih =>
    intro h
    have ih' := ih (fun i hi => h i (by omega))
    have hx := h (K + 1) (by omega)
    rw [prod_range_succ, prod_range_succ (fun i => 3 * x i + 1)]
    calc (∏ i ∈ range (K + 1), 3 * x i) * (3 * x (K + 1))
        < (∏ i ∈ range (K + 1), (3 * x i + 1)) * (3 * x (K + 1)) :=
          Nat.mul_lt_mul_of_pos_right ih' (by omega)
      _ ≤ (∏ i ∈ range (K + 1), (3 * x i + 1)) * (3 * x (K + 1) + 1) :=
          Nat.mul_le_mul_left _ (by omega)

/-- A cycle of the odd-step map whose elements are all at least `m`. -/
structure Cycle (K m : ℕ) (x v : ℕ → ℕ) : Prop where
  step : ∀ i, i < K → 3 * x i + 1 = 2 ^ v i * x (i + 1)
  closed : x K = x 0
  large : ∀ i, i < K → m ≤ x i

theorem Cycle.three_pow_lt {K m : ℕ} {x v : ℕ → ℕ} (hm : 0 < m) (hK : 0 < K) (c : Cycle K m x v) :
    3 ^ K < 2 ^ (∑ i ∈ range K, v i) ∧
      2 ^ (∑ i ∈ range K, v i) * m ^ K ≤ (3 * m + 1) ^ K := by
  have hpos : ∀ i ∈ range K, 0 < x i := fun i hi => lt_of_lt_of_le hm (c.large i (mem_range.mp hi))
  have hP : 0 < ∏ i ∈ range K, x i := prod_pos hpos
  have hshift : ∏ i ∈ range K, x (i + 1) = ∏ i ∈ range K, x i := by
    have h1 := prod_range_succ (fun i => x i) K
    have h2 := prod_range_succ' (fun i => x i) K
    rw [h1, c.closed] at h2
    exact Nat.eq_of_mul_eq_mul_right (lt_of_lt_of_le hm (c.large 0 hK)) h2.symm
  have hprod : ∏ i ∈ range K, (3 * x i + 1) = 2 ^ (∑ i ∈ range K, v i) * ∏ i ∈ range K, x i := by
    rw [prod_congr rfl (fun i hi => c.step i (mem_range.mp hi)), prod_mul_distrib, prod_pow_eq_pow_sum,
      hshift]
  constructor
  · have hlt : ∏ i ∈ range K, 3 * x i < ∏ i ∈ range K, (3 * x i + 1) := by
      obtain ⟨K', rfl⟩ : ∃ K', K = K' + 1 := ⟨K - 1, by omega⟩
      exact prod_three_lt x K' (fun i hi => hpos i (mem_range.mpr hi))
    rw [prod_mul_distrib, prod_const, card_range, hprod] at hlt
    exact Nat.lt_of_mul_lt_mul_right hlt
  · have hstep : ∀ i ∈ range K, m * (3 * x i + 1) ≤ (3 * m + 1) * x i := fun i hi => by
      have hx := c.large i (mem_range.mp hi)
      calc m * (3 * x i + 1) = 3 * m * x i + m := by ring
        _ ≤ 3 * m * x i + x i := by omega
        _ = (3 * m + 1) * x i := by ring
    -- the lemma's name differs between Mathlib versions; both forms are tried
    have hle : ∏ i ∈ range K, m * (3 * x i + 1) ≤ ∏ i ∈ range K, (3 * m + 1) * x i := by
      first
        | exact prod_le_prod (fun i _ => Nat.zero_le _) hstep
        | exact prod_le_prod hstep
    rw [prod_mul_distrib, prod_mul_distrib, prod_const, prod_const, card_range, hprod] at hle
    have : 2 ^ (∑ i ∈ range K, v i) * m ^ K * ∏ i ∈ range K, x i
        ≤ (3 * m + 1) ^ K * ∏ i ∈ range K, x i := by
      calc 2 ^ (∑ i ∈ range K, v i) * m ^ K * ∏ i ∈ range K, x i
          = m ^ K * (2 ^ (∑ i ∈ range K, v i) * ∏ i ∈ range K, x i) := by ring
        _ ≤ (3 * m + 1) ^ K * ∏ i ∈ range K, x i := hle
    exact Nat.le_of_mul_le_mul_right this hP

/-- The length bound for a cycle, from two convergents. -/
theorem Cycle.length_ge {K m : ℕ} {x v : ℕ → ℕ} (hm : 0 < m) (hK : 0 < K) (c : Cycle K m x v)
    (p q p' q' : ℕ) (hlo : 2 ^ p < 3 ^ q) (h2q : 2 * q' ≤ 3 * m)
    (hup : 3 ^ q' * (3 * m + 2 * q') < 2 ^ p' * (3 * m)) (hdet : p' * q = p * q' + 1) :
    q + q' ≤ K := by
  obtain ⟨h1, h2⟩ := c.three_pow_lt hm hK
  exact length_ge_of_ratio K _ m p q p' q' h1 h2 hlo (upper_clear m p' q' hm h2q hup) hdet

/-! ## The numbers

The fractions `987777136 / 623217985 < log2 3 < 630138897 / 397573379` (the second is a convergent,
the first is the mediant of it and the convergent before), with the minimum `m = 2 ^ 71`. The two
inequalities are between integers of up to 988 million bits; the kernel evaluates them. The powers are
written with exponents below `2 ^ 24`, the size up to which the kernel computes a power in one step.
The next usable fraction needs integers beyond the kernel's default size limit for numerals. -/

theorem pow_split (b N a r e : ℕ) (h : e = N * a + r) : b ^ e = (b ^ N) ^ a * b ^ r := by
  subst h
  rw [pow_add, pow_mul]

theorem big_lo : (2 ^ 8388608) ^ 117 * 2 ^ 6310000 < (3 ^ 8388608) ^ 74 * 3 ^ 2460993 := by
  decide +kernel

theorem big_up :
    (3 ^ 8388608) ^ 47 * 3 ^ 3308803 * (3 * 2 ^ 71 + 2 * 397573379)
      < (2 ^ 8388608) ^ 75 * 2 ^ 993297 * (3 * 2 ^ 71) := by
  decide +kernel

theorem lower_fraction : 2 ^ 987777136 < 3 ^ 623217985 :=
  lt_of_eq_of_lt (pow_split 2 8388608 117 6310000 987777136 (by norm_num))
    (lt_of_lt_of_eq big_lo (pow_split 3 8388608 74 2460993 623217985 (by norm_num)).symm)

theorem upper_convergent :
    3 ^ 397573379 * (3 * 2 ^ 71 + 2 * 397573379) < 2 ^ 630138897 * (3 * 2 ^ 71) :=
  lt_of_eq_of_lt
    (congrArg (· * (3 * 2 ^ 71 + 2 * 397573379)) (pow_split 3 8388608 47 3308803 397573379 (by norm_num)))
    (lt_of_lt_of_eq big_up
      (congrArg (· * (3 * 2 ^ 71)) (pow_split 2 8388608 75 993297 630138897 (by norm_num))).symm)

/-- A cycle of the odd-step map of `3x + 1` through integers that are all at least `2 ^ 71` has at
least 1,020,791,364 odd elements. -/
theorem Cycle.length_ge_of_min {K : ℕ} {x v : ℕ → ℕ} (hK : 0 < K) (c : Cycle K (2 ^ 71) x v) :
    1020791364 ≤ K :=
  c.length_ge (by positivity) hK 987777136 623217985 630138897 397573379 lower_fraction
    (by norm_num) upper_convergent (by norm_num)

end Collatz.CycleLength
