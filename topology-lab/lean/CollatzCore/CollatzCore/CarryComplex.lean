/-!
Pure Lean 4 Core formalization for Stage 217:
The Carry-Complex Ring lift t^k * P_{i+1} = (t + 1) * P_i + c + (t - 2) * C_i.

Zero Mathlib, zero sorry, standard core axioms [propext, Quot.sound] only.
Compile directly with:
  lean topology-lab/lean/CollatzCore/CollatzCore/CarryComplex.lean
-/

namespace Collatz.CarryComplex

/-- Sum of halving shifts `k_0 + ... + k_{n-1}`. -/
def sumK (k : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumK k n + k n

/-- Carry-complex cycle weight polynomial W_n(t) = ∑_{i < n} (t + 1)^(n - 1 - i) * t^(sumK k i). -/
def weightPoly (k : Nat → Nat) (t : Int) : Nat → Int
  | 0 => 0
  | n + 1 => (t + 1) * weightPoly k t n + t ^ (sumK k n)

/-- Aggregated carry polynomial K_n(t) = ∑_{i < n} (t + 1)^(n - 1 - i) * t^(sumK k i) * C_i. -/
def carrySumPoly (k : Nat → Nat) (C : Nat → Int) (t : Int) : Nat → Int
  | 0 => 0
  | n + 1 => (t + 1) * carrySumPoly k C t n + t ^ (sumK k n) * C n

/-- Specialization of the lifted step relation `t^k * P_next = (t + 1) * P_cur + c + (t - 2) * C`
at `t = 2` (recovering the exact Syracuse step `2^k * P_next = 3 * P_cur + c`) and at `t = 0`
(for `k ≥ 1`, recovering the carry-origin lock `2 * C = P_cur + c`). -/
theorem carry_step_eval (P_cur P_next c C : Int) (k : Nat)
    (h_two : (2 : Int) ^ k * P_next = ((2 : Int) + 1) * P_cur + c + ((2 : Int) - 2) * C) :
    (2 : Int) ^ k * P_next = 3 * P_cur + c := by
  omega

/-- At `t = 0` and `k ≥ 1`, the lifted step forces `2 * C = P_cur + c`. -/
theorem carry_at_zero (P_cur P_next c C : Int) (k : Nat) (hk : 1 ≤ k)
    (h_zero : (0 : Int) ^ k * P_next = ((0 : Int) + 1) * P_cur + c + ((0 : Int) - 2) * C) :
    2 * C = P_cur + c := by
  have hk_ne : k ≠ 0 := by omega
  have hpow : (0 : Int) ^ k = 0 := Int.zero_pow hk_ne
  rw [hpow] at h_zero
  omega

/-- Binary carry-origin parity separation for odd `P_cur = 1`:
`c = 1` forces `C = 1`, whereas `c = -1` forces `C = 0`. -/
theorem carry_zero_sign_split (C : Int) :
    (2 * C = 1 + 1 → C = 1) ∧ (2 * C = 1 + (-1) → C = 0) := by
  constructor <;> intro h <;> omega

/-- Exact multi-step telescoping identity over arbitrary evaluation point `t : Int`.
If every step satisfies `t^(k i) * P (i + 1) = (t + 1) * P i + c + (t - 2) * C i`, then
after `n` steps:
  `t^(sumK k n) * P n - (t + 1)^n * P 0 = c * W_n(t) + (t - 2) * K_n(t)`. -/
theorem carry_step_telescope (P C : Nat → Int) (k : Nat → Nat) (c t : Int)
    (hstep : ∀ i : Nat, t ^ (k i) * P (i + 1) = (t + 1) * P i + c + (t - 2) * C i) :
    ∀ n : Nat,
      t ^ (sumK k n) * P n - (t + 1) ^ n * P 0 =
        c * weightPoly k t n + (t - 2) * carrySumPoly k C t n
  | 0 => by
      simp [sumK, weightPoly, carrySumPoly]
  | n + 1 => by
      have ih := carry_step_telescope P C k c t hstep n
      have h_i := hstep n
      have hpow_k : t ^ (sumK k (n + 1)) = t ^ (sumK k n) * t ^ (k n) := by
        simp [sumK, Int.pow_add]
      have hpow_q : (t + 1) ^ (n + 1) = (t + 1) * (t + 1) ^ n := by
        rw [Int.pow_succ, Int.mul_comm]
      have hmul := congrArg (fun z : Int => t ^ (sumK k n) * z) h_i
      -- Expand t^(sumK k n) * (t^(k n) * P (n + 1)) = t^(sumK k (n + 1)) * P (n + 1)
      calc
        t ^ (sumK k (n + 1)) * P (n + 1) - (t + 1) ^ (n + 1) * P 0
            = t ^ (sumK k n) * (t ^ (k n) * P (n + 1)) - (t + 1) * ((t + 1) ^ n * P 0) := by
                rw [hpow_k, hpow_q, Int.mul_assoc, Int.mul_assoc]
        _   = t ^ (sumK k n) * ((t + 1) * P n + c + (t - 2) * C n) - (t + 1) * ((t + 1) ^ n * P 0) := by
                rw [h_i]
        _   = (t + 1) * (t ^ (sumK k n) * P n - (t + 1) ^ n * P 0)
                + c * t ^ (sumK k n) + (t - 2) * (t ^ (sumK k n) * C n) := by
                have h1 : t ^ (sumK k n) * ((t + 1) * P n) = (t + 1) * (t ^ (sumK k n) * P n) :=
                  Int.mul_left_comm _ _ _
                have h2 : t ^ (sumK k n) * c = c * t ^ (sumK k n) := Int.mul_comm _ _
                have h3 : t ^ (sumK k n) * ((t - 2) * C n) = (t - 2) * (t ^ (sumK k n) * C n) :=
                  Int.mul_left_comm _ _ _
                have hs1 : t ^ (sumK k n) * ((t + 1) * P n + c + (t - 2) * C n) =
                    (t + 1) * (t ^ (sumK k n) * P n) + c * t ^ (sumK k n) + (t - 2) * (t ^ (sumK k n) * C n) := by
                  simp only [Int.mul_add]
                  rw [h1, h2, h3]
                have hs2 : (t + 1) * (t ^ (sumK k n) * P n - (t + 1) ^ n * P 0) =
                    (t + 1) * (t ^ (sumK k n) * P n) - (t + 1) * ((t + 1) ^ n * P 0) :=
                  Int.mul_sub _ _ _
                rw [hs1, hs2]
                omega
        _   = (t + 1) * (c * weightPoly k t n + (t - 2) * carrySumPoly k C t n)
                + c * t ^ (sumK k n) + (t - 2) * (t ^ (sumK k n) * C n) := by
                rw [ih]
        _   = c * weightPoly k t (n + 1) + (t - 2) * carrySumPoly k C t (n + 1) := by
                have h4 : (t + 1) * (c * weightPoly k t n) = c * ((t + 1) * weightPoly k t n) :=
                  Int.mul_left_comm _ _ _
                have h5 : (t + 1) * ((t - 2) * carrySumPoly k C t n) =
                    (t - 2) * ((t + 1) * carrySumPoly k C t n) :=
                  Int.mul_left_comm _ _ _
                simp only [weightPoly, carrySumPoly, Int.mul_add]
                rw [h4, h5]
                omega

/-- Closed cycle specialization of `carry_step_telescope`: whenever `P n = P 0`,
`(t^(sumK k n) - (t + 1)^n) * P 0 = c * weightPoly k t n + (t - 2) * carrySumPoly k C t n`. -/
theorem carry_cycle_telescope (P C : Nat → Int) (k : Nat → Nat) (c t : Int) (n : Nat)
    (hstep : ∀ i : Nat, t ^ (k i) * P (i + 1) = (t + 1) * P i + c + (t - 2) * C i)
    (hcyc : P n = P 0) :
    (t ^ (sumK k n) - (t + 1) ^ n) * P 0 =
      c * weightPoly k t n + (t - 2) * carrySumPoly k C t n := by
  have htel := carry_step_telescope P C k c t hstep n
  rw [hcyc] at htel
  calc
    (t ^ (sumK k n) - (t + 1) ^ n) * P 0
        = t ^ (sumK k n) * P 0 - (t + 1) ^ n * P 0 := Int.sub_mul _ _ _
    _   = c * weightPoly k t n + (t - 2) * carrySumPoly k C t n := htel

/-- The Carry-Complex Ring annihilation law: at any element `t` satisfying `t^(sumK k n) = (t + 1)^n`,
the initial integer `P 0` drops out identically, forcing `(t - 2) * K_n(t) + c * W_n(t) = 0`. -/
theorem carry_complex_root_law (P C : Nat → Int) (k : Nat → Nat) (c t : Int) (n : Nat)
    (hstep : ∀ i : Nat, t ^ (k i) * P (i + 1) = (t + 1) * P i + c + (t - 2) * C i)
    (hcyc : P n = P 0)
    (hroot : t ^ (sumK k n) = (t + 1) ^ n) :
    (t - 2) * carrySumPoly k C t n + c * weightPoly k t n = 0 := by
  have h := carry_cycle_telescope P C k c t n hstep hcyc
  rw [hroot] at h
  omega

/-- Specializing `carry_cycle_telescope` at `t = 2` recovers the classical cycle denominator identity
`(2^(sumK k n) - 3^n) * P 0 = c * W_n(2)`. -/
theorem carry_cycle_at_two (P C : Nat → Int) (k : Nat → Nat) (c : Int) (n : Nat)
    (hstep : ∀ i : Nat, (2 : Int) ^ (k i) * P (i + 1) = (2 + 1) * P i + c + (2 - 2) * C i)
    (hcyc : P n = P 0) :
    ((2 : Int) ^ (sumK k n) - (3 : Int) ^ n) * P 0 = c * weightPoly k 2 n := by
  have h := carry_cycle_telescope P C k c 2 n hstep hcyc
  have h21 : ((2 : Int) + 1) ^ n = (3 : Int) ^ n := by rfl
  rw [h21] at h
  omega

#print axioms carry_step_eval
#print axioms carry_at_zero
#print axioms carry_zero_sign_split
#print axioms carry_step_telescope
#print axioms carry_cycle_telescope
#print axioms carry_complex_root_law
#print axioms carry_cycle_at_two

end Collatz.CarryComplex
