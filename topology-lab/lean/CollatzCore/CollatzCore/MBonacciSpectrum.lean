/-!
Pure Lean 4 Core formalization for Stage 219:
The Infinite m-Bonacci Carry-Spectrum (beta_m^m * (2 - beta_m) = 1), Exact Cycle Sign-Flip Law,
and the Forced Trailing-Ones Carry Theorem (3x + 1).

Zero Mathlib, zero sorry, standard core axioms [propext, Quot.sound] only.
Compile directly with:
  lean topology-lab/lean/CollatzCore/CollatzCore/MBonacciSpectrum.lean
-/

namespace Collatz.MBonacciSpectrum

-- ---------------------------------------------------------------------------
-- Part 1: Universal m-Bonacci Polynomial & Sign-Flip Telescoping over Int
-- ---------------------------------------------------------------------------

/-- Prefix geometric sum `G_m(t) = ∑_{j < m} t^j`. -/
def geomSum (t : Int) : Nat → Int
  | 0 => 0
  | m + 1 => geomSum t m + t ^ m

/-- Exact geometric telescoping identity `(t - 1) * G_m(t) = t^m - 1`. -/
theorem geomSum_mul_sub_one (t : Int) : ∀ m : Nat, (t - 1) * geomSum t m = t ^ m - 1
  | 0 => by simp [geomSum]
  | m + 1 => by
      have ih := geomSum_mul_sub_one t m
      have hpow : t ^ (m + 1) = t * t ^ m := by rw [Int.pow_succ, Int.mul_comm]
      rw [geomSum, Int.mul_add, ih, hpow]
      have h1 : (t - 1) * t ^ m = t * t ^ m - t ^ m := by
        rw [Int.sub_mul t 1 (t ^ m), Int.one_mul]
      rw [h1]
      omega

/-- Exact m-Bonacci unit law: whenever `1 + (t - 2) * G_m(t) = 0`, we get `t^m * (t - 2) = -1`
for EVERY `m : Nat` without dividing by `t - 1`. -/
theorem mbonacci_unit_law (t : Int) (m : Nat)
    (hroot : 1 + (t - 2) * geomSum t m = 0) :
    t ^ m * (t - 2) = -1 := by
  have hmul : (t - 1) * (1 + (t - 2) * geomSum t m) = 0 := by
    rw [hroot, Int.mul_zero]
  have hcomm : (t - 1) * ((t - 2) * geomSum t m) = (t - 2) * ((t - 1) * geomSum t m) := by
    rw [← Int.mul_assoc, Int.mul_comm (t - 1) (t - 2), Int.mul_assoc]
  have hexp : (t - 1) * (1 + (t - 2) * geomSum t m) = t ^ m * (t - 2) + 1 := by
    rw [Int.mul_add, Int.mul_one, hcomm, geomSum_mul_sub_one t m]
    have hdm : (t - 2) * (t ^ m - 1) = (t - 2) * t ^ m - (t - 2) := by
      rw [Int.mul_sub (t - 2) (t ^ m) 1, Int.mul_one]
    have hcm : (t - 2) * t ^ m = t ^ m * (t - 2) := Int.mul_comm _ _
    rw [hdm, hcm]
    omega
  rw [hexp] at hmul
  omega

/-- Exact one-step m-Bonacci carry-drain relation removing the `+1` bias:
from `t^k * P_next = (t + 1) * P_cur + 1 + (t - 2) * C` and `C = G_m(t) + t^m * C_hi - C_miss`,
the `+1` bias collapses to `t^k * P_next = (t + 1) * P_cur - C_hi + (2 - t) * C_miss`. -/
theorem mbonacci_step_defect (t P_cur P_next C C_hi C_miss : Int) (k m : Nat)
    (hstep : t ^ k * P_next = (t + 1) * P_cur + 1 + (t - 2) * C)
    (hsplit : C = geomSum t m + t ^ m * C_hi - C_miss)
    (hroot : 1 + (t - 2) * geomSum t m = 0) :
    t ^ k * P_next = (t + 1) * P_cur - C_hi + (2 - t) * C_miss := by
  have hunit : (t - 2) * t ^ m = -1 := by
    rw [Int.mul_comm]
    exact mbonacci_unit_law t m hroot
  have hexp : (t - 2) * C = (t - 2) * geomSum t m + ((t - 2) * t ^ m) * C_hi - (t - 2) * C_miss := by
    rw [hsplit, Int.mul_sub, Int.mul_add, ← Int.mul_assoc]
  rw [hexp, hunit] at hstep
  have hneg : (-1 : Int) * C_hi = -C_hi := by omega
  have hflip : (2 - t) * C_miss = -((t - 2) * C_miss) := by
    have h1 : 2 - t = -(t - 2) := by omega
    rw [h1, Int.neg_mul]
  rw [hneg] at hstep
  omega

def sumK (k : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumK k n + k n

def carryHiSum (k : Nat → Nat) (C_hi : Nat → Int) (t : Int) : Nat → Int
  | 0 => 0
  | n + 1 => (t + 1) * carryHiSum k C_hi t n + t ^ (sumK k n) * C_hi n

def carryMissSum (k : Nat → Nat) (C_miss : Nat → Int) (t : Int) : Nat → Int
  | 0 => 0
  | n + 1 => (t + 1) * carryMissSum k C_miss t n + t ^ (sumK k n) * C_miss n

/-- Multi-step m-Bonacci telescoping identity:
`t^(sumK k n) * P n - (t + 1)^n * P 0 = (2 - t) * M_miss - K_hi`. -/
theorem mbonacci_cycle_telescope (P C_hi C_miss : Nat → Int) (k : Nat → Nat) (t : Int)
    (hstep : ∀ i : Nat, t ^ (k i) * P (i + 1) = (t + 1) * P i - C_hi i + (2 - t) * C_miss i) :
    ∀ n : Nat,
      t ^ (sumK k n) * P n - (t + 1) ^ n * P 0 =
        (2 - t) * carryMissSum k C_miss t n - carryHiSum k C_hi t n
  | 0 => by simp [sumK, carryMissSum, carryHiSum]
  | n + 1 => by
      have ih := mbonacci_cycle_telescope P C_hi C_miss k t hstep n
      have hi := hstep n
      have hsk : t ^ (sumK k (n + 1)) = t ^ (sumK k n) * t ^ (k n) := by
        simp [sumK, Int.pow_add]
      have hqp : (t + 1) ^ (n + 1) = (t + 1) * (t + 1) ^ n := by
        rw [Int.pow_succ, Int.mul_comm]
      have h1 : t ^ (sumK k n) * ((t + 1) * P n) = (t + 1) * (t ^ (sumK k n) * P n) :=
        Int.mul_left_comm _ _ _
      have h2 : t ^ (sumK k n) * ((2 - t) * C_miss n) = (2 - t) * (t ^ (sumK k n) * C_miss n) :=
        Int.mul_left_comm _ _ _
      have h3 : (t + 1) * ((2 - t) * carryMissSum k C_miss t n) =
          (2 - t) * ((t + 1) * carryMissSum k C_miss t n) :=
        Int.mul_left_comm _ _ _
      calc
        t ^ (sumK k (n + 1)) * P (n + 1) - (t + 1) ^ (n + 1) * P 0
            = t ^ (sumK k n) * (t ^ (k n) * P (n + 1)) - (t + 1) * ((t + 1) ^ n * P 0) := by
                rw [hsk, hqp, Int.mul_assoc, Int.mul_assoc]
        _   = t ^ (sumK k n) * ((t + 1) * P n - C_hi n + (2 - t) * C_miss n)
                - (t + 1) * ((t + 1) ^ n * P 0) := by
                rw [hi]
        _   = (t + 1) * (t ^ (sumK k n) * P n - (t + 1) ^ n * P 0)
                + (2 - t) * (t ^ (sumK k n) * C_miss n) - t ^ (sumK k n) * C_hi n := by
                rw [Int.mul_add, Int.mul_sub, Int.mul_sub, h1, h2]
                omega
        _   = (t + 1) * ((2 - t) * carryMissSum k C_miss t n - carryHiSum k C_hi t n)
                + (2 - t) * (t ^ (sumK k n) * C_miss n) - t ^ (sumK k n) * C_hi n := by
                rw [ih]
        _   = (2 - t) * carryMissSum k C_miss t (n + 1) - carryHiSum k C_hi t (n + 1) := by
                simp only [carryMissSum, carryHiSum, Int.mul_sub, Int.mul_add]
                rw [h3]
                omega

/-- Exact m-Bonacci Sign-Flip Inequality on any cycle `P n = P 0`:
whenever `t^(sumK k n) > (t + 1)^n` (`m > m*`), active carries must fall strictly below
missing carries: `K_hi < (2 - t) * M_miss`. -/
theorem mbonacci_cycle_sign_flip (P C_hi C_miss : Nat → Int) (k : Nat → Nat) (t : Int) (n : Nat)
    (hstep : ∀ i : Nat, t ^ (k i) * P (i + 1) = (t + 1) * P i - C_hi i + (2 - t) * C_miss i)
    (hcyc : P n = P 0)
    (hgt : 0 < (t ^ (sumK k n) - (t + 1) ^ n) * P 0) :
    carryHiSum k C_hi t n < (2 - t) * carryMissSum k C_miss t n := by
  have ht := mbonacci_cycle_telescope P C_hi C_miss k t hstep n
  rw [hcyc] at ht
  have hsub : (t ^ (sumK k n) - (t + 1) ^ n) * P 0 =
      t ^ (sumK k n) * P 0 - (t + 1) ^ n * P 0 := Int.sub_mul _ _ _
  rw [hsub, ht] at hgt
  omega

-- ---------------------------------------------------------------------------
-- Part 2: Forced Trailing-Ones Carry Law (Proving C_miss^{(3)} = 0 on k = 1)
-- ---------------------------------------------------------------------------

/-- Binary adder outgoing carry at step `j` starting from `(prev, curBit, cin)`. -/
def carryStep (prevBit curBit cin : Nat) : Nat :=
  (prevBit + curBit + cin) / 2

/-- `j`-th binary carry generated along `3*x + 1` starting from `(prev, cin)` at bit position `0`. -/
def carryAt (prev cin x : Nat) : Nat → Nat
  | 0 => carryStep prev (x % 2) cin
  | j + 1 => carryAt (x % 2) (carryStep prev (x % 2) cin) (x / 2) j

theorem ones_mod_pow_succ (s x : Nat) (h : x % 2 ^ (s + 1) = 2 ^ (s + 1) - 1) :
    x % 2 = 1 ∧ (x / 2) % 2 ^ s = 2 ^ s - 1 := by
  have hpow : 2 ^ (s + 1) = 2 * 2 ^ s := by rw [Nat.pow_succ, Nat.mul_comm]
  have hpos : 0 < 2 ^ s := Nat.pow_pos (by omega)
  have hm := Nat.div_add_mod x (2 ^ (s + 1))
  rw [h, hpow] at hm
  let q := x / (2 * 2 ^ s)
  let p := 2 ^ s
  have ha : 2 * p * q = 2 * (p * q) := Nat.mul_assoc 2 p q
  have hpair : x = 2 * (p * q + (p - 1)) + 1 := by
    change 2 * p * q + (2 * p - 1) = x at hm
    omega
  have hmod2 : x % 2 = 1 := by omega
  have hdiv2 : x / 2 = p * q + (p - 1) := by
    rw [hpair]
    omega
  have hmod_s : (x / 2) % 2 ^ s = 2 ^ s - 1 := by
    change (x / 2) % p = p - 1
    rw [hdiv2, Nat.mul_add_mod]
    exact Nat.mod_eq_of_lt (by omega)
  exact ⟨hmod2, hmod_s⟩

/-- Whenever `(prev = 1, cin = 1)` and the next `s` bits of `x` are all `1` (`x % 2^s = 2^s - 1`),
every carry `carryAt 1 1 x j` stays `1` for ALL `j ≤ s` (covering `s + 1` consecutive steps). -/
theorem carryAt_ones_stay_one : ∀ s x j : Nat,
    j ≤ s → x % 2 ^ s = 2 ^ s - 1 → carryAt 1 1 x j = 1
  | s, x, 0, _, _ => by
      simp [carryAt, carryStep]
      omega
  | 0, x, j + 1, hj, _ => by omega
  | s + 1, x, j + 1, hj, hmod => by
      have hsplit := ones_mod_pow_succ s x hmod
      have hcur1 : x % 2 = 1 := hsplit.1
      have hstep1 : carryStep 1 1 1 = 1 := by simp [carryStep]
      simp only [carryAt]
      rw [hcur1, hstep1]
      exact carryAt_ones_stay_one s (x / 2) j (by omega) hsplit.2

/-- Main Forced Trailing-Ones Theorem (`3x+1`): if `x = 2*y + 1` satisfies `v_2(x+1) ≥ s + 1`,
i.e., `y % 2^s = 2^s - 1`, then the first `s + 2` binary carries (`j = 0 .. s + 1`) are ALL `1`!
For `k = 1` climbing steps (`x ≡ 3 (mod 4)`, `s ≥ 1`), at least `3` carries `κ_0 = κ_1 = κ_2 = 1`
are forced, proving `C_miss^{(3)} = 0` at Tribonacci `m = 3`. -/
theorem forced_trailing_ones_carries (s y j : Nat)
    (hj : j ≤ s + 1) (hmod : y % 2 ^ s = 2 ^ s - 1) :
    carryAt 0 1 (2 * y + 1) j = 1 := by
  cases j with
  | zero =>
      have hm : (2 * y + 1) % 2 = 1 := by omega
      simp [carryAt, carryStep, hm]
  | succ j' =>
      have hm : (2 * y + 1) % 2 = 1 := by omega
      have hd : (2 * y + 1) / 2 = y := by omega
      have hst : carryStep 0 1 1 = 1 := by simp [carryStep]
      simp only [carryAt]
      rw [hm, hst, hd]
      exact carryAt_ones_stay_one s y j' (by omega) hmod

#print axioms geomSum_mul_sub_one
#print axioms mbonacci_unit_law
#print axioms mbonacci_step_defect
#print axioms mbonacci_cycle_telescope
#print axioms mbonacci_cycle_sign_flip
#print axioms carryAt_ones_stay_one
#print axioms forced_trailing_ones_carries

end Collatz.MBonacciSpectrum
