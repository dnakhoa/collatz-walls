/-!
Pure Lean 4 Core formalization for Stage 218:
1. Theorem CC-1: Binary carry-automaton prefix (c_0 = c_1 = 1) and forbidden `101` law for `3x+1`.
2. Theorem CC-2: Exact Z[phi] Golden-Ratio Carry-Drain Ring and cycle telescoping:
     phi^k * P_next = phi^2 * P_cur - C_hat_x(phi),
     (phi^(2*n) - phi^(sumK k n)) * P_0 = K_hat_n.

Zero Mathlib, zero sorry, standard core axioms [propext, Quot.sound] only.
Compile directly with:
  lean topology-lab/lean/CollatzCore/CollatzCore/GoldenCarry.lean
-/

namespace Collatz.GoldenCarry

-- ---------------------------------------------------------------------------
-- Part 1: Theorem CC-1 (101-Forbidden Binary Carry Automaton for 3x + 1)
-- ---------------------------------------------------------------------------

/-- Binary adder outgoing carry for `(2*x) + x + 1` at bit position `j`. -/
def carryStep (prevBit curBit cin : Nat) : Nat :=
  (prevBit + curBit + cin) / 2

theorem carryStep_le_one (prevBit curBit cin : Nat)
    (hp : prevBit ≤ 1) (hc : curBit ≤ 1) (hi : cin ≤ 1) :
    carryStep prevBit curBit cin ≤ 1 := by
  unfold carryStep
  omega

/-- For odd `x` (`x_0 = 1`) with binary bit `x1 ≤ 1`, both `c_0 = 1` and `c_1 = 1` are forced. -/
theorem carry_forced_c1 (x1 : Nat) (hx1 : x1 ≤ 1) :
    carryStep 0 1 1 = 1 ∧ carryStep 1 x1 1 = 1 := by
  unfold carryStep
  constructor <;> omega

/-- Forbidden-`101` Carry Law: whenever incoming carry is `cin = 1` and outgoing carry drops to
`0`, both input bits must be `0`, which unconditionally forces the next carry to stay `0`. -/
theorem carry_no_101 (prevBit curBit nextBit : Nat)
    (hc : curBit ≤ 1) (hn : nextBit ≤ 1)
    (hdrop : carryStep prevBit curBit 1 = 0) :
    prevBit = 0 ∧ curBit = 0 ∧ carryStep curBit nextBit 0 = 0 := by
  unfold carryStep at *
  have hcur : curBit = 0 := by omega
  have hprev : prevBit = 0 := by omega
  refine ⟨hprev, hcur, ?_⟩
  subst hcur
  omega

-- ---------------------------------------------------------------------------
-- Part 2: Theorem CC-2 (Exact Golden-Ratio Ring Z[phi], phi^2 = phi + 1)
-- ---------------------------------------------------------------------------

/-- Exact element `re + im * phi` of Z[phi] where `phi^2 = phi + 1`. -/
structure GoldInt where
  re : Int
  im : Int
  deriving DecidableEq

namespace GoldInt

def ofInt (z : Int) : GoldInt := ⟨z, 0⟩
def phi : GoldInt := ⟨0, 1⟩
def one : GoldInt := ⟨1, 0⟩
def zero : GoldInt := ⟨0, 0⟩

def add (u v : GoldInt) : GoldInt := ⟨u.re + v.re, u.im + v.im⟩
def sub (u v : GoldInt) : GoldInt := ⟨u.re - v.re, u.im - v.im⟩
def neg (u : GoldInt) : GoldInt := ⟨-u.re, -u.im⟩
def mul (u v : GoldInt) : GoldInt :=
  ⟨u.re * v.re + u.im * v.im, u.re * v.im + u.im * v.re + u.im * v.im⟩

def pow (u : GoldInt) : Nat → GoldInt
  | 0 => one
  | n + 1 => mul (pow u n) u

instance : Add GoldInt := ⟨add⟩
instance : Sub GoldInt := ⟨sub⟩
instance : Neg GoldInt := ⟨neg⟩
instance : Mul GoldInt := ⟨mul⟩
instance : Zero GoldInt := ⟨zero⟩
instance : One GoldInt := ⟨one⟩

@[ext] theorem ext {u v : GoldInt} (h1 : u.re = v.re) (h2 : u.im = v.im) : u = v := by
  cases u; cases v; simp_all

@[simp] theorem add_re (u v : GoldInt) : (u + v).re = u.re + v.re := rfl
@[simp] theorem add_im (u v : GoldInt) : (u + v).im = u.im + v.im := rfl
@[simp] theorem sub_re (u v : GoldInt) : (u - v).re = u.re - v.re := rfl
@[simp] theorem sub_im (u v : GoldInt) : (u - v).im = u.im - v.im := rfl
@[simp] theorem neg_re (u : GoldInt) : (-u).re = -u.re := rfl
@[simp] theorem neg_im (u : GoldInt) : (-u).im = -u.im := rfl
@[simp] theorem mul_re (u v : GoldInt) : (u * v).re = u.re * v.re + u.im * v.im := rfl
@[simp] theorem mul_im (u v : GoldInt) : (u * v).im = u.re * v.im + u.im * v.re + u.im * v.im := rfl
@[simp] theorem ofInt_re (z : Int) : (ofInt z).re = z := rfl
@[simp] theorem ofInt_im (z : Int) : (ofInt z).im = 0 := rfl
@[simp] theorem phi_re : phi.re = 0 := rfl
@[simp] theorem phi_im : phi.im = 1 := rfl
@[simp] theorem one_re : one.re = 1 := rfl
@[simp] theorem one_im : one.im = 0 := rfl
@[simp] theorem zero_re : zero.re = 0 := rfl
@[simp] theorem zero_im : zero.im = 0 := rfl

theorem add_comm (u v : GoldInt) : u + v = v + u := by
  ext <;> simp only [add_re, add_im] <;> omega

theorem add_assoc (u v w : GoldInt) : (u + v) + w = u + (v + w) := by
  ext <;> simp only [add_re, add_im] <;> omega

theorem mul_comm (u v : GoldInt) : u * v = v * u := by
  ext
  · simp only [mul_re]
    rw [Int.mul_comm u.re v.re, Int.mul_comm u.im v.im]
  · simp only [mul_im]
    rw [Int.mul_comm u.re v.im, Int.mul_comm u.im v.re, Int.mul_comm u.im v.im]
    omega

theorem mul_add (u v w : GoldInt) : u * (v + w) = u * v + u * w := by
  ext
  · simp only [mul_re, add_re, add_im, Int.mul_add]
    omega
  · simp only [mul_im, add_re, add_im, Int.mul_add]
    omega

theorem add_mul (u v w : GoldInt) : (u + v) * w = u * w + v * w := by
  rw [mul_comm, mul_add, mul_comm w u, mul_comm w v]

theorem sub_mul (u v w : GoldInt) : (u - v) * w = u * w - v * w := by
  ext
  · simp only [mul_re, sub_re, sub_im, Int.sub_mul]
    omega
  · simp only [mul_im, sub_re, sub_im, Int.sub_mul]
    omega

theorem mul_sub (u v w : GoldInt) : u * (v - w) = u * v - u * w := by
  rw [mul_comm, sub_mul, mul_comm v u, mul_comm w u]

theorem mul_assoc (u v w : GoldInt) : (u * v) * w = u * (v * w) := by
  ext
  · simp only [mul_re, mul_im, Int.add_mul, Int.mul_add]
    have h1 : u.re * v.re * w.re = u.re * (v.re * w.re) := Int.mul_assoc _ _ _
    have h2 : u.im * v.im * w.re = u.im * (v.im * w.re) := Int.mul_assoc _ _ _
    have h3 : u.re * v.im * w.im = u.re * (v.im * w.im) := Int.mul_assoc _ _ _
    have h4 : u.im * v.re * w.im = u.im * (v.re * w.im) := Int.mul_assoc _ _ _
    have h5 : u.im * v.im * w.im = u.im * (v.im * w.im) := Int.mul_assoc _ _ _
    omega
  · simp only [mul_re, mul_im, Int.add_mul, Int.mul_add]
    have h1 : u.re * v.re * w.im = u.re * (v.re * w.im) := Int.mul_assoc _ _ _
    have h2 : u.im * v.im * w.im = u.im * (v.im * w.im) := Int.mul_assoc _ _ _
    have h3 : u.re * v.im * w.re = u.re * (v.im * w.re) := Int.mul_assoc _ _ _
    have h4 : u.im * v.re * w.re = u.im * (v.re * w.re) := Int.mul_assoc _ _ _
    have h5 : u.im * v.im * w.re = u.im * (v.im * w.re) := Int.mul_assoc _ _ _
    have h6 : u.re * v.im * w.im = u.re * (v.im * w.im) := Int.mul_assoc _ _ _
    have h7 : u.im * v.re * w.im = u.im * (v.re * w.im) := Int.mul_assoc _ _ _
    have h8 : u.im * v.im * w.im = u.im * (v.im * w.im) := Int.mul_assoc _ _ _
    omega

theorem phi_sq : phi * phi = phi + one := by
  ext <;> decide

theorem golden_poly_zero : phi * phi - phi - one = zero := by
  ext <;> decide

theorem golden_carry_unit : (phi * phi) * (phi - ofInt 2) = ofInt (-1) := by
  ext <;> decide

theorem pow_add (u : GoldInt) (m n : Nat) : pow u (m + n) = pow u m * pow u n := by
  induction n with
  | zero =>
      rw [Nat.add_zero]
      ext
      · simp only [pow, mul_re, one_re, one_im, Int.mul_one, Int.mul_zero]; omega
      · simp only [pow, mul_im, one_re, one_im, Int.mul_one, Int.mul_zero]; omega
  | succ k ih =>
      change pow u (m + k) * u = pow u m * (pow u k * u)
      rw [ih, mul_assoc]

theorem pow_two_mul (u : GoldInt) (n : Nat) : pow u (2 * n) = pow (u * u) n := by
  induction n with
  | zero => rfl
  | succ k ih =>
      have h2 : 2 * (k + 1) = 2 * k + 2 := by omega
      rw [h2, pow_add, ih]
      change pow (u * u) k * ((one * u) * u) = pow (u * u) k * (u * u)
      have h1u : one * u = u := by
        ext
        · simp only [mul_re, one_re, one_im, Int.one_mul, Int.zero_mul]; omega
        · simp only [mul_im, one_re, one_im, Int.one_mul, Int.zero_mul]; omega
      rw [h1u]

end GoldInt

open GoldInt

/-- Eliminating the `+1` bias: from the Carry-Complex Ring lift at `t = phi` with
`C(phi) = (1 + phi) + phi^2 * C_hat`, the step equation collapses to `phi^k * P_next = phi^2 * P_cur - C_hat`. -/
theorem golden_step_drain (P_cur P_next C_hat : GoldInt) (k : Nat)
    (h : pow phi k * P_next = (phi + one) * P_cur + one + (phi - ofInt 2) * ((one + phi) + (phi * phi) * C_hat)) :
    pow phi k * P_next = (phi * phi) * P_cur - C_hat := by
  have h1p : one + phi = phi * phi := by rw [phi_sq, add_comm]
  have hp1 : phi + one = phi * phi := phi_sq.symm
  have hunit : (phi - ofInt 2) * (phi * phi) = ofInt (-1) := by
    rw [mul_comm]; exact golden_carry_unit
  have hneg1 : ∀ z : GoldInt, ofInt (-1) * z = -z := by
    intro z
    ext
    · simp only [mul_re, ofInt_re, ofInt_im, neg_re, Int.zero_mul]; omega
    · simp only [mul_im, ofInt_re, ofInt_im, neg_im, Int.zero_mul]; omega
  have hunit2 : (phi - ofInt 2) * ((one + phi) + (phi * phi) * C_hat) =
      (phi - ofInt 2) * (phi * phi) + ((phi - ofInt 2) * (phi * phi)) * C_hat := by
    rw [h1p, mul_add (phi - ofInt 2) (phi * phi) ((phi * phi) * C_hat), ← mul_assoc (phi - ofInt 2) (phi * phi) C_hat]
  rw [hp1, hunit2, hunit, hneg1] at h
  ext
  · have hre := congrArg GoldInt.re h
    simp only [add_re, sub_re, neg_re, one_re, ofInt_re] at hre ⊢
    omega
  · have him := congrArg GoldInt.im h
    simp only [add_im, sub_im, neg_im, one_im, ofInt_im] at him ⊢
    omega

def sumK (k : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumK k n + k n

/-- Telescoped reduced Golden carry sum `K_hat_n = ∑_{i < n} (phi^2)^(n-1-i) * phi^(sumK k i) * C_hat i`. -/
def goldCarryHat (k : Nat → Nat) (C_hat : Nat → GoldInt) : Nat → GoldInt
  | 0 => zero
  | n + 1 => (phi * phi) * goldCarryHat k C_hat n + pow phi (sumK k n) * C_hat n

/-- Multi-step Golden-Ratio Carry-Drain telescoping in `Z[phi]`:
`(phi^2)^n * P 0 - phi^(sumK k n) * P n = K_hat_n`. -/
theorem golden_drain_telescope (P C_hat : Nat → GoldInt) (k : Nat → Nat)
    (hstep : ∀ i : Nat, pow phi (k i) * P (i + 1) = (phi * phi) * P i - C_hat i) :
    ∀ n : Nat,
      pow (phi * phi) n * P 0 - pow phi (sumK k n) * P n = goldCarryHat k C_hat n
  | 0 => by
      have h1p : one * P 0 = P 0 := by
        ext
        · simp only [mul_re, one_re, one_im, Int.one_mul, Int.zero_mul]; omega
        · simp only [mul_im, one_re, one_im, Int.one_mul, Int.zero_mul]; omega
      change one * P 0 - one * P 0 = zero
      rw [h1p]
      ext <;> simp only [sub_re, sub_im, zero_re, zero_im] <;> omega
  | n + 1 => by
      have ih := golden_drain_telescope P C_hat k hstep n
      have hi := hstep n
      have hpn : pow (phi * phi) (n + 1) = (phi * phi) * pow (phi * phi) n := by
        change pow (phi * phi) n * (phi * phi) = (phi * phi) * pow (phi * phi) n
        exact mul_comm _ _
      have hsk : pow phi (sumK k (n + 1)) = pow phi (sumK k n) * pow phi (k n) := by
        simp only [sumK, pow_add]
      calc
        pow (phi * phi) (n + 1) * P 0 - pow phi (sumK k (n + 1)) * P (n + 1)
            = (phi * phi) * (pow (phi * phi) n * P 0) - pow phi (sumK k n) * (pow phi (k n) * P (n + 1)) := by
                rw [hpn, hsk]
                rw [mul_assoc (phi * phi) (pow (phi * phi) n) (P 0)]
                rw [mul_assoc (pow phi (sumK k n)) (pow phi (k n)) (P (n + 1))]
        _   = (phi * phi) * (pow (phi * phi) n * P 0) - pow phi (sumK k n) * ((phi * phi) * P n - C_hat n) := by
                rw [hi]
        _   = (phi * phi) * (pow (phi * phi) n * P 0 - pow phi (sumK k n) * P n)
                + pow phi (sumK k n) * C_hat n := by
                have hc1 : pow phi (sumK k n) * ((phi * phi) * P n) =
                    (phi * phi) * (pow phi (sumK k n) * P n) := by
                  rw [← mul_assoc, mul_comm (pow phi (sumK k n)) (phi * phi), mul_assoc]
                rw [mul_sub, hc1, mul_sub]
                ext
                · simp only [add_re, sub_re]; omega
                · simp only [add_im, sub_im]; omega
        _   = (phi * phi) * goldCarryHat k C_hat n + pow phi (sumK k n) * C_hat n := by
                rw [ih]
        _   = goldCarryHat k C_hat (n + 1) := rfl

/-- Exact cycle theorem in `Z[phi]`: on any closed cycle `P n = P 0`,
`(phi^(2*n) - phi^(sumK k n)) * P 0 = K_hat_n`. -/
theorem golden_cycle_identity (P C_hat : Nat → GoldInt) (k : Nat → Nat) (n : Nat)
    (hstep : ∀ i : Nat, pow phi (k i) * P (i + 1) = (phi * phi) * P i - C_hat i)
    (hcyc : P n = P 0) :
    (pow phi (2 * n) - pow phi (sumK k n)) * P 0 = goldCarryHat k C_hat n := by
  have ht := golden_drain_telescope P C_hat k hstep n
  rw [hcyc] at ht
  rw [pow_two_mul, sub_mul]
  exact ht

#print axioms carryStep_le_one
#print axioms carry_forced_c1
#print axioms carry_no_101
#print axioms golden_poly_zero
#print axioms golden_carry_unit
#print axioms golden_step_drain
#print axioms golden_drain_telescope
#print axioms golden_cycle_identity

end Collatz.GoldenCarry
