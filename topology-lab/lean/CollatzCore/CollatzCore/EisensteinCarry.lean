/-!
Pure Lean 4 Core formalization for Stage 220:
1. Universal Collatz Imaginary Ring `Z[omega]` (`omega^2 + omega + 1 = 0`):
   - `eis_omega_sq`, `eis_zeta6_sq`, `eis_zeta6_six`, `eis_norm_mul`, `eis_pi7_norm`
   - `eis_omega_eq_zeta6_of_mod6`, `eis_cycle_telescope`, `eis_six_period_div7`
2. Deterministic Two-Step High-Bit Carry-Floor Theorem for `3x + 1`:
   - `msb_carry_high_branch`, `msb_carry_low_branch_next`

Zero Mathlib, zero sorry, standard core axioms [propext, Quot.sound] only.
Compile directly with:
  lean topology-lab/lean/CollatzCore/CollatzCore/EisensteinCarry.lean
-/

namespace Collatz.EisensteinCarry

-- ---------------------------------------------------------------------------
-- Part 1: Exact Eisenstein Integers Z[omega] (omega^2 + omega + 1 = 0)
-- ---------------------------------------------------------------------------

/-- Exact element `re + im * omega` of `Z[omega]` where `omega^2 = -1 - omega`. -/
structure Eis where
  re : Int
  im : Int
  deriving DecidableEq

namespace Eis

def zero : Eis := ⟨0, 0⟩
def one : Eis := ⟨1, 0⟩
def ofInt (z : Int) : Eis := ⟨z, 0⟩
def omega : Eis := ⟨0, 1⟩
def zeta6 : Eis := ⟨1, 1⟩      -- 1 + omega = P_3(omega)
def pi7 : Eis := ⟨-2, 1⟩       -- omega - 2

def add (u v : Eis) : Eis := ⟨u.re + v.re, u.im + v.im⟩
def sub (u v : Eis) : Eis := ⟨u.re - v.re, u.im - v.im⟩
def neg (u : Eis) : Eis := ⟨-u.re, -u.im⟩
def mul (u v : Eis) : Eis :=
  ⟨u.re * v.re - u.im * v.im, u.re * v.im + u.im * v.re - u.im * v.im⟩

def pow (u : Eis) : Nat → Eis
  | 0 => one
  | n + 1 => mul (pow u n) u

def norm (u : Eis) : Int := u.re * u.re - u.re * u.im + u.im * u.im

instance : Zero Eis := ⟨zero⟩
instance : One Eis := ⟨one⟩
instance : Add Eis := ⟨add⟩
instance : Sub Eis := ⟨sub⟩
instance : Neg Eis := ⟨neg⟩
instance : Mul Eis := ⟨mul⟩

@[ext] theorem ext {u v : Eis} (h1 : u.re = v.re) (h2 : u.im = v.im) : u = v := by
  cases u; cases v; simp_all

@[simp] theorem zero_re : (0 : Eis).re = 0 := rfl
@[simp] theorem zero_im : (0 : Eis).im = 0 := rfl
@[simp] theorem one_re : (1 : Eis).re = 1 := rfl
@[simp] theorem one_im : (1 : Eis).im = 0 := rfl
@[simp] theorem ofInt_re (z : Int) : (ofInt z).re = z := rfl
@[simp] theorem ofInt_im (z : Int) : (ofInt z).im = 0 := rfl
@[simp] theorem omega_re : omega.re = 0 := rfl
@[simp] theorem omega_im : omega.im = 1 := rfl
@[simp] theorem zeta6_re : zeta6.re = 1 := rfl
@[simp] theorem zeta6_im : zeta6.im = 1 := rfl
@[simp] theorem pi7_re : pi7.re = -2 := rfl
@[simp] theorem pi7_im : pi7.im = 1 := rfl
@[simp] theorem add_re (u v : Eis) : (u + v).re = u.re + v.re := rfl
@[simp] theorem add_im (u v : Eis) : (u + v).im = u.im + v.im := rfl
@[simp] theorem sub_re (u v : Eis) : (u - v).re = u.re - v.re := rfl
@[simp] theorem sub_im (u v : Eis) : (u - v).im = u.im - v.im := rfl
@[simp] theorem neg_re (u : Eis) : (-u).re = -u.re := rfl
@[simp] theorem neg_im (u : Eis) : (-u).im = -u.im := rfl
@[simp] theorem mul_re (u v : Eis) :
    (u * v).re = u.re * v.re - u.im * v.im := rfl
@[simp] theorem mul_im (u v : Eis) :
    (u * v).im = u.re * v.im + u.im * v.re - u.im * v.im := rfl

theorem add_comm (u v : Eis) : u + v = v + u := by
  ext <;> simp only [add_re, add_im] <;> omega

theorem add_assoc (u v w : Eis) : (u + v) + w = u + (v + w) := by
  ext <;> simp only [add_re, add_im] <;> omega

theorem mul_comm (u v : Eis) : u * v = v * u := by
  ext
  · simp only [mul_re]
    rw [Int.mul_comm u.re v.re, Int.mul_comm u.im v.im]
  · simp only [mul_im]
    rw [Int.mul_comm u.re v.im, Int.mul_comm u.im v.re, Int.mul_comm u.im v.im]
    omega

theorem mul_add (u v w : Eis) : u * (v + w) = u * v + u * w := by
  ext
  · simp only [mul_re, add_re, add_im, Int.mul_add]
    omega
  · simp only [mul_im, add_re, add_im, Int.mul_add]
    omega

theorem add_mul (u v w : Eis) : (u + v) * w = u * w + v * w := by
  rw [mul_comm, mul_add, mul_comm w u, mul_comm w v]

theorem sub_mul (u v w : Eis) : (u - v) * w = u * w - v * w := by
  ext
  · simp only [mul_re, sub_re, sub_im, Int.sub_mul]
    omega
  · simp only [mul_im, sub_re, sub_im, Int.sub_mul]
    omega

theorem mul_sub (u v w : Eis) : u * (v - w) = u * v - u * w := by
  rw [mul_comm, sub_mul, mul_comm v u, mul_comm w u]

theorem mul_assoc (u v w : Eis) : (u * v) * w = u * (v * w) := by
  ext
  · simp only [mul_re, mul_im, Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub]
    have h1 : u.re * v.re * w.re = u.re * (v.re * w.re) := Int.mul_assoc _ _ _
    have h2 : u.im * v.im * w.re = u.im * (v.im * w.re) := Int.mul_assoc _ _ _
    have h3 : u.re * v.im * w.im = u.re * (v.im * w.im) := Int.mul_assoc _ _ _
    have h4 : u.im * v.re * w.im = u.im * (v.re * w.im) := Int.mul_assoc _ _ _
    have h5 : u.im * v.im * w.im = u.im * (v.im * w.im) := Int.mul_assoc _ _ _
    omega
  · simp only [mul_re, mul_im, Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub]
    have h1 : u.re * v.re * w.im = u.re * (v.re * w.im) := Int.mul_assoc _ _ _
    have h2 : u.im * v.im * w.im = u.im * (v.im * w.im) := Int.mul_assoc _ _ _
    have h3 : u.re * v.im * w.re = u.re * (v.im * w.re) := Int.mul_assoc _ _ _
    have h4 : u.im * v.re * w.re = u.im * (v.re * w.re) := Int.mul_assoc _ _ _
    have h5 : u.im * v.im * w.re = u.im * (v.im * w.re) := Int.mul_assoc _ _ _
    have h6 : u.re * v.im * w.im = u.re * (v.im * w.im) := Int.mul_assoc _ _ _
    have h7 : u.im * v.re * w.im = u.im * (v.re * w.im) := Int.mul_assoc _ _ _
    have h8 : u.im * v.im * w.im = u.im * (v.im * w.im) := Int.mul_assoc _ _ _
    omega

theorem one_mul (u : Eis) : (1 : Eis) * u = u := by
  ext
  · simp only [mul_re, one_re, one_im, Int.one_mul, Int.zero_mul]; omega
  · simp only [mul_im, one_re, one_im, Int.one_mul, Int.zero_mul]; omega

theorem mul_one (u : Eis) : u * (1 : Eis) = u := by
  rw [mul_comm, one_mul]

theorem zero_mul (u : Eis) : (0 : Eis) * u = 0 := by
  ext <;> simp only [mul_re, mul_im, zero_re, zero_im, Int.zero_mul] <;> omega

theorem pow_add (u : Eis) (m n : Nat) : pow u (m + n) = pow u m * pow u n := by
  induction n with
  | zero =>
      rw [Nat.add_zero]
      exact (mul_one (pow u m)).symm
  | succ k ih =>
      change pow u (m + k) * u = pow u m * (pow u k * u)
      rw [ih, mul_assoc]

theorem pow_two_mul (u : Eis) (n : Nat) : pow u (2 * n) = pow (u * u) n := by
  induction n with
  | zero => rfl
  | succ k ih =>
      have h2 : 2 * (k + 1) = 2 * k + 2 := by omega
      rw [h2, pow_add, ih]
      change pow (u * u) k * ((1 * u) * u) = pow (u * u) k * (u * u)
      rw [one_mul]

-- Core Eisenstein algebraic laws

theorem eis_omega_sq : omega * omega = -one - omega := by
  ext <;> decide

theorem eis_zeta6_sq : zeta6 * zeta6 = omega := by
  ext <;> decide

theorem eis_zeta6_six : pow zeta6 6 = one := by
  decide

theorem eis_pi7_norm : norm pi7 = 7 := by
  decide

theorem eis_norm_mul (u v : Eis) : norm (u * v) = norm u * norm v := by
  cases u with
  | mk a b =>
    cases v with
    | mk c d =>
      unfold norm
      simp only [mul_re, mul_im, Int.mul_sub, Int.sub_mul, Int.mul_add, Int.add_mul]
      rw [
        show a * c * (a * c) = (a * a) * (c * c) by ac_rfl,
        show a * c * (b * d) = (a * b) * (c * d) by ac_rfl,
        show b * d * (a * c) = (a * b) * (c * d) by ac_rfl,
        show b * d * (b * d) = (b * b) * (d * d) by ac_rfl,
        show a * c * (a * d) = (a * a) * (c * d) by ac_rfl,
        show a * c * (b * c) = (a * b) * (c * c) by ac_rfl,
        show b * d * (a * d) = (a * b) * (d * d) by ac_rfl,
        show b * d * (b * c) = (b * b) * (c * d) by ac_rfl,
        show a * d * (a * d) = (a * a) * (d * d) by ac_rfl,
        show a * d * (b * c) = (a * b) * (c * d) by ac_rfl,
        show a * d * (b * d) = (a * b) * (d * d) by ac_rfl,
        show b * c * (a * d) = (a * b) * (c * d) by ac_rfl,
        show b * c * (b * c) = (b * b) * (c * c) by ac_rfl,
        show b * c * (b * d) = (b * b) * (c * d) by ac_rfl
      ]
      omega

theorem pow_zeta6_mod6 : ∀ n : Nat, pow zeta6 n = pow zeta6 (n % 6) := by
  intro n
  have hdiv : n = 6 * (n / 6) + n % 6 := (Nat.div_add_mod n 6).symm
  conv => lhs; rw [hdiv, pow_add]
  have hm : pow zeta6 (6 * (n / 6)) = pow (pow zeta6 6) (n / 6) := by
    induction (n / 6) with
    | zero => rfl
    | succ q ih =>
        have hmul : 6 * (q + 1) = 6 * q + 6 := by omega
        rw [hmul, pow_add, ih]
        rfl
  have hpow1 : ∀ q : Nat, pow (1 : Eis) q = 1 := by
    intro q
    induction q with
    | zero => rfl
    | succ q ih =>
        change pow 1 q * 1 = 1
        rw [ih, mul_one]
  rw [hm, show pow zeta6 6 = (1 : Eis) from eis_zeta6_six, hpow1, one_mul]

theorem eis_omega_eq_zeta6_of_mod6 (a b : Nat) (hmod : (2 * b) % 6 = a % 6) :
    pow omega b = pow zeta6 a := by
  have homega : pow omega b = pow zeta6 (2 * b) := by
    rw [pow_two_mul, eis_zeta6_sq]
  rw [homega, pow_zeta6_mod6 (2 * b), pow_zeta6_mod6 a, hmod]

-- Cycle telescoping in Z[omega] for 3x + c (P_3(omega) = zeta6)

def sumK (k : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumK k n + k n

def eisW (k : Nat → Nat) : Nat → Eis
  | 0 => 0
  | n + 1 => zeta6 * eisW k n + pow omega (sumK k n)

def eisK (k : Nat → Nat) (C : Nat → Eis) : Nat → Eis
  | 0 => 0
  | n + 1 => zeta6 * eisK k C n + pow omega (sumK k n) * C n

theorem eis_cycle_telescope (P C : Nat → Eis) (k : Nat → Nat) (c : Int)
    (hstep : ∀ i : Nat, pow omega (k i) * P (i + 1) = zeta6 * P i + ofInt c + pi7 * C i) :
    ∀ n : Nat,
      pow omega (sumK k n) * P n - pow zeta6 n * P 0 =
        ofInt c * eisW k n + pi7 * eisK k C n
  | 0 => by
      change pow omega 0 * P 0 - pow zeta6 0 * P 0 = ofInt c * 0 + pi7 * 0
      change 1 * P 0 - 1 * P 0 = ofInt c * 0 + pi7 * 0
      rw [one_mul, mul_comm (ofInt c) 0, zero_mul, mul_comm pi7 0, zero_mul]
      ext <;> simp
  | n + 1 => by
      have ih := eis_cycle_telescope P C k c hstep n
      have hi := hstep n
      have hsum : pow omega (sumK k (n + 1)) = pow omega (sumK k n) * pow omega (k n) := by
        exact pow_add omega (sumK k n) (k n)
      have hz : pow zeta6 (n + 1) = zeta6 * pow zeta6 n := by
        change pow zeta6 n * zeta6 = zeta6 * pow zeta6 n
        exact mul_comm _ _
      have hterm1 :
          pow omega (sumK k (n + 1)) * P (n + 1) =
            zeta6 * (pow omega (sumK k n) * P n) +
              pow omega (sumK k n) * ofInt c +
              pi7 * (pow omega (sumK k n) * C n) := by
        rw [hsum, mul_assoc, hi, mul_add, mul_add]
        have ha : pow omega (sumK k n) * (zeta6 * P n) = zeta6 * (pow omega (sumK k n) * P n) := by
          rw [← mul_assoc, mul_comm (pow omega (sumK k n)) zeta6, mul_assoc]
        have hb : pow omega (sumK k n) * (pi7 * C n) = pi7 * (pow omega (sumK k n) * C n) := by
          rw [← mul_assoc, mul_comm (pow omega (sumK k n)) pi7, mul_assoc]
        rw [ha, hb]
      have hdiff :
          pow omega (sumK k (n + 1)) * P (n + 1) - pow zeta6 (n + 1) * P 0 =
            zeta6 * (pow omega (sumK k n) * P n - pow zeta6 n * P 0) +
              pow omega (sumK k n) * ofInt c +
              pi7 * (pow omega (sumK k n) * C n) := by
        rw [hterm1, hz, mul_sub, mul_assoc]
        ext <;> simp only [add_re, add_im, sub_re, sub_im] <;> omega
      rw [hdiff, ih]
      change
        zeta6 * (ofInt c * eisW k n + pi7 * eisK k C n) +
            pow omega (sumK k n) * ofInt c +
            pi7 * (pow omega (sumK k n) * C n) =
          ofInt c * (zeta6 * eisW k n + pow omega (sumK k n)) +
            pi7 * (zeta6 * eisK k C n + pow omega (sumK k n) * C n)
      rw [mul_add, mul_add, mul_add]
      have h1 : zeta6 * (ofInt c * eisW k n) = ofInt c * (zeta6 * eisW k n) := by
        rw [← mul_assoc, mul_comm zeta6 (ofInt c), mul_assoc]
      have h2 : zeta6 * (pi7 * eisK k C n) = pi7 * (zeta6 * eisK k C n) := by
        rw [← mul_assoc, mul_comm zeta6 pi7, mul_assoc]
      have h3 : pow omega (sumK k n) * ofInt c = ofInt c * pow omega (sumK k n) :=
        mul_comm _ _
      rw [h1, h2, h3]
      ext <;> simp only [add_re, add_im] <;> omega

theorem eis_six_period_div7 (P C : Nat → Eis) (k : Nat → Nat) (c : Int) (a : Nat)
    (hstep : ∀ i : Nat, pow omega (k i) * P (i + 1) = zeta6 * P i + ofInt c + pi7 * C i)
    (hper : P a = P 0)
    (hmod6 : (2 * sumK k a) % 6 = a % 6) :
    (7 : Int) ∣ norm (ofInt c * eisW k a) := by
  have htel := eis_cycle_telescope P C k c hstep a
  rw [hper, eis_omega_eq_zeta6_of_mod6 a (sumK k a) hmod6] at htel
  have hlhs0 : pow zeta6 a * P 0 - pow zeta6 a * P 0 = (0 : Eis) := by
    ext <;> simp only [sub_re, sub_im, zero_re, zero_im] <;> omega
  rw [hlhs0] at htel
  have hcw : ofInt c * eisW k a = pi7 * (-eisK k C a) := by
    ext
    · have hr := congrArg Eis.re htel
      simp only [zero_re, add_re, mul_re, neg_re, neg_im, Int.mul_neg] at hr ⊢
      omega
    · have hi := congrArg Eis.im htel
      simp only [zero_im, add_im, mul_im, neg_re, neg_im, Int.mul_neg] at hi ⊢
      omega
  rw [hcw, eis_norm_mul, eis_pi7_norm]
  exact ⟨norm (-eisK k C a), rfl⟩

end Eis

-- ---------------------------------------------------------------------------
-- Part 2: Deterministic Two-Step High-Bit Carry-Floor Theorem (3x + 1)
-- ---------------------------------------------------------------------------

def carryStep (prevBit curBit cin : Nat) : Nat :=
  (prevBit + curBit + cin) / 2

def carryAt (prevBit cin x : Nat) : Nat → Nat
  | 0 => carryStep prevBit (x % 2) cin
  | j + 1 => carryAt (x % 2) (carryStep prevBit (x % 2) cin) (x / 2) j

theorem carryAt_eq_div : ∀ n prev cin x : Nat,
    x < 2 ^ n →
    carryAt prev cin x n = (3 * x + prev + cin) / 2 ^ (n + 1)
  | 0, prev, cin, x, hx => by
      have hx0 : x = 0 := by simp at hx; omega
      subst hx0
      simp [carryAt, carryStep]
  | n + 1, prev, cin, x, hx => by
      have hx2 : x / 2 < 2 ^ n := by
        rw [Nat.pow_succ, Nat.mul_comm] at hx
        have hdm : 2 * (x / 2) + x % 2 = x := Nat.div_add_mod x 2
        omega
      have ih := carryAt_eq_div n (x % 2) (carryStep prev (x % 2) cin) (x / 2) hx2
      have hnum : 3 * (x / 2) + x % 2 + carryStep prev (x % 2) cin = (3 * x + prev + cin) / 2 := by
        unfold carryStep
        omega
      have hdiv : ((3 * x + prev + cin) / 2) / 2 ^ (n + 1) = (3 * x + prev + cin) / 2 ^ (n + 2) := by
        rw [Nat.div_div_eq_div_mul, Nat.mul_comm 2 (2 ^ (n + 1)), ← Nat.pow_succ]
      simp only [carryAt]
      rw [ih, hnum, hdiv]

theorem msb_carry_high_branch (B x : Nat)
    (hx_hi : x < 2 ^ (B + 1))
    (hhigh : 4 * 2 ^ B ≤ 3 * x + 1) :
    carryAt 0 1 x (B + 1) = 1 := by
  have heq := carryAt_eq_div (B + 1) 0 1 x hx_hi
  rw [show 3 * x + 0 + 1 = 3 * x + 1 by omega] at heq
  rw [heq]
  have hpow : 2 ^ (B + 2) = 4 * 2 ^ B := by
    rw [Nat.pow_succ, Nat.pow_succ]
    omega
  have hupper : 3 * x + 1 < 2 * (4 * 2 ^ B) := by
    have hp : 2 ^ (B + 1) = 2 * 2 ^ B := by rw [Nat.pow_succ]; omega
    omega
  rw [hpow]
  have hpos : 0 < 4 * 2 ^ B := by
    have h2 : 0 < 2 ^ B := Nat.pow_pos (by decide)
    omega
  have hlower : 1 * (4 * 2 ^ B) ≤ 3 * x + 1 := by omega
  exact Nat.div_eq_of_lt_le hlower hupper

theorem msb_carry_low_branch_next (B k y x : Nat)
    (hx_lo : 2 ^ B ≤ x)
    (hx_hi : x < 2 ^ (B + 1))
    (hlow : 3 * x + 1 < 4 * 2 ^ B)
    (hstep : 3 * x + 1 = 2 ^ k * y)
    (hy_odd : y % 2 = 1) :
    k ≤ B ∧ 2 ^ (B + 1 - k) ≤ y ∧ y < 2 ^ (B + 2 - k) ∧
      4 * 2 ^ (B + 1 - k) ≤ 3 * y + 1 ∧ carryAt 0 1 y (B + 2 - k) = 1 := by
  have hp_pos : 0 < 2 ^ B := Nat.pow_pos (by decide)
  have hkp_pos : 0 < 2 ^ k := Nat.pow_pos (by decide)
  have hy_ne1 : y ≠ 1 := by
    intro hy1
    subst hy1
    rw [Nat.mul_one] at hstep
    have hlo2 : 2 ^ (B + 1) < 2 ^ k := by
      have hp1 : 2 ^ (B + 1) = 2 * 2 ^ B := by rw [Nat.pow_succ]; omega
      omega
    have hhi2 : 2 ^ k < 2 ^ (B + 2) := by
      have hp2 : 2 ^ (B + 2) = 4 * 2 ^ B := by rw [Nat.pow_succ, Nat.pow_succ]; omega
      omega
    have hk_gt : B + 1 < k := by
      match Nat.lt_or_ge (B + 1) k with
      | Or.inl h => exact h
      | Or.inr hle =>
          have hp := Nat.pow_le_pow_right (by decide : 0 < 2) hle
          omega
    have hk_lt : k < B + 2 := by
      match Nat.lt_or_ge k (B + 2) with
      | Or.inl h => exact h
      | Or.inr hge =>
          have hp := Nat.pow_le_pow_right (by decide : 0 < 2) hge
          omega
    omega
  have hy_ge3 : 3 ≤ y := by omega
  have hk_le : k ≤ B := by
    match Nat.lt_or_ge B k with
    | Or.inr hle => exact hle
    | Or.inl hgt =>
        have hge : B + 1 ≤ k := hgt
        have hp : 2 ^ (B + 1) ≤ 2 ^ k := Nat.pow_le_pow_right (by decide : 0 < 2) hge
        have hp1 : 2 ^ (B + 1) = 2 * 2 ^ B := by rw [Nat.pow_succ]; omega
        have hmul : 6 * 2 ^ B ≤ 2 ^ k * y := by
          calc 6 * 2 ^ B = 2 ^ (B + 1) * 3 := by omega
            _ ≤ 2 ^ k * 3 := Nat.mul_le_mul_right 3 hp
            _ ≤ 2 ^ k * y := Nat.mul_le_mul_left (2 ^ k) hy_ge3
        omega
  have hkb1 : k + (B + 1 - k) = B + 1 := by omega
  have hkb2 : k + (B + 2 - k) = B + 2 := by omega
  have hpow1 : 2 ^ k * 2 ^ (B + 1 - k) = 2 * 2 ^ B := by
    rw [← Nat.pow_add, hkb1, Nat.pow_succ]
    omega
  have hpow2 : 2 ^ k * 2 ^ (B + 2 - k) = 4 * 2 ^ B := by
    rw [← Nat.pow_add, hkb2, Nat.pow_succ, Nat.pow_succ]
    omega
  have hy_lo : 2 ^ (B + 1 - k) ≤ y := by
    have hmul : 2 ^ k * 2 ^ (B + 1 - k) ≤ 2 ^ k * y := by omega
    exact Nat.le_of_mul_le_mul_left hmul hkp_pos
  have hy_hi : y < 2 ^ (B + 2 - k) := by
    match Nat.lt_or_ge y (2 ^ (B + 2 - k)) with
    | Or.inl h => exact h
    | Or.inr hge =>
        have hmul := Nat.mul_le_mul_left (2 ^ k) hge
        omega
  have hy_high : 4 * 2 ^ (B + 1 - k) ≤ 3 * y + 1 := by
    have hk_ge1 : 1 ≤ 2 ^ k := hkp_pos
    have hmul : 2 ^ k * (4 * 2 ^ (B + 1 - k)) ≤ 2 ^ k * (3 * y + 1) := by
      calc 2 ^ k * (4 * 2 ^ (B + 1 - k))
          = 4 * (2 ^ k * 2 ^ (B + 1 - k)) := Nat.mul_left_comm _ _ _
        _ = 8 * 2 ^ B := by rw [hpow1]; omega
        _ ≤ 3 * (3 * x + 1) + 2 ^ k := by omega
        _ = 3 * (2 ^ k * y) + 2 ^ k := by rw [hstep]
        _ = 2 ^ k * (3 * y) + 2 ^ k * 1 := by rw [Nat.mul_left_comm 3 (2 ^ k) y, Nat.mul_one]
        _ = 2 ^ k * (3 * y + 1) := (Nat.mul_add _ _ _).symm
    exact Nat.le_of_mul_le_mul_left hmul hkp_pos
  have hsub : B + 2 - k = (B + 1 - k) + 1 := by omega
  have hcarry : carryAt 0 1 y (B + 2 - k) = 1 := by
    rw [hsub]
    apply msb_carry_high_branch (B + 1 - k) y
    · rw [← hsub]; exact hy_hi
    · exact hy_high
  exact ⟨hk_le, hy_lo, hy_hi, hy_high, hcarry⟩

#print axioms Eis.eis_omega_sq
#print axioms Eis.eis_zeta6_sq
#print axioms Eis.eis_zeta6_six
#print axioms Eis.eis_norm_mul
#print axioms Eis.eis_pi7_norm
#print axioms Eis.eis_omega_eq_zeta6_of_mod6
#print axioms Eis.eis_cycle_telescope
#print axioms Eis.eis_six_period_div7
#print axioms carryAt_eq_div
#print axioms msb_carry_high_branch
#print axioms msb_carry_low_branch_next

end Collatz.EisensteinCarry
