import Mathlib

/-!
# Core lemmas of the topology-lab ledger, machine-checked

Everything here is classical (Terras 1976, Everett 1977, Lagarias 1985) and is the
foundation the staged documents build on.  Nothing in this file bears on whether the
Collatz conjecture is true.

* `affine`            : `2^k * T^[k] n = 3^(oddCount n k) * n + carry n k`
* `periodic`          : `T^[k] (n + 2^k * m) = T^[k] n + 3^(oddCount n k) * m`
* `parity_periodic`   : the first `k` parities depend only on `n mod 2^k`
* `parity_injective`  : the first `k` parities determine `n mod 2^k` (Terras bijection)
* `parityVec_bijective`: Terras' theorem, `[0, 2^K) ≃ {0,1}^K` by parity vectors
* `forced_bit`        : of the two lifts `r`, `r + 2^k`, exactly one has `T^[k]` odd
* `ballot_above`      : if `2^k < 3^(oddCount n k)` and `0 < n` then `n < T^[k] n`
* `descends`          : if `3^a * n + C < 2^k * n` then `T^[k] n < n`
* `collatz_imp_no_ballot` : the Collatz conjecture implies the "Global Carry"
* `Int.ballot_neg_one`: over the integers, `-1` is a ballot point (sign-blindness)
-/

namespace Collatz

/-- The accelerated Collatz map `T`. -/
def T (n : ℕ) : ℕ := if n % 2 = 0 then n / 2 else (3 * n + 1) / 2

/-- Number of odd iterates among `n, T n, …, T^[k-1] n`. -/
def oddCount (n : ℕ) : ℕ → ℕ
  | 0 => 0
  | k + 1 => oddCount n k + (T^[k] n) % 2

/-- The constant `C_w` of the parity word of `n` of length `k`. -/
def carry (n : ℕ) : ℕ → ℕ
  | 0 => 0
  | k + 1 => if (T^[k] n) % 2 = 0 then carry n k else 3 * carry n k + 2 ^ k

theorem T_even {x : ℕ} (h : x % 2 = 0) : 2 * T x = x := by
  unfold T; rw [if_pos h]; omega

theorem T_odd {x : ℕ} (h : x % 2 = 1) : 2 * T x = 3 * x + 1 := by
  unfold T; rw [if_neg (by omega)]; omega

/-- The affine formula (address identity): `2^k T^k(n) = 3^a n + C`. -/
theorem affine (n k : ℕ) :
    2 ^ k * T^[k] n = 3 ^ (oddCount n k) * n + carry n k := by
  induction k with
  | zero => simp [oddCount, carry]
  | succ k ih =>
    rw [Function.iterate_succ_apply']
    rcases Nat.mod_two_eq_zero_or_one (T^[k] n) with h | h
    · have hT := T_even h
      have ho : oddCount n (k + 1) = oddCount n k := by simp [oddCount, h]
      have hc : carry n (k + 1) = carry n k := by simp [carry, h]
      rw [ho, hc]
      calc 2 ^ (k + 1) * T (T^[k] n) = 2 ^ k * (2 * T (T^[k] n)) := by ring
        _ = 2 ^ k * T^[k] n := by rw [hT]
        _ = _ := ih
    · have hT := T_odd h
      have ho : oddCount n (k + 1) = oddCount n k + 1 := by simp [oddCount, h]
      have hc : carry n (k + 1) = 3 * carry n k + 2 ^ k := by simp [carry, h]
      rw [ho, hc]
      calc 2 ^ (k + 1) * T (T^[k] n) = 2 ^ k * (2 * T (T^[k] n)) := by ring
        _ = 2 ^ k * (3 * T^[k] n + 1) := by rw [hT]
        _ = 3 * (2 ^ k * T^[k] n) + 2 ^ k := by ring
        _ = 3 * (3 ^ (oddCount n k) * n + carry n k) + 2 ^ k := by rw [ih]
        _ = _ := by ring

/-- One step of `T` on `x + 2 y`. -/
theorem T_add_two_mul (x y : ℕ) :
    T (x + 2 * y) = T x + (if x % 2 = 0 then y else 3 * y) := by
  unfold T
  by_cases h : x % 2 = 0
  · have h' : (x + 2 * y) % 2 = 0 := by omega
    rw [if_pos h, if_pos h', if_pos h]; omega
  · have h' : ¬ ((x + 2 * y) % 2 = 0) := by omega
    rw [if_neg h, if_neg h', if_neg h]; omega

/-- Terras periodicity, in the form needed for the induction. -/
theorem periodic_aux (n m : ℕ) :
    ∀ j d : ℕ, T^[j] (n + 2 ^ (j + d) * m)
      = T^[j] n + 3 ^ (oddCount n j) * (2 ^ d * m) := by
  intro j
  induction j with
  | zero => intro d; simp [oddCount]
  | succ j ih =>
    intro d
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply']
    have e : n + 2 ^ (j + 1 + d) * m = n + 2 ^ (j + (d + 1)) * m := by
      congr 2; ring
    rw [e, ih (d + 1)]
    have e2 : 3 ^ (oddCount n j) * (2 ^ (d + 1) * m)
        = 2 * (3 ^ (oddCount n j) * (2 ^ d * m)) := by ring
    rw [e2, T_add_two_mul]
    rcases Nat.mod_two_eq_zero_or_one (T^[j] n) with h | h
    · have ho : oddCount n (j + 1) = oddCount n j := by simp [oddCount, h]
      rw [if_pos h, ho]
    · have h1 : ¬ ((T^[j] n) % 2 = 0) := by omega
      have ho : oddCount n (j + 1) = oddCount n j + 1 := by simp [oddCount, h]
      rw [if_neg h1, ho]
      ring

/-- Terras periodicity: `T^k (n + 2^k m) = T^k n + 3^a m`. -/
theorem periodic (n m k : ℕ) :
    T^[k] (n + 2 ^ k * m) = T^[k] n + 3 ^ (oddCount n k) * m := by
  have := periodic_aux n m k 0
  simpa using this

/-- The first `k` parities of `n + 2^k m` and of `n` agree. -/
theorem parity_periodic (n m k j : ℕ) (hj : j < k) :
    (T^[j] (n + 2 ^ k * m)) % 2 = (T^[j] n) % 2 := by
  obtain ⟨d, rfl⟩ : ∃ d, k = j + (d + 1) := ⟨k - j - 1, by omega⟩
  rw [periodic_aux n m j (d + 1)]
  have : 3 ^ (oddCount n j) * (2 ^ (d + 1) * m)
      = 2 * (3 ^ (oddCount n j) * (2 ^ d * m)) := by ring
  rw [this]; omega

/-- The count of odd steps among the first `k` is a function of `n mod 2^k`. -/
theorem oddCount_periodic (n m k : ℕ) :
    ∀ j, j ≤ k → oddCount (n + 2 ^ k * m) j = oddCount n j := by
  intro j
  induction j with
  | zero => intro _; rfl
  | succ j ih =>
    intro hj
    simp only [oddCount]
    rw [ih (by omega), parity_periodic n m k j (by omega)]

theorem three_pow_mod_two (a : ℕ) : 3 ^ a % 2 = 1 := by
  induction a with
  | zero => rfl
  | succ a ih => rw [pow_succ, Nat.mul_mod, ih]

/-- Of the two lifts `r` and `r + 2^k` of a residue, exactly one has `T^k` odd. -/
theorem forced_bit (r k : ℕ) :
    (T^[k] (r + 2 ^ k)) % 2 ≠ (T^[k] r) % 2 := by
  have h := periodic r 1 k
  rw [mul_one, mul_one] at h
  rw [h]
  have := three_pow_mod_two (oddCount r k)
  omega

/-- Terras bijection, injectivity: the first `k` parities determine `n mod 2^k`. -/
theorem parity_injective (k : ℕ) :
    ∀ n n' : ℕ, (∀ j, j < k → (T^[j] n) % 2 = (T^[j] n') % 2) →
      n % 2 ^ k = n' % 2 ^ k := by
  induction k with
  | zero => intro n n' _; simp [Nat.mod_one]
  | succ k ih =>
    intro n n' h
    have hk : n % 2 ^ k = n' % 2 ^ k := ih n n' (fun j hj => h j (by omega))
    -- write both as r + 2^k q
    set r := n % 2 ^ k with hr
    have hn : n = r + 2 ^ k * (n / 2 ^ k) := by
      rw [hr]; exact (Nat.mod_add_div n (2 ^ k)).symm
    have hn' : n' = r + 2 ^ k * (n' / 2 ^ k) := by
      rw [hk]; exact (Nat.mod_add_div n' (2 ^ k)).symm
    have hp := h k (by omega)
    rw [hn, hn', periodic, periodic] at hp
    have h3 := three_pow_mod_two (oddCount r k)
    have hq : (n / 2 ^ k) % 2 = (n' / 2 ^ k) % 2 := by
      have e1 : (T^[k] r + 3 ^ (oddCount r k) * (n / 2 ^ k)) % 2
          = (T^[k] r % 2 + (n / 2 ^ k) % 2) % 2 := by
        rw [Nat.add_mod, Nat.mul_mod, h3, one_mul, Nat.mod_mod]
      have e2 : (T^[k] r + 3 ^ (oddCount r k) * (n' / 2 ^ k)) % 2
          = (T^[k] r % 2 + (n' / 2 ^ k) % 2) % 2 := by
        rw [Nat.add_mod, Nat.mul_mod, h3, one_mul, Nat.mod_mod]
      rw [e1, e2] at hp
      omega
    -- conclude modulo 2^(k+1)
    have key : ∀ x : ℕ, x % 2 ^ (k + 1) = x % 2 ^ k + 2 ^ k * ((x / 2 ^ k) % 2) := by
      intro x
      rw [pow_succ, Nat.mod_mul]
    rw [key n, key n', hq, ← hr, hk]

/-- A ballot step: if the coefficient `3^a / 2^k` exceeds one, the orbit is above its start. -/
theorem ballot_above (n k : ℕ) (hn : 0 < n) (h : 2 ^ k < 3 ^ (oddCount n k)) :
    n < T^[k] n := by
  have ha := affine n k
  have h1 : 2 ^ k * n < 2 ^ k * T^[k] n := by
    calc 2 ^ k * n < 3 ^ (oddCount n k) * n := Nat.mul_lt_mul_of_pos_right h hn
      _ ≤ 3 ^ (oddCount n k) * n + carry n k := Nat.le_add_right _ _
      _ = 2 ^ k * T^[k] n := ha.symm
  exact Nat.lt_of_mul_lt_mul_left h1

/-- Descent: if `3^a n + C < 2^k n` then `T^k n < n`. -/
theorem descends (n k : ℕ) (h : 3 ^ (oddCount n k) * n + carry n k < 2 ^ k * n) :
    T^[k] n < n := by
  have ha := affine n k
  rw [← ha] at h
  exact Nat.lt_of_mul_lt_mul_left h

/-- `n` is a ballot point: the coefficient stays above one at every positive time. -/
def Ballot (n : ℕ) : Prop := ∀ k, 1 ≤ k → 2 ^ k < 3 ^ (oddCount n k)

/-- The orbit of a positive ballot point never returns to its start or below. -/
theorem ballot_orbit_above {n : ℕ} (hn : 0 < n) (hb : Ballot n) :
    ∀ k, 1 ≤ k → n < T^[k] n :=
  fun k hk => ballot_above n k hn (hb k hk)

theorem T_one : T 1 = 2 := by decide
theorem T_two : T 2 = 1 := by decide

/-- The Collatz conjecture, for the accelerated map. -/
def CollatzConjecture : Prop := ∀ n, 0 < n → ∃ k, T^[k] n = 1

/-- The "Global Carry" of the ledger: no positive integer is a ballot point. -/
def GlobalCarry : Prop := ∀ n, 0 < n → ¬ Ballot n

/-- The Collatz conjecture implies the Global Carry. -/
theorem collatz_imp_no_ballot (hC : CollatzConjecture) : GlobalCarry := by
  intro n hn hb
  obtain ⟨k, hk⟩ := hC n hn
  rcases Nat.eq_zero_or_pos k with h0 | hpos
  · -- n = 1, and T^[2] 1 = 1 is not above 1
    subst h0
    simp only [Function.iterate_zero, id_eq] at hk
    subst hk
    have := ballot_orbit_above (n := 1) (by norm_num) hb 2 (by norm_num)
    have e : T^[2] 1 = 1 := by decide
    omega
  · have := ballot_orbit_above hn hb k hpos
    omega

/-! ### Terras' theorem as a bijection -/

/-- The parity vector of length `K` of `n`. -/
def parityVec (K n : ℕ) : Fin K → Bool := fun j => decide ((T^[j.val] n) % 2 = 1)

theorem parityVec_injective (K : ℕ) :
    Function.Injective (fun n : Fin (2 ^ K) => parityVec K n.val) := by
  intro a b h
  have h2 : ∀ j, j < K → (T^[j] a.val) % 2 = (T^[j] b.val) % 2 := by
    intro j hj
    have h3 := congrFun h ⟨j, hj⟩
    simp only [parityVec, decide_eq_decide] at h3
    rcases Nat.mod_two_eq_zero_or_one (T^[j] a.val) with ha | ha <;>
      rcases Nat.mod_two_eq_zero_or_one (T^[j] b.val) with hb | hb <;>
      simp_all
  have h4 := parity_injective K a.val b.val h2
  rw [Nat.mod_eq_of_lt a.isLt, Nat.mod_eq_of_lt b.isLt] at h4
  exact Fin.ext h4

/-- Terras: `n ↦ (parities of n, T n, …, T^[K-1] n)` is a bijection from the
integers below `2^K` onto the binary words of length `K`. -/
theorem parityVec_bijective (K : ℕ) :
    Function.Bijective (fun n : Fin (2 ^ K) => parityVec K n.val) := by
  rw [Fintype.bijective_iff_injective_and_card]
  exact ⟨parityVec_injective K, by simp⟩

-- A sanity check: `27` reaches `1` in `70` steps of the accelerated map.
set_option maxRecDepth 100000 in
example : T^[70] 27 = 1 := by decide

end Collatz

/-! ## Sign-blindness: over the integers `-1` is a ballot point. -/

namespace Collatz.Int

/-- The accelerated map on the integers. -/
def T (n : ℤ) : ℤ := if n % 2 = 0 then n / 2 else (3 * n + 1) / 2

def oddCount (n : ℤ) : ℕ → ℕ
  | 0 => 0
  | k + 1 => oddCount n k + ((T^[k] n) % 2).toNat

theorem T_neg_one : T (-1) = -1 := by decide

theorem iterate_neg_one (k : ℕ) : T^[k] (-1) = -1 := by
  induction k with
  | zero => rfl
  | succ k ih => rw [Function.iterate_succ_apply', ih, T_neg_one]

theorem oddCount_neg_one (k : ℕ) : oddCount (-1) k = k := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have e : ((-1 : ℤ) % 2).toNat = 1 := by decide
    simp only [oddCount, ih, iterate_neg_one, e]

/-- `-1` satisfies the ballot condition at every positive time. -/
theorem ballot_neg_one : ∀ k, 1 ≤ k → 2 ^ k < 3 ^ (oddCount (-1) k) := by
  intro k hk
  rw [oddCount_neg_one]
  exact Nat.pow_lt_pow_left (by norm_num) (by omega)

end Collatz.Int
