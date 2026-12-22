import Mathlib
import CollatzCore.Atoms

/-!
# Words and predecessors (ledger Section 36, Lemma 36.1)

An odd step of the Syracuse map sends an odd `n` to the odd `m` with `3 * n + 1 = 2 ^ v * m`;
`v` is the valuation of the step. `Chain n vs a` says that the steps with valuations `vs`, in the
order of the orbit, lead from `n` to `a` through odd numbers.

* `chain_eq`: a chain satisfies `3 ^ d * n + Bv vs = 2 ^ A * a`, with `d` the number of steps and
  `A` the sum of the valuations.
* `chain_of_eq`: conversely, for positive valuations and an odd `a`, that one equation gives the
  whole chain: every division by `2 ^ v` is exact and every intermediate value is odd.

So the odd `n` that reach `a` in `d` steps with total valuation `A` are exactly the numbers
`(2 ^ A * a - Bv vs) / 3 ^ d`, one for each word `vs` of length `d` and sum `A` whose offset is
congruent to `2 ^ A * a` modulo `3 ^ d`. The counting and the probability estimates of Section 36
are not formalised.
-/

namespace Collatz.Atoms

/-- The odd steps with valuations `vs` lead from `n` to `a`, through odd values. -/
def Chain : ℕ → List ℕ → ℕ → Prop
  | n, [], a => n = a
  | n, v :: l, a => ∃ m, 3 * n + 1 = 2 ^ v * m ∧ m % 2 = 1 ∧ Chain m l a

theorem chain_eq : ∀ (vs : List ℕ) (n a : ℕ), Chain n vs a →
    3 ^ vs.length * n + Bv vs = 2 ^ vs.sum * a := by
  intro vs
  induction vs with
  | nil =>
    intro n a h
    have h' : n = a := h
    simp [Bv, h']
  | cons v l ih =>
    intro n a h
    obtain ⟨m, hm, _, hc⟩ := h
    have hrec := ih m a hc
    simp only [List.length_cons, List.sum_cons, Bv]
    rw [pow_succ, pow_add]
    calc 3 ^ l.length * 3 * n + (2 ^ v * Bv l + 3 ^ l.length)
        = 3 ^ l.length * (3 * n + 1) + 2 ^ v * Bv l := by ring
      _ = 3 ^ l.length * (2 ^ v * m) + 2 ^ v * Bv l := by rw [hm]
      _ = 2 ^ v * (3 ^ l.length * m + Bv l) := by ring
      _ = 2 ^ v * (2 ^ l.sum * a) := by rw [hrec]
      _ = 2 ^ v * 2 ^ l.sum * a := by ring

theorem chain_of_eq : ∀ (vs : List ℕ) (n a : ℕ), (∀ v ∈ vs, 1 ≤ v) → a % 2 = 1 →
    3 ^ vs.length * n + Bv vs = 2 ^ vs.sum * a → Chain n vs a := by
  intro vs
  induction vs with
  | nil =>
    intro n a _ _ h
    have h' : n = a := by simpa [Bv] using h
    exact h'
  | cons v l ih =>
    intro n a hpos ha h
    have hl : ∀ x ∈ l, 1 ≤ x := fun x hx => hpos x (by simp [hx])
    simp only [List.length_cons, List.sum_cons, Bv] at h
    rw [pow_succ, pow_add] at h
    have h' : 3 ^ l.length * (3 * n + 1) + 2 ^ v * Bv l = 2 ^ v * (2 ^ l.sum * a) := by
      calc 3 ^ l.length * (3 * n + 1) + 2 ^ v * Bv l
          = 3 ^ l.length * 3 * n + (2 ^ v * Bv l + 3 ^ l.length) := by ring
        _ = 2 ^ v * 2 ^ l.sum * a := h
        _ = 2 ^ v * (2 ^ l.sum * a) := by ring
    have hdvd : 2 ^ v ∣ 3 ^ l.length * (3 * n + 1) := by
      have h2 : 2 ^ v ∣ 3 ^ l.length * (3 * n + 1) + 2 ^ v * Bv l := ⟨_, h'⟩
      exact (Nat.dvd_add_iff_left (Dvd.intro (Bv l) rfl)).mpr h2
    have hcop : Nat.Coprime (2 ^ v) (3 ^ l.length) := Nat.Coprime.pow _ _ (by decide)
    obtain ⟨m, hm⟩ := hcop.dvd_of_dvd_mul_left hdvd
    have key : 3 ^ l.length * m + Bv l = 2 ^ l.sum * a := by
      have h3 : 2 ^ v * (3 ^ l.length * m + Bv l) = 2 ^ v * (2 ^ l.sum * a) := by
        rw [← h', hm]; ring
      exact Nat.eq_of_mul_eq_mul_left (by positivity) h3
    refine ⟨m, hm, ?_, ih m a hl ha key⟩
    by_cases hnil : l = []
    · subst hnil
      simp [Bv] at key
      omega
    · have hB := Bv_odd l hnil hl
      have hS : 1 ≤ l.sum := by
        cases l with
        | nil => exact absurd rfl hnil
        | cons x l' =>
          have hx : 1 ≤ x := hl x (by simp)
          simp only [List.sum_cons]
          omega
      obtain ⟨s, hs⟩ : ∃ s, l.sum = s + 1 := ⟨l.sum - 1, by omega⟩
      rw [hs, pow_succ] at key
      have key2 : 3 ^ l.length * m + Bv l = 2 * (2 ^ s * a) := by rw [key]; ring
      have hodd : (3 ^ l.length * m) % 2 = 1 := by omega
      exact Nat.odd_iff.mp (Nat.odd_mul.mp (Nat.odd_iff.mpr hodd)).2

/-- The two directions together. -/
theorem chain_iff (vs : List ℕ) (n a : ℕ) (hpos : ∀ v ∈ vs, 1 ≤ v) (ha : a % 2 = 1) :
    Chain n vs a ↔ 3 ^ vs.length * n + Bv vs = 2 ^ vs.sum * a :=
  ⟨chain_eq vs n a, chain_of_eq vs n a hpos ha⟩

/-! ## The same over the integers, for the maps `3x + k`

For an odd integer `k` an odd step sends an odd integer `n` to the odd `m` with
`3 * n + k = 2 ^ v * m`. The equation becomes `3 ^ d * n + k * Bv vs = 2 ^ A * a`, and nothing about
signs is used: for `k = 1` and a negative `a` every `n` is negative, and for `k > 1` a positive `a`
can have negative predecessors. -/

/-- The odd steps of `3x + k` with valuations `vs` lead from `n` to `a`, through odd integers. -/
def ChainZ (k : ℤ) : ℤ → List ℕ → ℤ → Prop
  | n, [], a => n = a
  | n, v :: l, a => ∃ m, 3 * n + k = 2 ^ v * m ∧ m % 2 = 1 ∧ ChainZ k m l a

theorem chainZ_eq (k : ℤ) : ∀ (vs : List ℕ) (n a : ℤ), ChainZ k n vs a →
    3 ^ vs.length * n + k * (Bv vs : ℤ) = 2 ^ vs.sum * a := by
  intro vs
  induction vs with
  | nil =>
    intro n a h
    have h' : n = a := h
    simp [Bv, h']
  | cons v l ih =>
    intro n a h
    obtain ⟨m, hm, _, hc⟩ := h
    have hrec := ih m a hc
    simp only [List.length_cons, List.sum_cons, Bv]
    push_cast
    rw [pow_succ, pow_add]
    linear_combination (3 : ℤ) ^ l.length * hm + (2 : ℤ) ^ v * hrec

theorem chainZ_of_eq (k : ℤ) (hk : k % 2 = 1) : ∀ (vs : List ℕ) (n a : ℤ),
    (∀ v ∈ vs, 1 ≤ v) → a % 2 = 1 →
    3 ^ vs.length * n + k * (Bv vs : ℤ) = 2 ^ vs.sum * a → ChainZ k n vs a := by
  intro vs
  induction vs with
  | nil =>
    intro n a _ _ h
    have h' : n = a := by simpa [Bv] using h
    exact h'
  | cons v l ih =>
    intro n a hpos ha h
    have hl : ∀ x ∈ l, 1 ≤ x := fun x hx => hpos x (by simp [hx])
    simp only [List.length_cons, List.sum_cons, Bv] at h
    push_cast at h
    rw [pow_succ, pow_add] at h
    have h' : (3 : ℤ) ^ l.length * (3 * n + k)
        = 2 ^ v * (2 ^ l.sum * a - k * (Bv l : ℤ)) := by linear_combination h
    have hcop : IsCoprime ((2 : ℤ) ^ v) ((3 : ℤ) ^ l.length) :=
      IsCoprime.pow ⟨-1, 1, by norm_num⟩
    obtain ⟨m, hm⟩ := hcop.dvd_of_dvd_mul_left (Dvd.intro _ h'.symm)
    have key : (3 : ℤ) ^ l.length * m + k * (Bv l : ℤ) = 2 ^ l.sum * a := by
      have h3 : (2 : ℤ) ^ v * (3 ^ l.length * m + k * (Bv l : ℤ)) = 2 ^ v * (2 ^ l.sum * a) := by
        linear_combination h - (3 : ℤ) ^ l.length * hm
      exact mul_left_cancel₀ (pow_ne_zero _ two_ne_zero) h3
    refine ⟨m, hm, ?_, ih m a hl ha key⟩
    by_cases hnil : l = []
    · subst hnil
      simp [Bv] at key
      rw [key]; exact ha
    · have hB : Odd ((Bv l : ℕ) : ℤ) := by
        obtain ⟨t, ht⟩ := Nat.odd_iff.mpr (Bv_odd l hnil hl)
        exact ⟨(t : ℤ), by exact_mod_cast ht⟩
      have hk' : Odd k := Int.odd_iff.mpr hk
      have hS : 1 ≤ l.sum := by
        cases l with
        | nil => exact absurd rfl hnil
        | cons x l' =>
          have hx : 1 ≤ x := hl x (by simp)
          simp only [List.sum_cons]
          omega
      obtain ⟨s, hs⟩ : ∃ s, l.sum = s + 1 := ⟨l.sum - 1, by omega⟩
      have hE : Even ((2 : ℤ) ^ l.sum * a) := by
        rw [hs, pow_succ]
        exact ⟨2 ^ s * a, by ring⟩
      have h3m : Odd ((3 : ℤ) ^ l.length * m) := by
        have e : (3 : ℤ) ^ l.length * m = 2 ^ l.sum * a - k * (Bv l : ℤ) := by
          linear_combination key
        rw [e]
        exact hE.sub_odd (hk'.mul hB)
      exact Int.odd_iff.mp (Int.odd_mul.mp h3m).2

/-- The two directions together, over the integers and for every odd `k`. -/
theorem chainZ_iff (k : ℤ) (hk : k % 2 = 1) (vs : List ℕ) (n a : ℤ) (hpos : ∀ v ∈ vs, 1 ≤ v)
    (ha : a % 2 = 1) :
    ChainZ k n vs a ↔ 3 ^ vs.length * n + k * (Bv vs : ℤ) = 2 ^ vs.sum * a :=
  ⟨chainZ_eq k vs n a, chainZ_of_eq k hk vs n a hpos ha⟩

/-! ## Separation of residues (ledger Section 36, item 15, Step 5)

The deterministic core of the separation step: two words of the same length and the same total whose
offsets are below a modulus `M` and agree modulo `M` are the same word. In the ledger `M = 3 ^ n`, and the
size condition is where the analytic estimate is used; that estimate is not in Lean. -/

theorem eq_of_mod_eq_of_lt (M : ℕ) (l m : List ℕ) (hl : ∀ a ∈ l, 1 ≤ a) (hm : ∀ a ∈ m, 1 ≤ a)
    (hlen : l.length = m.length) (hsum : l.sum = m.sum) (hlM : Bv l < M) (hmM : Bv m < M)
    (hmod : Bv l % M = Bv m % M) : l = m := by
  rw [Nat.mod_eq_of_lt hlM, Nat.mod_eq_of_lt hmM] at hmod
  exact Bv_injective l m hl hm hlen hsum hmod

/-! ## Periodic runs of valuations

If the valuations along an orbit of `3x + k` repeat one word `vs` (length `K`, sum `A`) for `J` periods,
starting from `x 0`, then `2 ^ (A * J)` divides `(2 ^ A - 3 ^ K) * x 0 - k * Bv vs`. That integer is zero
exactly when `x 0` is the periodic point of the word. So a point that is not periodic can follow a word for
at most `log2 |(2 ^ A - 3 ^ K) * x 0 - k * Bv vs| / A` periods, and an orbit that follows it for ever is a
cycle. Applied to a tail of an orbit: a divergent orbit cannot have an eventually periodic sequence of
valuations. No sign, parity or size condition is used. -/

theorem periodic_run_eq (k : ℤ) (vs : List ℕ) (x : ℕ → ℤ) :
    ∀ J, (∀ j, j < J → ChainZ k (x j) vs (x (j + 1))) →
      (2 : ℤ) ^ (vs.sum * J) * ((2 ^ vs.sum - 3 ^ vs.length) * x J - k * (Bv vs : ℤ))
        = 3 ^ (vs.length * J) * ((2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ)) := by
  intro J
  induction J with
  | zero => intro _; simp
  | succ J ih =>
    intro h
    have e := chainZ_eq k vs _ _ (h J (Nat.lt_succ_self J))
    have ih' := ih (fun j hj => h j (Nat.lt_succ_of_lt hj))
    rw [Nat.mul_succ, Nat.mul_succ, pow_add, pow_add]
    linear_combination (-((2 : ℤ) ^ (vs.sum * J) * ((2 : ℤ) ^ vs.sum - 3 ^ vs.length))) * e
      + (3 : ℤ) ^ vs.length * ih'

/-- A run of `J` periods forces a power of two into the defect of the starting point. -/
theorem periodic_run_dvd (k : ℤ) (vs : List ℕ) (x : ℕ → ℤ) (J : ℕ)
    (h : ∀ j, j < J → ChainZ k (x j) vs (x (j + 1))) :
    (2 : ℤ) ^ (vs.sum * J) ∣ (2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ) := by
  have hcop : IsCoprime ((2 : ℤ) ^ (vs.sum * J)) ((3 : ℤ) ^ (vs.length * J)) :=
    IsCoprime.pow ⟨-1, 1, by norm_num⟩
  exact hcop.dvd_of_dvd_mul_left (Dvd.intro _ (periodic_run_eq k vs x J h))

/-- A run of `J` periods from a point that is not the periodic point of the word has
`2 ^ (A * J) ≤ |(2 ^ A - 3 ^ K) * x 0 - k * Bv vs|`. -/
theorem periodic_run_le (k : ℤ) (vs : List ℕ) (x : ℕ → ℤ) (J : ℕ)
    (h : ∀ j, j < J → ChainZ k (x j) vs (x (j + 1)))
    (hne : (2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ) ≠ 0) :
    2 ^ (vs.sum * J) ≤ ((2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ)).natAbs := by
  have hd := periodic_run_dvd k vs x J h
  have h1 := Int.natAbs_dvd_natAbs.mpr hd
  have h2 : ((2 : ℤ) ^ (vs.sum * J)).natAbs = 2 ^ (vs.sum * J) := by simp [Int.natAbs_pow]
  rw [h2] at h1
  exact Nat.le_of_dvd (Int.natAbs_pos.mpr hne) h1

/-- After `J + 1` periods of the word, the points one period apart agree modulo `2 ^ (A * J)`. For `k = 1`
this is Terras periodicity read along one orbit: the two points share their next `A * J` parities. -/
theorem periodic_run_congr (k : ℤ) (vs : List ℕ) (x : ℕ → ℤ) (J : ℕ)
    (h : ∀ j, j < J + 1 → ChainZ k (x j) vs (x (j + 1))) :
    (2 : ℤ) ^ (vs.sum * J) ∣ x 1 - x 0 := by
  have hd := periodic_run_dvd k vs x (J + 1) h
  have e := chainZ_eq k vs _ _ (h 0 (Nat.succ_pos J))
  have hy : (2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ) = 2 ^ vs.sum * (x 0 - x 1) := by
    linear_combination -e
  rw [hy, Nat.mul_succ, pow_add, mul_comm ((2 : ℤ) ^ (vs.sum * J))] at hd
  have h1 := (mul_dvd_mul_iff_left (pow_ne_zero vs.sum (two_ne_zero : (2 : ℤ) ≠ 0))).mp hd
  exact (dvd_sub_comm).mp h1

/-- An orbit of `3x + k` whose valuations repeat the word `vs` for ever is a cycle. -/
theorem periodic_valuations_fixed (k : ℤ) (vs : List ℕ) (hsum : 1 ≤ vs.sum) (x : ℕ → ℤ)
    (h : ∀ j, ChainZ k (x j) vs (x (j + 1))) : x 1 = x 0 := by
  have hy0 : (2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ) = 0 := by
    by_contra hne
    have h3 := periodic_run_le k vs x
      ((2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ)).natAbs (fun j _ => h j) hne
    have h4 : ((2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ)).natAbs
        < 2 ^ ((2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ)).natAbs := Nat.lt_two_pow_self
    have h5 : 2 ^ ((2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ)).natAbs
        ≤ 2 ^ (vs.sum * ((2 ^ vs.sum - 3 ^ vs.length) * x 0 - k * (Bv vs : ℤ)).natAbs) :=
      Nat.pow_le_pow_right (by norm_num) (Nat.le_mul_of_pos_left _ hsum)
    omega
  have hD : (2 : ℤ) ^ vs.sum - 3 ^ vs.length ≠ 0 := by
    intro hz
    have h2 : Even ((2 : ℤ) ^ vs.sum) := (Int.even_pow).mpr ⟨even_two, by omega⟩
    have h3 : Odd ((3 : ℤ) ^ vs.length) := Odd.pow (by decide)
    have : (2 : ℤ) ^ vs.sum = 3 ^ vs.length := by linarith
    rw [this] at h2
    exact (Int.not_even_iff_odd.mpr h3) h2
  have h1 := periodic_run_eq k vs x 1 (fun j _ => h j)
  simp only [Nat.mul_one] at h1
  rw [hy0, mul_zero] at h1
  have hy1 : (2 ^ vs.sum - 3 ^ vs.length) * x 1 - k * (Bv vs : ℤ) = 0 :=
    (mul_eq_zero.mp h1).resolve_left (pow_ne_zero _ two_ne_zero)
  have : ((2 : ℤ) ^ vs.sum - 3 ^ vs.length) * x 1 = (2 ^ vs.sum - 3 ^ vs.length) * x 0 := by
    linarith
  exact mul_left_cancel₀ hD this

end Collatz.Atoms
