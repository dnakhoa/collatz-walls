import Mathlib

/-!
# Labels of near-coincidences, and the step from an abc-type bound to an extent bound

The deterministic arithmetic behind Section 29 of the ledger.

* `Black h k B n`: the integer `n` is the label of the point `(k, B)` for the frequency `h`,
  that is `2 ^ B ∣ n`, `n ≡ h (mod 3 ^ k)` and `|n| < 2 ^ (-10) * 2 ^ B * 3 ^ k`.
* `label_unique`, `same_label_step`, `diff_label_step`, `exit_of_large_gap`, `bad_exit_gap`:
  the gap principle used by the chain argument.
* `extent_of_abc_pos`, `extent_of_abc_neg`: if `c ≤ rad (a b c) * E` for all coprime `a + b = c`,
  then `3 ^ v ∣ n - h` with `|n| = 2 ^ B0 * m0` forces `3 ^ v ≤ 6 * h ^ 2 * m0 * E`.

Nothing here bears on the Collatz conjecture; the abc-type bound is a hypothesis.
-/

namespace Collatz.Labels

/-- `(k, B)` is black with label `n` for the frequency `h`. -/
def Black (h : ℤ) (k B : ℕ) (n : ℤ) : Prop :=
  (2 : ℤ) ^ B ∣ n ∧ (3 : ℤ) ^ k ∣ n - h ∧ 1024 * |n| < 2 ^ B * 3 ^ k

theorem coprime_two_three_pow (B k : ℕ) : IsCoprime ((2 : ℤ) ^ B) ((3 : ℤ) ^ k) :=
  IsCoprime.pow ⟨-1, 1, by norm_num⟩

/-- Two integers divisible by `2 ^ B`, congruent modulo `3 ^ k` and of small size are equal
unless their difference is at least `2 ^ B * 3 ^ k`. -/
theorem sep {B k : ℕ} {n n' d : ℤ} (h2 : (2 : ℤ) ^ B ∣ n) (h2' : (2 : ℤ) ^ B ∣ n')
    (h3 : (3 : ℤ) ^ k ∣ n - d) (h3' : (3 : ℤ) ^ k ∣ n' - d) (hne : n ≠ n') :
    (2 : ℤ) ^ B * 3 ^ k ≤ |n| + |n'| := by
  have d2 : (2 : ℤ) ^ B ∣ n - n' := dvd_sub h2 h2'
  have d3 : (3 : ℤ) ^ k ∣ n - n' := by
    have e : n - n' = (n - d) - (n' - d) := by ring
    rw [e]
    exact dvd_sub h3 h3'
  have dd : (2 : ℤ) ^ B * 3 ^ k ∣ n - n' := (coprime_two_three_pow B k).mul_dvd d2 d3
  have hpos : 0 < |n - n'| := abs_pos.mpr (sub_ne_zero.mpr hne)
  have hle : (2 : ℤ) ^ B * 3 ^ k ≤ |n - n'| := Int.le_of_dvd hpos ((dvd_abs _ _).mpr dd)
  exact hle.trans (abs_sub n n')

/-- A point has at most one label. -/
theorem label_unique {h : ℤ} {k B : ℕ} {n n' : ℤ} (hn : Black h k B n) (hn' : Black h k B n') :
    n = n' := by
  obtain ⟨h2, h3, hs⟩ := hn
  obtain ⟨h2', h3', hs'⟩ := hn'
  by_contra hne
  have := sep h2 h2' h3 h3' hne
  have hP : (0 : ℤ) < 2 ^ B * 3 ^ k := by positivity
  linarith

/-- Lemma (a): the same label two columns on and `g` rows down forces `2 ^ g * ρ < 9 ε₀`. -/
theorem same_label_step {h : ℤ} {k B g : ℕ} {n : ℤ} (hg : g ≤ B)
    (hn' : Black h (k + 2) (B - g) n) : 1024 * 2 ^ g * |n| < 9 * (2 ^ B * 3 ^ k) := by
  obtain ⟨-, -, hs⟩ := hn'
  have e : (2 : ℤ) ^ B = 2 ^ (B - g) * 2 ^ g := by
    rw [← pow_add, Nat.sub_add_cancel hg]
  have hg0 : (0 : ℤ) < 2 ^ g := by positivity
  have := mul_lt_mul_of_pos_right hs hg0
  rw [e]
  ring_nf at this ⊢
  linarith

/-- Lemma (b): a different label two columns on and `g` rows down forces
`2 ^ g * ρ > 1 - 9 ε₀`. -/
theorem diff_label_step {h : ℤ} {k B g : ℕ} {n n' : ℤ} (hg : g ≤ B) (hn : Black h k B n)
    (hn' : Black h (k + 2) (B - g) n') (hne : n ≠ n') :
    1015 * (2 ^ B * 3 ^ k) < 1024 * 2 ^ g * |n| := by
  obtain ⟨h2, h3, hs⟩ := hn
  obtain ⟨h2', h3', hs'⟩ := hn'
  have e : (2 : ℤ) ^ B = 2 ^ (B - g) * 2 ^ g := by
    rw [← pow_add, Nat.sub_add_cancel hg]
  have h2s : (2 : ℤ) ^ (B - g) ∣ n := (pow_dvd_pow 2 (Nat.sub_le B g)).trans h2
  have h3s : (3 : ℤ) ^ k ∣ n' - h := (pow_dvd_pow 3 (Nat.le_add_right k 2)).trans h3'
  have hsep := sep h2s h2' h3 h3s hne
  have hs'' : 1024 * |n'| < 9 * (2 ^ (B - g) * 3 ^ k) := by
    have : (2 : ℤ) ^ (B - g) * 3 ^ (k + 2) = 9 * (2 ^ (B - g) * 3 ^ k) := by ring
    linarith
  have hQ : 1015 * ((2 : ℤ) ^ (B - g) * 3 ^ k) < 1024 * |n| := by linarith
  have hg0 : (0 : ℤ) < 2 ^ g := by positivity
  have := mul_lt_mul_of_pos_right hQ hg0
  rw [e]
  ring_nf at this ⊢
  linarith

/-- First deterministic fact: a gap `g ≥ γ` ends the block, where `2 ^ γ * ρ ≥ 9 ε₀`. -/
theorem exit_of_large_gap {h : ℤ} {k B g γ : ℕ} {n : ℤ} (hg : g ≤ B) (hγg : γ ≤ g)
    (hγ : 9 * (2 ^ B * 3 ^ k) ≤ 1024 * 2 ^ γ * |n|) : ¬ Black h (k + 2) (B - g) n := by
  intro hb
  have h1 := same_label_step hg hb
  have h2 : (2 : ℤ) ^ γ ≤ 2 ^ g := pow_le_pow_right₀ (by norm_num) hγg
  have h3 : (2 : ℤ) ^ γ * |n| ≤ 2 ^ g * |n| := mul_le_mul_of_nonneg_right h2 (abs_nonneg n)
  linarith

/-- Second deterministic fact: landing on a different label needs `g ≥ γ + 6`, where `γ` is
least with `2 ^ γ * ρ ≥ 9 ε₀`. -/
theorem bad_exit_gap {h : ℤ} {k B g γ : ℕ} {n n' : ℤ} (hg : g ≤ B) (hγ1 : 1 ≤ γ)
    (hn : Black h k B n) (hn' : Black h (k + 2) (B - g) n') (hne : n ≠ n')
    (hγ : 1024 * 2 ^ (γ - 1) * |n| < 9 * (2 ^ B * 3 ^ k)) : γ + 6 ≤ g := by
  by_contra hlt
  have hle : g ≤ γ - 1 + 6 := by omega
  have h1 := diff_label_step hg hn hn' hne
  have h2 : (2 : ℤ) ^ g ≤ 2 ^ (γ - 1 + 6) := pow_le_pow_right₀ (by norm_num) hle
  have h3 : (2 : ℤ) ^ (γ - 1 + 6) = 64 * 2 ^ (γ - 1) := by rw [pow_add]; ring
  have h4 : (2 : ℤ) ^ g * |n| ≤ 64 * 2 ^ (γ - 1) * |n| := by
    rw [← h3]
    exact mul_le_mul_of_nonneg_right h2 (abs_nonneg n)
  have hP : (0 : ℤ) < 2 ^ B * 3 ^ k := by positivity
  linarith

/-- A label that is still alive at column `k'` has `3 ^ k' ∣ n - h`; so a bound
`v₃(n - h) ≤ k + X` at its first column `k` bounds the columns it can reach. -/
theorem extent {h : ℤ} {k k' B B' X : ℕ} {n : ℤ} (hn' : Black h k' B' n)
    (hE : ∀ j : ℕ, (3 : ℤ) ^ j ∣ n - h → j ≤ k + X) : k' ≤ k + X :=
  hE k' hn'.2.1

/-! ## From an abc-type bound to the extent bound -/

/-- The radical of a natural number. -/
def rad (n : ℕ) : ℕ := ∏ p ∈ n.primeFactors, p

theorem rad_pos (n : ℕ) : 0 < rad n :=
  Finset.prod_pos fun _ hp => (Nat.prime_of_mem_primeFactors hp).pos

theorem rad_le {n : ℕ} (hn : n ≠ 0) : rad n ≤ n :=
  Nat.le_of_dvd (Nat.pos_of_ne_zero hn) (Nat.prod_primeFactors_dvd n)

theorem rad_mono {a b : ℕ} (hab : a ∣ b) (hb : b ≠ 0) : rad a ≤ rad b := by
  unfold rad
  apply Finset.prod_le_prod_of_subset_of_one_le' (Nat.primeFactors_mono hab hb)
  intro p hp _
  exact (Nat.prime_of_mem_primeFactors hp).one_le

theorem rad_mul_le {a b : ℕ} (ha : a ≠ 0) (hb : b ≠ 0) : rad (a * b) ≤ rad a * rad b := by
  unfold rad
  rw [Nat.primeFactors_mul ha hb, ← Finset.prod_union_inter]
  apply Nat.le_mul_of_pos_right
  exact Finset.prod_pos fun _ hp =>
    (Nat.prime_of_mem_primeFactors (Finset.mem_inter.mp hp).1).pos

theorem rad_three_pow_le (v : ℕ) : rad (3 ^ v) ≤ 3 := by
  rcases Nat.eq_zero_or_pos v with h | h
  · subst h
    simp [rad]
  · unfold rad
    rw [Nat.primeFactors_prime_pow (by omega) Nat.prime_three]
    simp

theorem rad_two_pow_le (v : ℕ) : rad (2 ^ v) ≤ 2 := by
  rcases Nat.eq_zero_or_pos v with h | h
  · subst h
    simp [rad]
  · unfold rad
    rw [Nat.primeFactors_prime_pow (by omega) Nat.prime_two]
    simp

/-- The hypothesis: the abc-type bound with error factor `E` for the one coprime triple
`a' + b' = c'` obtained from `a` and `b` by dividing out their gcd.  It is stated for the triple in
hand on purpose: a bound with one fixed `E` for all coprime triples is false (the ratio `c / rad (abc)`
is unbounded), so a hypothesis of that form could never be met. -/
def AbcAt (E a b : ℕ) : Prop :=
  a / Nat.gcd a b + b / Nat.gcd a b ≤
    rad (a / Nat.gcd a b * (b / Nat.gcd a b) * (a / Nat.gcd a b + b / Nat.gcd a b)) * E

/-- Without coprimality one loses the factor `gcd a b`. -/
theorem abc_gcd {E a b : ℕ} (habc : AbcAt E a b) (ha : 0 < a) (hb : 0 < b) :
    a + b ≤ Nat.gcd a b * (rad (a * b * (a + b)) * E) := by
  have hg : 0 < Nat.gcd a b := Nat.gcd_pos_of_pos_left b ha
  have h1 : a / Nat.gcd a b + b / Nat.gcd a b ≤
      rad (a / Nat.gcd a b * (b / Nat.gcd a b) * (a / Nat.gcd a b + b / Nat.gcd a b)) * E := habc
  have ha' : a = a / Nat.gcd a b * Nat.gcd a b := (Nat.div_mul_cancel (Nat.gcd_dvd_left a b)).symm
  have hb' : b = b / Nat.gcd a b * Nat.gcd a b := (Nat.div_mul_cancel (Nat.gcd_dvd_right a b)).symm
  generalize a / Nat.gcd a b = a' at h1 ha' hb'
  generalize b / Nat.gcd a b = b' at h1 ha' hb'
  generalize Nat.gcd a b = g at hg ha' hb'
  have ha'pos : 0 < a' := by
    rcases Nat.eq_zero_or_pos a' with h | h
    · rw [h] at ha'; omega
    · exact h
  have hb'pos : 0 < b' := by
    rcases Nat.eq_zero_or_pos b' with h | h
    · rw [h] at hb'; omega
    · exact h
  have hdvd : a' * b' * (a' + b') ∣ a * b * (a + b) := by
    refine ⟨g ^ 3, ?_⟩
    rw [ha', hb']
    ring
  have hne : a * b * (a + b) ≠ 0 := by positivity
  have h2 : rad (a' * b' * (a' + b')) ≤ rad (a * b * (a + b)) := rad_mono hdvd hne
  have h3 : a + b = g * (a' + b') := by
    rw [ha', hb']
    ring
  calc a + b = g * (a' + b') := h3
    _ ≤ g * (rad (a * b * (a + b)) * E) :=
        Nat.mul_le_mul_left g (h1.trans (Nat.mul_le_mul_right E h2))

/-- The radical of `h * (3 ^ v * u) * (2 ^ B0 * m0)` is at most `6 * h * u * m0`. -/
theorem rad_triple_le {h u m0 : ℕ} (v B0 : ℕ) (hh : 0 < h) (hu : 0 < u) (hm : 0 < m0) :
    rad (h * (3 ^ v * u) * (2 ^ B0 * m0)) ≤ 6 * h * u * m0 := by
  have e1 : rad (h * (3 ^ v * u) * (2 ^ B0 * m0))
      ≤ rad (h * (3 ^ v * u)) * rad (2 ^ B0 * m0) := rad_mul_le (by positivity) (by positivity)
  have e2 : rad (h * (3 ^ v * u)) ≤ rad h * rad (3 ^ v * u) :=
    rad_mul_le (by positivity) (by positivity)
  have e3 : rad (3 ^ v * u) ≤ rad (3 ^ v) * rad u := rad_mul_le (by positivity) (by positivity)
  have e4 : rad (2 ^ B0 * m0) ≤ rad (2 ^ B0) * rad m0 :=
    rad_mul_le (by positivity) (by positivity)
  have f1 : rad h ≤ h := rad_le (by omega)
  have f2 : rad u ≤ u := rad_le (by omega)
  have f3 : rad m0 ≤ m0 := rad_le (by omega)
  have f4 := rad_three_pow_le v
  have f5 := rad_two_pow_le B0
  calc rad (h * (3 ^ v * u) * (2 ^ B0 * m0))
      ≤ rad (h * (3 ^ v * u)) * rad (2 ^ B0 * m0) := e1
    _ ≤ (rad h * rad (3 ^ v * u)) * (rad (2 ^ B0) * rad m0) := Nat.mul_le_mul e2 e4
    _ ≤ (h * (3 * u)) * (2 * m0) :=
        Nat.mul_le_mul (Nat.mul_le_mul f1 (e3.trans (Nat.mul_le_mul f4 f2)))
          (Nat.mul_le_mul f5 f3)
    _ = 6 * h * u * m0 := by ring

/-- **Extent from abc, positive label.** If `n = 2 ^ B0 * m0 = h + 3 ^ v * u`, then
`3 ^ v ≤ 6 * h ^ 2 * m0 * E`. -/
theorem extent_of_abc_pos {E h u m0 v B0 : ℕ} (habc : AbcAt E h (3 ^ v * u)) (hh : 0 < h)
    (hu : 0 < u) (hm : 0 < m0) (heq : h + 3 ^ v * u = 2 ^ B0 * m0) :
    3 ^ v ≤ 6 * h ^ 2 * m0 * E := by
  have h1 := abc_gcd habc hh (by positivity)
  rw [heq] at h1
  have hgle : Nat.gcd h (3 ^ v * u) ≤ h := Nat.gcd_le_left _ hh
  have hrad := rad_triple_le (h := h) (u := u) (m0 := m0) v B0 hh hu hm
  have h2 : 2 ^ B0 * m0 ≤ h * (6 * h * u * m0 * E) :=
    h1.trans (Nat.mul_le_mul hgle (Nat.mul_le_mul_right E hrad))
  have h3 : 3 ^ v * u ≤ 2 ^ B0 * m0 := by omega
  have h4 : 3 ^ v * u ≤ (6 * h ^ 2 * m0 * E) * u := by
    calc 3 ^ v * u ≤ h * (6 * h * u * m0 * E) := h3.trans h2
      _ = (6 * h ^ 2 * m0 * E) * u := by ring
  exact Nat.le_of_mul_le_mul_right h4 hu

/-- **Extent from abc, negative label.** If `|n| = 2 ^ B0 * m0` and `h + |n| = 3 ^ v * u`, then
`3 ^ v ≤ 6 * h ^ 2 * m0 * E`. -/
theorem extent_of_abc_neg {E h u m0 v B0 : ℕ} (habc : AbcAt E h (2 ^ B0 * m0)) (hh : 0 < h)
    (hu : 0 < u) (hm : 0 < m0) (heq : h + 2 ^ B0 * m0 = 3 ^ v * u) :
    3 ^ v ≤ 6 * h ^ 2 * m0 * E := by
  have h1 := abc_gcd habc hh (by positivity)
  rw [heq] at h1
  have hgle : Nat.gcd h (2 ^ B0 * m0) ≤ h := Nat.gcd_le_left _ hh
  have hrad := rad_triple_le (h := h) (u := u) (m0 := m0) v B0 hh hu hm
  have hperm : h * (2 ^ B0 * m0) * (3 ^ v * u) = h * (3 ^ v * u) * (2 ^ B0 * m0) := by ring
  rw [hperm] at h1
  have h2 : 3 ^ v * u ≤ h * (6 * h * u * m0 * E) :=
    h1.trans (Nat.mul_le_mul hgle (Nat.mul_le_mul_right E hrad))
  have h4 : 3 ^ v * u ≤ (6 * h ^ 2 * m0 * E) * u := by
    calc 3 ^ v * u ≤ h * (6 * h * u * m0 * E) := h2
      _ = (6 * h ^ 2 * m0 * E) * u := by ring
  exact Nat.le_of_mul_le_mul_right h4 hu

end Collatz.Labels
