import CollatzCore.FromAtoms

/-!
# Three assumptions that give the conjecture (ledger Section 37)

**Nothing here proves the Collatz conjecture.** This file proves an implication: three named
statements, each a hypothesis, together give `CollatzConjecture`.

* `LinearCount c C` (assumption A, a *lower* bound): at least `c · x / a` odd integers up to `x`
  reach `a`, for every odd `a` not divisible by 3 and `x ≥ C · a`. It is the statement of
  Theorem 36.7 of the ledger, which is derived there from an unrefereed input; by
  `linearCount_of_atomCount` it follows from the atom count `AtomCount`.
* `VanishingDensity` (assumption U, an *upper* bound): for every `ε > 0`, every large enough `a` is
  reached by at most `ε · x` odd integers up to `x`, for arbitrarily large `x`. Not known.
* `NoOtherCycle` (assumption C): the only positive periodic points of `T` are 1 and 2. Not known;
  known for cycles below explicit, very large, sizes.

A and U together exclude unbounded orbits (`bounded_of_linearCount`): along an unbounded orbit the
integers reaching an early point also reach every later point, so the later points, which are
arbitrarily large, each keep a fixed positive share of all integers, against U. A bounded orbit ends
in a cycle (`reaches_per_of_bounded`), and C says which.
-/

namespace Collatz

open Classical in
/-- Assumption U: the share of integers that pass through `a` tends to 0 as `a` grows
(in the weak form: along some arbitrarily large `x`). -/
def VanishingDensity : Prop :=
  ∀ ε : ℚ, 0 < ε → ∃ a0 : ℕ, ∀ a : ℕ, a0 ≤ a → ∀ x0 : ℕ, ∃ x : ℕ, x0 ≤ x ∧
    (((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ Reaches n a)).card : ℚ) ≤ ε * x

/-- Assumption C: no positive cycle other than `1, 2`. -/
def NoOtherCycle : Prop := ∀ g : ℕ, 0 < g → g ∈ Per → g = 1 ∨ g = 2

theorem not_three_dvd_T {m : ℕ} (h : ¬ 3 ∣ m) : ¬ 3 ∣ T m := by
  rcases Nat.mod_two_eq_zero_or_one m with h2 | h2
  · have := T_even h2; omega
  · have := T_odd h2; omega

theorem not_three_dvd_iterate {m : ℕ} (h : ¬ 3 ∣ m) (k : ℕ) : ¬ 3 ∣ T^[k] m := by
  induction k with
  | zero => simpa using h
  | succ k ih => rw [Function.iterate_succ_apply']; exact not_three_dvd_T ih

/-- An unbounded orbit has, after any time `k0` and above any bound `B`, an odd value not divisible
by 3: the value just before the orbit first exceeds a large threshold. -/
theorem exists_large_good {n : ℕ} (hn : 0 < n) (hunb : ∀ B, ∃ k, B < T^[k] n) (B k0 : ℕ) :
    ∃ k, k0 < k ∧ B < T^[k] n ∧ T^[k] n % 2 = 1 ∧ ¬ 3 ∣ T^[k] n := by
  classical
  obtain ⟨k1, hk1⟩ := exists_iterate_not_three_dvd n hn
  obtain ⟨S, hS⟩ : ∃ S, S = ∑ i ∈ Finset.range (k0 + k1 + 3), T^[i] n := ⟨_, rfl⟩
  have hSle : ∀ i, i < k0 + k1 + 3 → T^[i] n ≤ S := fun i hi => by
    rw [hS]
    exact Finset.single_le_sum (f := fun i => T^[i] n) (fun _ _ => Nat.zero_le _)
      (Finset.mem_range.mpr hi)
  have hex := hunb (3 * B + 3 * S + 3)
  have hspec : 3 * B + 3 * S + 3 < T^[Nat.find hex] n := Nat.find_spec hex
  have hmin : ∀ m, m < Nat.find hex → ¬ (3 * B + 3 * S + 3 < T^[m] n) :=
    fun m hm => Nat.find_min hex hm
  generalize Nat.find hex = k at hspec hmin
  have hkbig : k0 + k1 + 3 ≤ k := by
    by_contra hlt
    have := hSle k (by omega)
    omega
  obtain ⟨j, hj⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
  have hprev : ¬ (3 * B + 3 * S + 3 < T^[j] n) := hmin j (by omega)
  rw [hj, Function.iterate_succ_apply'] at hspec
  have hodd : T^[j] n % 2 = 1 := by
    by_contra hne
    have he : T^[j] n % 2 = 0 := by omega
    have := T_even he
    omega
  have h2 := T_odd hodd
  refine ⟨j, by omega, by omega, hodd, ?_⟩
  have e : j = (j - k1) + k1 := by omega
  rw [e, Function.iterate_add_apply]
  exact not_three_dvd_iterate hk1 _

open Classical in
/-- Assumptions A and U exclude unbounded orbits. -/
theorem bounded_of_linearCount {c : ℚ} (hc : 0 < c) {C : ℕ} (H : LinearCount c C)
    (U : VanishingDensity) {n : ℕ} (hn : 0 < n) : ∃ B, ∀ k, T^[k] n ≤ B := by
  by_contra hcon
  have hunb : ∀ B, ∃ k, B < T^[k] n := by
    intro B
    by_contra h
    exact hcon ⟨B, fun k => by
      by_contra hk
      exact h ⟨k, by omega⟩⟩
  obtain ⟨k0, -, -, hodd0, h30⟩ := exists_large_good hn hunb 0 0
  have hy0pos : 0 < T^[k0] n := iterate_pos hn k0
  have hy0q : (0 : ℚ) < (T^[k0] n : ℚ) := by exact_mod_cast hy0pos
  obtain ⟨a0, ha0⟩ := U (c / (2 * (T^[k0] n : ℚ))) (by positivity)
  obtain ⟨k1, hk1, hbig, -, -⟩ := exists_large_good hn hunb a0 k0
  obtain ⟨x, hx, hUx⟩ := ha0 (T^[k1] n) (by omega) (C * T^[k0] n + 1)
  have hL := H (T^[k0] n) hodd0 h30 x (by omega)
  have hreach : ∃ r, T^[r] (T^[k0] n) = T^[k1] n := ⟨k1 - k0, by
    have e : k1 = (k1 - k0) + k0 := by omega
    rw [show T^[k1] n = T^[(k1 - k0) + k0] n by rw [← e], Function.iterate_add_apply]⟩
  have hsub : ((Finset.range (x + 1)).filter (fun m => m % 2 = 1 ∧ Reaches m (T^[k0] n))).card ≤
      ((Finset.range (x + 1)).filter (fun m => m % 2 = 1 ∧ Reaches m (T^[k1] n))).card := by
    apply Finset.card_le_card
    intro m hm
    simp only [Finset.mem_filter] at hm ⊢
    obtain ⟨r1, hr1⟩ := hm.2.2
    obtain ⟨r2, hr2⟩ := hreach
    exact ⟨hm.1, hm.2.1, ⟨r2 + r1, by rw [Function.iterate_add_apply, hr1, hr2]⟩⟩
  have hxq : (0 : ℚ) < (x : ℚ) := by
    have : 0 < x := by omega
    exact_mod_cast this
  have h1 : c * (x : ℚ) / (T^[k0] n : ℚ) ≤ c / (2 * (T^[k0] n : ℚ)) * (x : ℚ) :=
    le_trans hL (le_trans (by exact_mod_cast hsub) hUx)
  have h2 : c / (2 * (T^[k0] n : ℚ)) * (x : ℚ) = (c * (x : ℚ) / (T^[k0] n : ℚ)) / 2 := by
    field_simp
  have h3 : 0 < c * (x : ℚ) / (T^[k0] n : ℚ) := by positivity
  rw [h2] at h1
  linarith

/-- A bounded orbit reaches a periodic point. -/
theorem reaches_per_of_bounded {n B : ℕ} (hB : ∀ k, T^[k] n ≤ B) : ∃ i, T^[i] n ∈ Per := by
  have hmaps : ∀ i ∈ Finset.range (B + 2), T^[i] n ∈ Finset.range (B + 1) := fun i _ =>
    Finset.mem_range.mpr (Nat.lt_succ_of_le (hB i))
  obtain ⟨i, _, j, _, hne, heq⟩ := Finset.exists_ne_map_eq_of_card_lt_of_maps_to
    (by simp) hmaps
  rcases Nat.lt_or_gt_of_ne hne with hlt | hgt
  · exact ⟨i, show ∃ p, 0 < p ∧ T^[p] (T^[i] n) = T^[i] n from ⟨j - i, by omega, by
      rw [← Function.iterate_add_apply, show j - i + i = j by omega, heq]⟩⟩
  · exact ⟨j, show ∃ p, 0 < p ∧ T^[p] (T^[j] n) = T^[j] n from ⟨i - j, by omega, by
      rw [← Function.iterate_add_apply, show i - j + j = i by omega, heq]⟩⟩

/-- **The implication.** Assumptions A, U and C together give the conjecture. -/
theorem collatz_of_assumptions {c : ℚ} (hc : 0 < c) {C : ℕ} (H : LinearCount c C)
    (U : VanishingDensity) (hcyc : NoOtherCycle) : CollatzConjecture := by
  intro n hn
  obtain ⟨B, hB⟩ := bounded_of_linearCount hc H U hn
  obtain ⟨i, hi⟩ := reaches_per_of_bounded hB
  rcases hcyc _ (iterate_pos hn i) hi with h1 | h2
  · exact ⟨i, h1⟩
  · exact ⟨i + 1, by rw [Function.iterate_succ_apply', h2]; exact T_two⟩

/-- The same from the atom count (the statement of Theorem 36.6) in place of A. -/
theorem collatz_of_atoms {c : ℚ} (hc : 0 < c) {d0 : ℕ} (HA : AtomCount c d0)
    (U : VanishingDensity) (hcyc : NoOtherCycle) : CollatzConjecture :=
  collatz_of_assumptions (by positivity) (linearCount_of_atomCount hc HA) U hcyc

/-! ## One counterexample forces a positive share of counterexamples

Under assumption A alone, the conjecture is a statement about densities: a counterexample `n`
gives at least `c · x / (2m)` odd counterexamples up to `x`, where `m ≤ n` is the smallest
counterexample, and all of them stay at or above `m` for ever. So any bound that makes such
integers rarer than that proves the conjecture. -/

open Classical in
/-- Assumption Z: the integers that do not reach 1 have lower density zero. -/
def SparseExceptions : Prop :=
  ∀ ε : ℚ, 0 < ε → ∀ x0 : ℕ, ∃ x : ℕ, x0 ≤ x ∧
    (((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ ¬ Reaches n 1)).card : ℚ) ≤ ε * x

open Classical in
/-- Assumption R (a rate): for every `M ≥ M0` there is one `x ≥ 2 C (M + 1)` up to which the odd
integers whose orbit stays above `M` for ever number fewer than `c · x / (2 (M + 1))`. -/
def StayAboveRate (c : ℚ) (C M0 : ℕ) : Prop :=
  ∀ M : ℕ, M0 ≤ M → ∃ x : ℕ, 2 * C * (M + 1) ≤ x ∧
    (((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ ∀ k, M < T^[k] n)).card : ℚ)
      < c * x / (2 * ((M : ℚ) + 1))

/-- `Apart M0 y`: the orbit of `y` never meets the orbit of a positive integer up to `M0`. -/
def Apart (M0 y : ℕ) : Prop := ∀ b, 0 < b → b ≤ M0 → ∀ i j, T^[i] y ≠ T^[j] b

theorem reaches_trans {m a b : ℕ} (h1 : Reaches m a) (h2 : Reaches a b) : Reaches m b := by
  obtain ⟨r1, hr1⟩ := h1
  obtain ⟨r2, hr2⟩ := h2
  exact ⟨r2 + r1, by rw [Function.iterate_add_apply, hr1, hr2]⟩

theorem orbit_one (k : ℕ) : T^[k] 1 = 1 ∨ T^[k] 1 = 2 := by
  induction k with
  | zero => left; rfl
  | succ k ih =>
    rw [Function.iterate_succ_apply']
    rcases ih with h | h
    · right; rw [h]; exact T_one
    · left; rw [h]; exact T_two

/-- If `m` reaches both `a` and 1, then `a` reaches 1. -/
theorem reaches_one_of_reaches {m a : ℕ} (hma : Reaches m a) (hm1 : Reaches m 1) :
    Reaches a 1 := by
  obtain ⟨r, hr⟩ := hma
  obtain ⟨s, hs⟩ := hm1
  rcases Nat.le_total r s with h | h
  · exact ⟨s - r, by rw [← hr, ← Function.iterate_add_apply, show s - r + r = s by omega, hs]⟩
  · have e : a = T^[r - s] 1 := by
      rw [← hr, ← hs, ← Function.iterate_add_apply, show r - s + s = r by omega]
    rcases orbit_one (r - s) with h1 | h2
    · exact ⟨0, by rw [e, h1]; rfl⟩
    · exact ⟨1, by rw [e, h2]; exact T_two⟩

/-- A counterexample gives a smallest one, `m`, and an odd point `a ≤ 2m` of its orbit that is not
divisible by 3. -/
theorem exists_admissible_counterexample (h : ∃ n, 0 < n ∧ ¬ Reaches n 1) :
    ∃ m a, 0 < m ∧ ¬ Reaches m 1 ∧ (∀ n, 0 < n → n < m → Reaches n 1) ∧
      a % 2 = 1 ∧ ¬ 3 ∣ a ∧ a ≤ 2 * m ∧ Reaches m a := by
  classical
  have hspec := Nat.find_spec h
  have hmin : ∀ n, 0 < n → n < Nat.find h → Reaches n 1 := fun n hn hlt => by
    by_contra hc
    exact Nat.find_min h hlt ⟨hn, hc⟩
  generalize Nat.find h = m at hspec hmin
  obtain ⟨hm0, hm1⟩ := hspec
  have hodd : m % 2 = 1 := by
    by_contra hne
    have he : m % 2 = 0 := by omega
    have h2 := T_even he
    obtain ⟨k, hk⟩ := hmin (T m) (by omega) (by omega)
    exact hm1 ⟨k + 1, by rw [Function.iterate_succ_apply, hk]⟩
  have hne1 : m ≠ 1 := fun e => hm1 ⟨0, by rw [e]; rfl⟩
  have h2 := T_odd hodd
  by_cases h3 : 3 ∣ m
  · have hTodd : T m % 2 = 1 := by
      by_contra hne
      have he : T m % 2 = 0 := by omega
      have h4 := T_even he
      obtain ⟨k, hk⟩ := hmin (T (T m)) (by omega) (by omega)
      exact hm1 ⟨k + 1 + 1, by
        rw [Function.iterate_succ_apply, Function.iterate_succ_apply, hk]⟩
    exact ⟨m, T m, hm0, hm1, hmin, hTodd, by omega, by omega, ⟨1, rfl⟩⟩
  · exact ⟨m, m, hm0, hm1, hmin, hodd, h3, by omega, ⟨0, rfl⟩⟩

open Classical in
/-- Under assumption A: every integer reaching an orbit point `a` of the smallest counterexample
`m` is itself a counterexample whose orbit stays at or above `m`, and there are at least
`c · x / a` odd ones up to `x`. -/
theorem counterexample_count {c : ℚ} {C : ℕ} (H : LinearCount c C) {m a : ℕ} (hm0 : 0 < m)
    (hm1 : ¬ Reaches m 1) (hmin : ∀ n, 0 < n → n < m → Reaches n 1) (ha : a % 2 = 1)
    (h3 : ¬ 3 ∣ a) (hma : Reaches m a) (x : ℕ) (hx : C * a ≤ x) :
    c * x / a ≤ (((Finset.range (x + 1)).filter
      (fun n => n % 2 = 1 ∧ ¬ Reaches n 1 ∧ ∀ k, m - 1 < T^[k] n)).card : ℚ) := by
  refine le_trans (H a ha h3 x hx) ?_
  have hsub : ((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ Reaches n a)).card ≤
      ((Finset.range (x + 1)).filter
        (fun n => n % 2 = 1 ∧ ¬ Reaches n 1 ∧ ∀ k, m - 1 < T^[k] n)).card := by
    apply Finset.card_le_card
    intro n hn
    simp only [Finset.mem_filter] at hn ⊢
    obtain ⟨hr, hodd, hna⟩ := hn
    have hn1 : ¬ Reaches n 1 := fun h1 =>
      hm1 (reaches_trans hma (reaches_one_of_reaches hna h1))
    refine ⟨hr, hodd, hn1, fun k => ?_⟩
    have hpos : 0 < T^[k] n := iterate_pos (by omega) k
    have hk1 : ¬ Reaches (T^[k] n) 1 := fun h1 => hn1 (reaches_trans ⟨k, rfl⟩ h1)
    by_contra hlt
    exact hk1 (hmin _ hpos (by omega))
  exact_mod_cast hsub

/-- **Zero–one law.** Under assumption A, if the integers that do not reach 1 have lower density
zero, there are none. -/
theorem collatz_of_sparse_exceptions {c : ℚ} (hc : 0 < c) {C : ℕ} (H : LinearCount c C)
    (Z : SparseExceptions) : CollatzConjecture := by
  classical
  by_contra hcon
  have hex : ∃ n, 0 < n ∧ ¬ Reaches n 1 := by
    by_contra h
    exact hcon (fun n hn => by
      by_contra hn1
      exact h ⟨n, hn, hn1⟩)
  obtain ⟨m, a, hm0, hm1, hmin, ha, h3, -, hma⟩ := exists_admissible_counterexample hex
  have hapos : (0 : ℚ) < (a : ℚ) := by
    have : 0 < a := by omega
    exact_mod_cast this
  obtain ⟨x, hx, hZ⟩ := Z (c / (2 * (a : ℚ))) (by positivity) (C * a + 1)
  have hL := counterexample_count H hm0 hm1 hmin ha h3 hma x (by omega)
  have hsub : ((Finset.range (x + 1)).filter
        (fun n => n % 2 = 1 ∧ ¬ Reaches n 1 ∧ ∀ k, m - 1 < T^[k] n)).card ≤
      ((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ ¬ Reaches n 1)).card := by
    apply Finset.card_le_card
    intro n hn
    simp only [Finset.mem_filter] at hn ⊢
    exact ⟨hn.1, hn.2.1, hn.2.2.1⟩
  have hxq : (0 : ℚ) < (x : ℚ) := by
    have : 0 < x := by omega
    exact_mod_cast this
  have h1 : c * (x : ℚ) / (a : ℚ) ≤ c / (2 * (a : ℚ)) * (x : ℚ) :=
    le_trans hL (le_trans (by exact_mod_cast hsub) hZ)
  have h2 : c / (2 * (a : ℚ)) * (x : ℚ) = (c * (x : ℚ) / (a : ℚ)) / 2 := by
    field_simp
  have h3' : 0 < c * (x : ℚ) / (a : ℚ) := by positivity
  rw [h2] at h1
  linarith

theorem Apart.lt {M0 y : ℕ} (hy : 0 < y) (h : Apart M0 y) : M0 < y := by
  by_contra hle
  exact h y hy (by omega) 0 0 rfl

theorem Apart.iterate {M0 y : ℕ} (h : Apart M0 y) (k : ℕ) : Apart M0 (T^[k] y) := by
  intro b hb hbM i j e
  exact h b hb hbM (i + k) j (by rw [Function.iterate_add_apply]; exact e)

theorem Apart.of_reaches {M0 y z : ℕ} (h : Apart M0 y) (hzy : Reaches z y) : Apart M0 z := by
  obtain ⟨r, hr⟩ := hzy
  intro b hb hbM i j e
  rcases Nat.lt_or_ge i r with hlt | hge
  · refine h b hb hbM 0 (r - i + j) ?_
    show y = T^[r - i + j] b
    rw [← hr, Function.iterate_add_apply, ← e, ← Function.iterate_add_apply,
      show r - i + i = r by omega]
  · refine h b hb hbM (i - r) j ?_
    rw [← hr, ← Function.iterate_add_apply, show i - r + r = i by omega]
    exact e

open Classical in
/-- **Rate form, without any finite verification.** Under assumptions A and R, the orbit of every
positive integer meets the orbit of some positive integer up to `M0`. -/
theorem merges_of_rate {c : ℚ} (hc : 0 < c) {C M0 : ℕ} (H : LinearCount c C)
    (R : StayAboveRate c C M0) (n : ℕ) (hn : 0 < n) :
    ∃ b, 0 < b ∧ b ≤ M0 ∧ ∃ i j, T^[i] n = T^[j] b := by
  by_contra hcon
  have hex : ∃ y, 0 < y ∧ Apart M0 y :=
    ⟨n, hn, fun b hb hbM i j e => hcon ⟨b, hb, hbM, i, j, e⟩⟩
  have hspec := Nat.find_spec hex
  have hmin : ∀ y, 0 < y → Apart M0 y → Nat.find hex ≤ y :=
    fun y hy h => Nat.find_min' hex ⟨hy, h⟩
  generalize Nat.find hex = m at hspec hmin
  obtain ⟨hm0, hmA⟩ := hspec
  have horb : ∀ k, m ≤ T^[k] m := fun k => hmin _ (iterate_pos hm0 k) (hmA.iterate k)
  have h11 : m ≤ T m := horb 1
  have h22 : m ≤ T (T m) := horb 2
  have hodd : m % 2 = 1 := by
    by_contra hne
    have he : m % 2 = 0 := by omega
    have h2 := T_even he
    omega
  have h2 := T_odd hodd
  obtain ⟨a, e, hae, ha, h3, ham⟩ :
      ∃ a e, a = T^[e] m ∧ a % 2 = 1 ∧ ¬ 3 ∣ a ∧ a ≤ 2 * m := by
    by_cases h3 : 3 ∣ m
    · have hTodd : T m % 2 = 1 := by
        by_contra hne
        have he : T m % 2 = 0 := by omega
        have h4 := T_even he
        omega
      exact ⟨T m, 1, rfl, hTodd, by omega, by omega⟩
    · exact ⟨m, 0, rfl, hodd, h3, by omega⟩
  have haA : Apart M0 a := by rw [hae]; exact hmA.iterate e
  have hmM : M0 < m := hmA.lt hm0
  obtain ⟨x, hx, hR⟩ := R (m - 1) (by omega)
  have hmm : m - 1 + 1 = m := by omega
  rw [hmm] at hx
  have hCa : C * a ≤ x :=
    calc C * a ≤ C * (2 * m) := Nat.mul_le_mul_left C ham
      _ = 2 * C * m := by ring
      _ ≤ x := hx
  have hL := H a ha h3 x hCa
  have hsub : ((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ Reaches n a)).card ≤
      ((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ ∀ k, m - 1 < T^[k] n)).card := by
    apply Finset.card_le_card
    intro n' hn'
    simp only [Finset.mem_filter] at hn' ⊢
    obtain ⟨hr, hodd', hna⟩ := hn'
    refine ⟨hr, hodd', fun k => ?_⟩
    have hA' : Apart M0 (T^[k] n') := (haA.of_reaches hna).iterate k
    have := hmin _ (iterate_pos (by omega) k) hA'
    omega
  have hcast : ((m - 1 : ℕ) : ℚ) + 1 = (m : ℚ) := by exact_mod_cast hmm
  rw [hcast] at hR
  have hapos : (0 : ℚ) < (a : ℚ) := by
    have : 0 < a := by omega
    exact_mod_cast this
  have hmq : (0 : ℚ) < (m : ℚ) := by exact_mod_cast hm0
  have hxq : (0 : ℚ) ≤ (x : ℚ) := by positivity
  have ham' : (a : ℚ) ≤ 2 * (m : ℚ) := by exact_mod_cast ham
  have h1 : c * (x : ℚ) / (2 * (m : ℚ)) ≤ c * (x : ℚ) / (a : ℚ) := by
    rw [div_le_div_iff₀ (by positivity) hapos]
    exact mul_le_mul_of_nonneg_left ham' (by positivity)
  have h2' : c * (x : ℚ) / (a : ℚ) < c * (x : ℚ) / (2 * (m : ℚ)) :=
    lt_of_le_of_lt (le_trans hL (by exact_mod_cast hsub)) hR
  linarith

/-- **Rate form.** Under assumptions A and R, if every positive integer up to `M0` reaches 1, the
conjecture holds. -/
theorem collatz_of_rate {c : ℚ} (hc : 0 < c) {C M0 : ℕ} (H : LinearCount c C)
    (hver : ∀ n, 0 < n → n ≤ M0 → Reaches n 1) (R : StayAboveRate c C M0) :
    CollatzConjecture := by
  intro n hn
  obtain ⟨b, hb, hbM, i, j, e⟩ := merges_of_rate hc H R n hn
  have h1 : Reaches (T^[j] b) 1 := reaches_one_of_reaches ⟨j, rfl⟩ (hver b hb hbM)
  exact reaches_trans ⟨i, e⟩ h1

end Collatz
