import CollatzCore.Basins

/-!
# Siblings along an orbit form an antichain (ledger Section 36, item 20)

For an odd `x`, a *sibling* of `x` is an odd `z` with `3 * z + 1 = 4 ^ e * (3 * x + 1)`, `e ≥ 1`:
`4 * x + 1`, `16 * x + 5`, … . It joins the orbit of `x` after `2 * e + 1` steps of `T`, at `T x`, and
every value in between is even.

Take an orbit `n, T n, T^[2] n, …` whose first `N + 1` points are not repeated later
(`T^[a] n = T^[b] n` with `a ≤ N` forces `a = b`). Then siblings of the odd points `T^[j] n`, `j < N`,
are pairwise different for different `j`, and none of them reaches another. With
`antichain_count_le` the sets of integers reaching them are disjoint.

Nothing here bounds how many integers reach a given number; that is Theorem 36.7 of the ledger and is
not formalised.
-/

namespace Collatz

/-- `z` is a sibling of the odd number `x`. -/
structure Sib (z x e : ℕ) : Prop where
  zodd : z % 2 = 1
  xodd : x % 2 = 1
  epos : 1 ≤ e
  eq : 3 * z + 1 = 4 ^ e * (3 * x + 1)

theorem Sib.iterate {z x e : ℕ} (h : Sib z x e) (k : ℕ) (hk1 : 1 ≤ k) (hk2 : k ≤ 2 * e) :
    T^[k] z = 2 ^ (2 * e - k) * (3 * x + 1) := by
  induction k, hk1 using Nat.le_induction with
  | base =>
    obtain ⟨m, hm⟩ : ∃ m, 2 * e = m + 1 := ⟨2 * e - 1, by have := h.epos; omega⟩
    have h4 : (4 : ℕ) ^ e = 2 * 2 ^ m := by
      have : (4 : ℕ) ^ e = 2 ^ (2 * e) := by rw [pow_mul]; norm_num
      rw [this, hm, pow_succ, mul_comm]
    have h2 := T_odd h.zodd
    rw [h.eq, h4, mul_assoc] at h2
    rw [Function.iterate_one, show 2 * e - 1 = m by omega]
    exact Nat.eq_of_mul_eq_mul_left (by norm_num) h2
  | succ k hk ih =>
    have ih' := ih (by omega)
    obtain ⟨m, hm⟩ : ∃ m, 2 * e - k = m + 1 := ⟨2 * e - k - 1, by omega⟩
    rw [Function.iterate_succ_apply', ih', hm, show 2 * e - (k + 1) = m by omega]
    have hw : 2 ^ (m + 1) * (3 * x + 1) = 2 * (2 ^ m * (3 * x + 1)) := by ring
    have heven : (2 ^ (m + 1) * (3 * x + 1)) % 2 = 0 := by rw [hw]; exact Nat.mul_mod_right 2 _
    have h2 := T_even heven
    rw [hw] at h2 ⊢
    exact Nat.eq_of_mul_eq_mul_left (by norm_num) h2

/-- The values strictly between a sibling and the point where it joins the orbit are even. -/
theorem Sib.iterate_even {z x e : ℕ} (h : Sib z x e) (k : ℕ) (hk1 : 1 ≤ k) (hk2 : k ≤ 2 * e) :
    (T^[k] z) % 2 = 0 := by
  rw [h.iterate k hk1 hk2]
  obtain ⟨c, hc⟩ : ∃ c, 3 * x + 1 = 2 * c := ⟨(3 * x + 1) / 2, by have := h.xodd; omega⟩
  rw [hc, show 2 ^ (2 * e - k) * (2 * c) = 2 * (2 ^ (2 * e - k) * c) by ring]
  exact Nat.mul_mod_right 2 _

theorem Sib.iterate_pen {z x e : ℕ} (h : Sib z x e) : T^[2 * e] z = 3 * x + 1 := by
  rw [h.iterate (2 * e) (by have := h.epos; omega) le_rfl, Nat.sub_self, pow_zero, one_mul]

/-- A sibling joins the orbit of `x` at `T x`, after `2 * e + 1` steps. -/
theorem Sib.iterate_last {z x e : ℕ} (h : Sib z x e) : T^[2 * e + 1] z = T x := by
  rw [Function.iterate_succ_apply', h.iterate_pen]
  have he : (3 * x + 1) % 2 = 0 := by have := h.xodd; omega
  have h1 := T_even he
  have h2 := T_odd h.xodd
  omega

/-- A point of the orbit is not a sibling of a point of the orbit that is not repeated. -/
theorem sib_orbit_false (n N i j d : ℕ) (hinj : ∀ a b, a ≤ N → T^[a] n = T^[b] n → a = b)
    (hj : j + 1 ≤ N) (h : Sib (T^[i] n) (T^[j] n) d) : False := by
  have h1 : T^[j + 1] n = T^[2 * d + 1 + i] n := by
    rw [Function.iterate_add_apply (m := 2 * d + 1), h.iterate_last, Function.iterate_succ_apply']
  have h2 := hinj (j + 1) (2 * d + 1 + i) hj h1
  have h3 : T^[j] n = T^[2 * d] (T^[i] n) := by
    rw [← Function.iterate_add_apply]
    congr 1
    omega
  rw [h.iterate_pen] at h3
  omega

/-- Siblings at different places are different numbers. -/
theorem sib_injective (n N i j e e' z : ℕ) (hinj : ∀ a b, a ≤ N → T^[a] n = T^[b] n → a = b)
    (hi : i + 1 ≤ N) (hj : j + 1 ≤ N) (hzi : Sib z (T^[i] n) e) (hzj : Sib z (T^[j] n) e') :
    i = j ∧ e = e' := by
  have heq : 4 ^ e * (3 * T^[i] n + 1) = 4 ^ e' * (3 * T^[j] n + 1) := by rw [← hzi.eq, ← hzj.eq]
  rcases Nat.lt_trichotomy e e' with hlt | heq' | hgt
  · exfalso
    obtain ⟨d, rfl⟩ : ∃ d, e' = e + d := ⟨e' - e, by omega⟩
    rw [pow_add, mul_assoc] at heq
    have h1 : 3 * T^[i] n + 1 = 4 ^ d * (3 * T^[j] n + 1) :=
      Nat.eq_of_mul_eq_mul_left (by positivity) heq
    exact sib_orbit_false n N i j d hinj hj ⟨hzi.xodd, hzj.xodd, by omega, h1⟩
  · subst heq'
    have h1 : 3 * T^[i] n + 1 = 3 * T^[j] n + 1 := Nat.eq_of_mul_eq_mul_left (by positivity) heq
    exact ⟨hinj i j (by omega) (by omega), rfl⟩
  · exfalso
    obtain ⟨d, rfl⟩ : ∃ d, e = e' + d := ⟨e - e', by omega⟩
    rw [pow_add, mul_assoc] at heq
    have h1 : 4 ^ d * (3 * T^[i] n + 1) = 3 * T^[j] n + 1 :=
      Nat.eq_of_mul_eq_mul_left (by positivity) heq
    exact sib_orbit_false n N j i d hinj hi ⟨hzj.xodd, hzi.xodd, by omega, h1.symm⟩

/-- A sibling of a point of the orbit does not reach a different sibling of a point of the orbit. -/
theorem sib_not_reaches (n N i j e e' zi zj : ℕ)
    (hinj : ∀ a b, a ≤ N → T^[a] n = T^[b] n → a = b) (hj : j + 1 ≤ N)
    (hzi : Sib zi (T^[i] n) e) (hzj : Sib zj (T^[j] n) e') (hne : zi ≠ zj) : ¬ Reaches zi zj := by
  rintro ⟨k, hk⟩
  rcases Nat.eq_zero_or_pos k with h0 | hpos
  · subst h0
    exact hne hk
  by_cases hk2 : k ≤ 2 * e
  · have h1 := hzi.iterate_even k hpos hk2
    rw [hk] at h1
    have := hzj.zodd
    omega
  · obtain ⟨r, rfl⟩ : ∃ r, k = r + (2 * e + 1) := ⟨k - (2 * e + 1), by omega⟩
    rw [Function.iterate_add_apply, hzi.iterate_last] at hk
    have hm : T^[r + 1 + i] n = zj := by
      rw [Function.iterate_add_apply, Function.iterate_succ_apply]
      exact hk
    exact sib_orbit_false n N (r + 1 + i) j e' hinj hj (hm ▸ hzj)

open Classical in
/-- Counting form: the sets of integers up to `x` that reach the siblings of an orbit without
repetition do not overlap. -/
theorem sib_count_le (n N : ℕ) (hinj : ∀ a b, a ≤ N → T^[a] n = T^[b] n → a = b) (s : Finset ℕ)
    (hs : ∀ z ∈ s, ∃ j e, j + 1 ≤ N ∧ Sib z (T^[j] n) e) (x : ℕ) :
    ∑ a ∈ s, ((Finset.range (x + 1)).filter (fun m => Reaches m a)).card ≤ x + 1 := by
  refine antichain_count_le s (fun a ha b hb hab => ?_) x
  obtain ⟨i, e, _, hi⟩ := hs a ha
  obtain ⟨j, e', hj, hjs⟩ := hs b hb
  exact sib_not_reaches n N i j e e' a b hinj hj hi hjs hab

/-! ## The general form: a set closed under `T`

Let `G` be closed under `T`. Call an odd `x ∈ G` *clean* if `3 * x + 1 ∉ G` (then no sibling of `x`
lies in `G`, since a sibling passes through `3 * x + 1`). Siblings of clean points are pairwise
different and none reaches another. The orbit statements above are the case where `G` is one orbit;
the set of all periodic points is another, and there every odd point is clean. -/

theorem iterate_mem {G : Set ℕ} (hG : ∀ g ∈ G, T g ∈ G) (k : ℕ) {g : ℕ} (hg : g ∈ G) :
    T^[k] g ∈ G := by
  induction k with
  | zero => simpa using hg
  | succ k ih => rw [Function.iterate_succ_apply']; exact hG _ ih

theorem sib_not_reaches_of_invariant {G : Set ℕ} (hG : ∀ g ∈ G, T g ∈ G) {x x' e e' z z' : ℕ}
    (hx : x ∈ G) (hx' : 3 * x' + 1 ∉ G) (hz : Sib z x e) (hz' : Sib z' x' e') (hne : z ≠ z') :
    ¬ Reaches z z' := by
  rintro ⟨k, hk⟩
  rcases Nat.eq_zero_or_pos k with h0 | hpos
  · subst h0
    exact hne hk
  by_cases hk2 : k ≤ 2 * e
  · have h1 := hz.iterate_even k hpos hk2
    rw [hk] at h1
    have := hz'.zodd
    omega
  · obtain ⟨r, rfl⟩ : ∃ r, k = r + (2 * e + 1) := ⟨k - (2 * e + 1), by omega⟩
    rw [Function.iterate_add_apply, hz.iterate_last] at hk
    have hmem : z' ∈ G := by rw [← hk]; exact iterate_mem hG r (hG x hx)
    exact hx' (by rw [← hz'.iterate_pen]; exact iterate_mem hG _ hmem)

theorem sib_injective_of_invariant {G : Set ℕ} (hG : ∀ g ∈ G, T g ∈ G) {x x' e e' z : ℕ}
    (hx : x ∈ G) (hx' : x' ∈ G) (h3 : 3 * x + 1 ∉ G) (h3' : 3 * x' + 1 ∉ G)
    (hz : Sib z x e) (hz' : Sib z x' e') : x = x' ∧ e = e' := by
  have heq : 4 ^ e * (3 * x + 1) = 4 ^ e' * (3 * x' + 1) := by rw [← hz.eq, ← hz'.eq]
  rcases Nat.lt_trichotomy e e' with hlt | heq' | hgt
  · exfalso
    obtain ⟨d, rfl⟩ : ∃ d, e' = e + d := ⟨e' - e, by omega⟩
    rw [pow_add, mul_assoc] at heq
    have h1 : 3 * x + 1 = 4 ^ d * (3 * x' + 1) := Nat.eq_of_mul_eq_mul_left (by positivity) heq
    have hs : Sib x x' d := ⟨hz.xodd, hz'.xodd, by omega, h1⟩
    exact h3' (by rw [← hs.iterate_pen]; exact iterate_mem hG _ hx)
  · subst heq'
    have h1 : 3 * x + 1 = 3 * x' + 1 := Nat.eq_of_mul_eq_mul_left (by positivity) heq
    exact ⟨by omega, rfl⟩
  · exfalso
    obtain ⟨d, rfl⟩ : ∃ d, e = e' + d := ⟨e - e', by omega⟩
    rw [pow_add, mul_assoc] at heq
    have h1 : 4 ^ d * (3 * x + 1) = 3 * x' + 1 := Nat.eq_of_mul_eq_mul_left (by positivity) heq
    have hs : Sib x' x d := ⟨hz'.xodd, hz.xodd, by omega, h1.symm⟩
    exact h3 (by rw [← hs.iterate_pen]; exact iterate_mem hG _ hx')

open Classical in
theorem sib_count_le_of_invariant {G : Set ℕ} (hG : ∀ g ∈ G, T g ∈ G) (s : Finset ℕ)
    (hs : ∀ z ∈ s, ∃ x e, x ∈ G ∧ 3 * x + 1 ∉ G ∧ Sib z x e) (X : ℕ) :
    ∑ a ∈ s, ((Finset.range (X + 1)).filter (fun m => Reaches m a)).card ≤ X + 1 := by
  refine antichain_count_le s (fun a ha b hb hab => ?_) X
  obtain ⟨x, e, hx, _, hi⟩ := hs a ha
  obtain ⟨x', e', _, hx', hj⟩ := hs b hb
  exact sib_not_reaches_of_invariant hG hx hx' hi hj hab

/-- The periodic points of `T`. -/
def Per : Set ℕ := {g | ∃ p, 0 < p ∧ T^[p] g = g}

theorem per_invariant : ∀ g ∈ Per, T g ∈ Per := by
  rintro g ⟨p, hp, h⟩
  exact ⟨p, hp, by rw [← Function.iterate_succ_apply, Function.iterate_succ_apply', h]⟩

/-- Every odd periodic point is clean: `3 * x + 1` is not periodic. -/
theorem three_mul_add_one_not_per {x : ℕ} (hodd : x % 2 = 1) (hx : x ∈ Per) : 3 * x + 1 ∉ Per := by
  rintro ⟨p', hp', h'⟩
  obtain ⟨p, hp, h⟩ := hx
  have hT : T (3 * x + 1) = T x := by
    have h1 := T_even (x := 3 * x + 1) (by omega)
    have h2 := T_odd hodd
    omega
  have a1 : T^[p * p'] x = x := Function.IsPeriodicPt.mul_const (f := T) h p'
  have a2 : T^[p * p'] (3 * x + 1) = 3 * x + 1 := Function.IsPeriodicPt.const_mul (f := T) h' p
  obtain ⟨m, hm⟩ : ∃ m, p * p' = m + 1 := ⟨p * p' - 1, by have := Nat.mul_pos hp hp'; omega⟩
  rw [hm, Function.iterate_succ_apply] at a1 a2
  rw [hT, a1] at a2
  omega

open Classical in
/-- The sets of integers up to `X` that reach the siblings of the odd periodic points, of all cycles
together, do not overlap. -/
theorem sib_count_le_periodic (s : Finset ℕ) (hs : ∀ z ∈ s, ∃ x e, x ∈ Per ∧ Sib z x e) (X : ℕ) :
    ∑ a ∈ s, ((Finset.range (X + 1)).filter (fun m => Reaches m a)).card ≤ X + 1 := by
  refine sib_count_le_of_invariant per_invariant s (fun z hz => ?_) X
  obtain ⟨x, e, hx, h⟩ := hs z hz
  exact ⟨x, e, hx, three_mul_add_one_not_per h.xodd hx, h⟩

end Collatz
