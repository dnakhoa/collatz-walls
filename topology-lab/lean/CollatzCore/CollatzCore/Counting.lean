import CollatzCore.Predecessors
import CollatzCore.Basins

/-!
# Words count predecessors (ledger Section 36: Lemma 36.1 as used in Theorem 36.7)

Let `a` be odd. A word `vs` of positive valuations whose offset satisfies
`3 ^ d ∣ 2 ^ A * a - Bv vs` (`d` its length, `A` its sum) gives an odd `n ≥ 1` with
`3 ^ d * n + Bv vs = 2 ^ A * a`, and `n` reaches `a` under `T` (`exists_of_dvd`, `chain_reaches`).
The valuations of the odd steps of `n` are determined by `n` (`chain_prefix`), so if no word leads
from `a` back to `a`, different words give different `n`, even words of different lengths.

`word_count_le`: under that hypothesis on `a`, any finite set `W` of such words with
`2 ^ A * a ≤ 3 ^ d * x` has at most as many elements as there are odd `n ≤ x` reaching `a`.

This is the arithmetic step in the proof of Theorem 36.7 of the ledger. How many such words there
are (Theorem 36.6, which rests on the unrefereed Proposition 36.3) is not formalised, nor is the
choice of depths and totals that turns it into a linear count.
-/

namespace Collatz.Atoms

open Collatz

theorem two_pow_iterate (k m : ℕ) : T^[k] (2 ^ k * m) = m := by
  induction k with
  | zero => simp
  | succ k ih =>
    have hw : 2 ^ (k + 1) * m = 2 * (2 ^ k * m) := by ring
    have he : (2 * (2 ^ k * m)) % 2 = 0 := Nat.mul_mod_right 2 _
    have h2 := T_even he
    have hT : T (2 * (2 ^ k * m)) = 2 ^ k * m := Nat.eq_of_mul_eq_mul_left (by norm_num) h2
    rw [Function.iterate_succ_apply, hw, hT, ih]

/-- A chain of odd steps is a piece of the orbit under `T`. -/
theorem chain_reaches : ∀ (vs : List ℕ) (n a : ℕ), (∀ v ∈ vs, 1 ≤ v) → Chain n vs a →
    Reaches n a := by
  intro vs
  induction vs with
  | nil =>
    intro n a _ h
    have h' : n = a := h
    exact ⟨0, by simp [h']⟩
  | cons v l ih =>
    intro n a hpos h
    obtain ⟨m, hm, _, hc⟩ := h
    have hv : 1 ≤ v := hpos v (by simp)
    obtain ⟨k, rfl⟩ : ∃ k, v = k + 1 := ⟨v - 1, by omega⟩
    have hw : 2 ^ (k + 1) * m = 2 * (2 ^ k * m) := by ring
    have hodd : n % 2 = 1 := by omega
    have hT : T n = 2 ^ k * m := by
      have h2 := T_odd hodd
      rw [hm, hw] at h2
      exact Nat.eq_of_mul_eq_mul_left (by norm_num) h2
    obtain ⟨j, hj⟩ := ih m a (fun x hx => hpos x (by simp [hx])) hc
    refine ⟨j + (k + 1), ?_⟩
    rw [Function.iterate_add_apply, Function.iterate_succ_apply, hT, two_pow_iterate, hj]

theorem chain_start_odd (vs : List ℕ) (n a : ℕ) (hpos : ∀ v ∈ vs, 1 ≤ v) (ha : a % 2 = 1)
    (h : Chain n vs a) : n % 2 = 1 := by
  cases vs with
  | nil =>
    have h' : n = a := h
    rw [h']; exact ha
  | cons v l =>
    obtain ⟨m, hm, _, _⟩ := h
    have hv : 1 ≤ v := hpos v (by simp)
    obtain ⟨k, rfl⟩ : ∃ k, v = k + 1 := ⟨v - 1, by omega⟩
    have hw : 2 ^ (k + 1) * m = 2 * (2 ^ k * m) := by ring
    omega

/-- The valuation and the image of an odd step are determined by its starting point. -/
theorem step_unique {n v m v' m' : ℕ} (h : 3 * n + 1 = 2 ^ v * m) (hm : m % 2 = 1)
    (h' : 3 * n + 1 = 2 ^ v' * m') (hm' : m' % 2 = 1) : v = v' ∧ m = m' := by
  have aux : ∀ {v m v' m' : ℕ}, 2 ^ v * m = 2 ^ v' * m' → m % 2 = 1 → ¬ v < v' := by
    intro v m v' m' he hm hlt
    obtain ⟨j, rfl⟩ : ∃ j, v' = v + (j + 1) := ⟨v' - v - 1, by omega⟩
    rw [pow_add, mul_assoc] at he
    have h2 : m = 2 ^ (j + 1) * m' := Nat.eq_of_mul_eq_mul_left (by positivity) he
    have h3 : m = 2 * (2 ^ j * m') := by rw [h2]; ring
    omega
  have he : 2 ^ v * m = 2 ^ v' * m' := by rw [← h, ← h']
  have h1 := aux he hm
  have h2 := aux he.symm hm'
  have hv : v = v' := by omega
  subst hv
  exact ⟨rfl, Nat.eq_of_mul_eq_mul_left (by positivity) he⟩

/-- Two chains from the same point: the shorter word is a prefix of the longer. -/
theorem chain_prefix : ∀ (vs ws : List ℕ) (n a b : ℕ), Chain n vs a → Chain n ws b →
    vs.length ≤ ws.length → ∃ rest, ws = vs ++ rest ∧ Chain a rest b := by
  intro vs
  induction vs with
  | nil =>
    intro ws n a b h h' _
    have hn : n = a := h
    exact ⟨ws, rfl, hn ▸ h'⟩
  | cons v l ih =>
    intro ws n a b h h' hlen
    cases ws with
    | nil => simp at hlen
    | cons w ws' =>
      obtain ⟨m, hm, ho, hc⟩ := h
      obtain ⟨m', hm', ho', hc'⟩ := h'
      obtain ⟨rfl, rfl⟩ := step_unique hm ho hm' ho'
      obtain ⟨rest, hr, hch⟩ := ih ws' m a b hc hc' (by simpa using hlen)
      exact ⟨rest, by rw [hr]; rfl, hch⟩

/-- If no word leads from `a` back to `a`, a point reaches `a` along one word only. -/
theorem chain_unique {a : ℕ}
    (hnp : ∀ rest : List ℕ, rest ≠ [] → (∀ v ∈ rest, 1 ≤ v) → ¬ Chain a rest a)
    {n : ℕ} {vs ws : List ℕ} (hvs : ∀ v ∈ vs, 1 ≤ v) (hws : ∀ v ∈ ws, 1 ≤ v)
    (h : Chain n vs a) (h' : Chain n ws a) : vs = ws := by
  have aux : ∀ {vs ws : List ℕ}, (∀ v ∈ ws, 1 ≤ v) → Chain n vs a → Chain n ws a →
      vs.length ≤ ws.length → vs = ws := by
    intro vs ws hws h h' hlen
    obtain ⟨rest, hr, hch⟩ := chain_prefix vs ws n a a h h' hlen
    by_cases hnil : rest = []
    · rw [hr, hnil, List.append_nil]
    · exact absurd hch (hnp rest hnil (fun v hv => hws v (by rw [hr]; simp [hv])))
  rcases le_total vs.length ws.length with hl | hl
  · exact aux hws h h' hl
  · exact (aux hvs h' h hl).symm

/-- The congruence alone gives a positive integer solution: no size condition is needed. -/
theorem exists_of_dvd {a : ℕ} (ha : 1 ≤ a) : ∀ vs : List ℕ, (∀ v ∈ vs, 1 ≤ v) →
    ((3 : ℤ) ^ vs.length ∣ 2 ^ vs.sum * (a : ℤ) - (Bv vs : ℤ)) →
    ∃ n : ℕ, 1 ≤ n ∧ 3 ^ vs.length * n + Bv vs = 2 ^ vs.sum * a := by
  intro vs
  induction vs with
  | nil =>
    intro _ _
    exact ⟨a, ha, by simp [Bv]⟩
  | cons v l ih =>
    intro hpos hd
    have hv : 1 ≤ v := hpos v (by simp)
    have hl : ∀ x ∈ l, 1 ≤ x := fun x hx => hpos x (by simp [hx])
    simp only [List.length_cons, List.sum_cons, Bv] at hd ⊢
    push_cast at hd
    have h0 : (3 : ℤ) ^ l.length ∣
        2 ^ (v + l.sum) * (a : ℤ) - (2 ^ v * (Bv l : ℤ) + 3 ^ l.length) :=
      dvd_trans (pow_dvd_pow 3 (Nat.le_succ _)) hd
    have h1 : (3 : ℤ) ^ l.length ∣ 2 ^ v * (2 ^ l.sum * (a : ℤ) - (Bv l : ℤ)) := by
      have h := dvd_add h0 (dvd_refl ((3 : ℤ) ^ l.length))
      have e : (2 : ℤ) ^ (v + l.sum) * (a : ℤ) - (2 ^ v * (Bv l : ℤ) + 3 ^ l.length)
          + 3 ^ l.length = 2 ^ v * (2 ^ l.sum * (a : ℤ) - (Bv l : ℤ)) := by ring
      rwa [e] at h
    have hcop : IsCoprime ((3 : ℤ) ^ l.length) ((2 : ℤ) ^ v) :=
      IsCoprime.pow (by norm_num)
    obtain ⟨m, hm1, ihm⟩ := ih hl (hcop.dvd_of_dvd_mul_left h1)
    have ihz : (2 : ℤ) ^ l.sum * (a : ℤ) - (Bv l : ℤ) = 3 ^ l.length * (m : ℤ) := by
      have := congrArg (Nat.cast : ℕ → ℤ) ihm
      push_cast at this
      linarith
    have e2 : (2 : ℤ) ^ (v + l.sum) * (a : ℤ) - (2 ^ v * (Bv l : ℤ) + 3 ^ l.length)
        = 3 ^ l.length * (2 ^ v * (m : ℤ) - 1) := by
      linear_combination (2 : ℤ) ^ v * ihz
    rw [e2, pow_succ] at hd
    have h3 : (3 : ℤ) ∣ 2 ^ v * (m : ℤ) - 1 :=
      (mul_dvd_mul_iff_left (pow_ne_zero _ (by norm_num))).mp hd
    have hge : 2 ≤ 2 ^ v * m := by
      have h2 : 2 ^ 1 ≤ 2 ^ v := Nat.pow_le_pow_right (by norm_num) hv
      calc 2 = 2 ^ 1 * 1 := by norm_num
        _ ≤ 2 ^ v * m := Nat.mul_le_mul h2 hm1
    have hnat : (3 : ℕ) ∣ 2 ^ v * m - 1 := by
      have hc : ((3 : ℕ) : ℤ) ∣ ((2 ^ v * m - 1 : ℕ) : ℤ) := by
        rw [Nat.cast_sub (by omega)]
        push_cast
        exact h3
      exact Int.natCast_dvd_natCast.mp hc
    obtain ⟨n, hn⟩ := hnat
    have h3n : 3 * n + 1 = 2 ^ v * m := by omega
    refine ⟨n, by omega, ?_⟩
    calc 3 ^ (l.length + 1) * n + (2 ^ v * Bv l + 3 ^ l.length)
        = 3 ^ l.length * (3 * n + 1) + 2 ^ v * Bv l := by ring
      _ = 3 ^ l.length * (2 ^ v * m) + 2 ^ v * Bv l := by rw [h3n]
      _ = 2 ^ v * (3 ^ l.length * m + Bv l) := by ring
      _ = 2 ^ v * (2 ^ l.sum * a) := by rw [ihm]
      _ = 2 ^ (v + l.sum) * a := by ring

open Classical in
/-- Words count predecessors: for an odd `a` to which no word leads back, any finite set of
admissible words is no larger than the set of odd `n ≤ x` that reach `a`. -/
theorem word_count_le {a x : ℕ} (ha : a % 2 = 1)
    (hnp : ∀ rest : List ℕ, rest ≠ [] → (∀ v ∈ rest, 1 ≤ v) → ¬ Chain a rest a)
    (W : Finset (List ℕ))
    (hW : ∀ vs ∈ W, (∀ v ∈ vs, 1 ≤ v) ∧
      ((3 : ℤ) ^ vs.length ∣ 2 ^ vs.sum * (a : ℤ) - (Bv vs : ℤ)) ∧
      2 ^ vs.sum * a ≤ 3 ^ vs.length * x) :
    W.card ≤ ((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ Reaches n a)).card := by
  have key : ∀ vs : List ℕ, ∃ n : ℕ, vs ∈ W → 3 ^ vs.length * n + Bv vs = 2 ^ vs.sum * a := by
    intro vs
    by_cases hvs : vs ∈ W
    · obtain ⟨n, _, hn⟩ := exists_of_dvd (by omega) vs (hW vs hvs).1 (hW vs hvs).2.1
      exact ⟨n, fun _ => hn⟩
    · exact ⟨0, fun h => absurd h hvs⟩
  choose f hf using key
  have hchain : ∀ vs ∈ W, Chain (f vs) vs a := fun vs hvs =>
    chain_of_eq vs (f vs) a (hW vs hvs).1 ha (hf vs hvs)
  refine Finset.card_le_card_of_injOn f ?_ ?_
  · intro vs hvs
    have hvs' : vs ∈ W := hvs
    show f vs ∈ (Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ Reaches n a)
    rw [Finset.mem_filter, Finset.mem_range]
    refine ⟨?_, chain_start_odd vs _ a (hW vs hvs').1 ha (hchain vs hvs'),
      chain_reaches vs _ a (hW vs hvs').1 (hchain vs hvs')⟩
    have h1 : 3 ^ vs.length * f vs ≤ 3 ^ vs.length * x :=
      le_trans (by have := hf vs hvs'; omega) (hW vs hvs').2.2
    have h2 : f vs ≤ x := Nat.le_of_mul_le_mul_left h1 (by positivity)
    omega
  · intro vs hvs ws hws heq
    have hvs' : vs ∈ W := hvs
    have hws' : ws ∈ W := hws
    have h1 := hchain vs hvs'
    have h2 := hchain ws hws'
    rw [← heq] at h2
    exact chain_unique hnp (hW vs hvs').1 (hW ws hws').1 h1 h2

end Collatz.Atoms
