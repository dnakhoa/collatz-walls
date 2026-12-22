import CollatzCore.Counting
import CollatzCore.Reciprocals

/-!
# From atoms at a fixed total to the linear count (ledger Section 36: Theorem 36.6 ⇒ Theorem 36.7)

`AtomCount c d0` is the *statement* of Theorem 36.6 of the ledger in counting form, with `K = 1`:
for every depth `d ≥ d0`, every total `A` with `(A - 2 d)² ≤ d` and every odd `a` not divisible
by 3, there are at least `c · 2 ^ A / (3 ^ d · (√d + 1))` words of length `d` and sum `A` whose offset
is congruent to `2 ^ A · a` modulo `3 ^ d`. **It is a hypothesis here**; the ledger derives it from an
unrefereed input (Proposition 36.3).

`linearCount_of_atomCount`: `AtomCount c d0 → LinearCount (c / 88) (22 * 2 ^ d0)`, which is the
statement of Theorem 36.7.

The proof uses no logarithms of real numbers. For a depth `d` let `topTotal a x d` be the largest
`A` with `2 ^ A · a ≤ 3 ^ d · x`. From `d` to `d + 1` it grows by 1 or 2, so `topTotal - 2 d` falls
by 0 or 1 at each step; it starts at least `d0` and is eventually negative, so it is exactly 0 at
some depth `d1 ≥ d0`. On the `√d1 + 1` depths from `d1` on, the total stays inside the window, each
depth contributes at least `c · x / (2 a (√d1 + 2))` words, and words of different depths give
different integers (`word_count_le`) when `a` is not periodic. A periodic `a` is replaced by a
non-periodic odd predecessor not divisible by 3 and at most `22 a`.
-/

namespace Collatz

open Collatz.Atoms

/-- The statement of Theorem 36.6 of the ledger (`K = 1`), in counting form. A hypothesis. -/
def AtomCount (c : ℚ) (d0 : ℕ) : Prop :=
  ∀ d A a : ℕ, d0 ≤ d → ((A : ℤ) - 2 * (d : ℤ)) ^ 2 ≤ (d : ℤ) → a % 2 = 1 → ¬ 3 ∣ a →
    ∃ W : Finset (List ℕ),
      (∀ vs ∈ W, vs.length = d ∧ vs.sum = A ∧ (∀ v ∈ vs, 1 ≤ v) ∧
        ((3 : ℤ) ^ d ∣ 2 ^ A * (a : ℤ) - (Bv vs : ℤ))) ∧
      c * (2 : ℚ) ^ A ≤ (W.card : ℚ) * (3 : ℚ) ^ d * ((Nat.sqrt d : ℚ) + 1)

/-! ### The largest admissible total at a depth -/

/-- The largest `A` with `2 ^ A * a ≤ 3 ^ d * x` (for `1 ≤ a ≤ x`). -/
def topTotal (a x d : ℕ) : ℕ := Nat.log 2 (3 ^ d * x / a)

theorem topTotal_le {a x : ℕ} (ha : 0 < a) (hx : a ≤ x) (d : ℕ) :
    2 ^ topTotal a x d * a ≤ 3 ^ d * x := by
  have hq : 3 ^ d * x / a ≠ 0 := by
    have h1 : a ≤ 3 ^ d * x := le_trans hx (Nat.le_mul_of_pos_left _ (by positivity))
    exact (Nat.div_pos h1 ha).ne'
  calc 2 ^ topTotal a x d * a ≤ (3 ^ d * x / a) * a :=
        Nat.mul_le_mul_right _ (Nat.pow_log_le_self 2 hq)
    _ ≤ 3 ^ d * x := Nat.div_mul_le_self _ _

theorem lt_topTotal {a x : ℕ} (ha : 0 < a) (d : ℕ) :
    3 ^ d * x < 2 * a * 2 ^ topTotal a x d := by
  have h1 : 3 ^ d * x / a < 2 ^ (topTotal a x d + 1) :=
    Nat.lt_pow_succ_log_self (by norm_num) _
  have h2 : 3 ^ d * x < a * (3 ^ d * x / a + 1) := Nat.lt_mul_div_succ _ ha
  calc 3 ^ d * x < a * (3 ^ d * x / a + 1) := h2
    _ ≤ a * 2 ^ (topTotal a x d + 1) := Nat.mul_le_mul_left _ (Nat.succ_le_of_lt h1)
    _ = 2 * a * 2 ^ topTotal a x d := by rw [pow_succ]; ring

theorem topTotal_succ_ge {a x : ℕ} (ha : 0 < a) (hx : a ≤ x) (d : ℕ) :
    topTotal a x d + 1 ≤ topTotal a x (d + 1) := by
  apply Nat.le_log_of_pow_le (by norm_num)
  rw [Nat.le_div_iff_mul_le ha]
  have h := topTotal_le ha hx d
  have e1 : 2 ^ (topTotal a x d + 1) * a = 2 * (2 ^ topTotal a x d * a) := by
    rw [pow_succ]; ring
  have e2 : 3 ^ (d + 1) * x = 3 * (3 ^ d * x) := by rw [pow_succ]; ring
  rw [e1, e2]
  omega

theorem topTotal_succ_le {a x : ℕ} (ha : 0 < a) (hx : a ≤ x) (d : ℕ) :
    topTotal a x (d + 1) ≤ topTotal a x d + 2 := by
  have h1 := topTotal_le ha hx (d + 1)
  have h2 := lt_topTotal (x := x) ha d
  have e1 : 3 ^ (d + 1) * x = 3 * (3 ^ d * x) := by rw [pow_succ]; ring
  have e2 : 2 ^ (topTotal a x d + 3) * a = 8 * (a * 2 ^ topTotal a x d) := by
    rw [pow_add]; ring
  have h3 : 2 ^ topTotal a x (d + 1) * a < 2 ^ (topTotal a x d + 3) * a := by
    have := Nat.zero_le (a * 2 ^ topTotal a x d)
    linarith
  have h4 : 2 ^ topTotal a x (d + 1) < 2 ^ (topTotal a x d + 3) :=
    Nat.lt_of_mul_lt_mul_right h3
  have h5 := (Nat.pow_lt_pow_iff_right (by norm_num : 1 < 2)).mp h4
  omega

theorem topTotal_add_ge {a x : ℕ} (ha : 0 < a) (hx : a ≤ x) (d j : ℕ) :
    topTotal a x d + j ≤ topTotal a x (d + j) := by
  induction j with
  | zero => simp
  | succ j ih =>
    have := topTotal_succ_ge ha hx (d + j)
    rw [← Nat.add_assoc d j 1]
    omega

theorem topTotal_add_le {a x : ℕ} (ha : 0 < a) (hx : a ≤ x) (d j : ℕ) :
    topTotal a x (d + j) ≤ topTotal a x d + 2 * j := by
  induction j with
  | zero => simp
  | succ j ih =>
    have := topTotal_succ_le ha hx (d + j)
    rw [← Nat.add_assoc d j 1]
    omega

theorem four_pow_ge (D : ℕ) : 3 ^ D * (3 + D) ≤ 4 ^ D * 3 := by
  induction D with
  | zero => norm_num
  | succ D ih =>
    have := Nat.zero_le (3 ^ D * D)
    rw [pow_succ, pow_succ]
    nlinarith

theorem exists_topTotal_le {a x : ℕ} (ha : 0 < a) (hx : a ≤ x) : ∃ D, topTotal a x D ≤ 2 * D := by
  refine ⟨3 * x, ?_⟩
  by_contra hlt
  rw [not_le] at hlt
  have h1 := topTotal_le ha hx (3 * x)
  have h2 : 2 ^ (2 * (3 * x) + 1) ≤ 2 ^ topTotal a x (3 * x) :=
    Nat.pow_le_pow_right (by norm_num) hlt
  have h3 := four_pow_ge (3 * x)
  have e : 2 ^ (2 * (3 * x) + 1) = 2 * 4 ^ (3 * x) := by
    rw [pow_succ, pow_mul]; norm_num; ring
  have h4 : 2 ^ topTotal a x (3 * x) ≤ 2 ^ topTotal a x (3 * x) * a :=
    Nat.le_mul_of_pos_right _ ha
  have hP : 0 < 3 ^ (3 * x) := by positivity
  nlinarith

/-- The depth at which the largest admissible total is exactly twice the depth. -/
theorem exists_topTotal_eq {a x : ℕ} (ha : 0 < a) (hx : a ≤ x) : ∃ d1, topTotal a x d1 = 2 * d1 := by
  classical
  have hex := exists_topTotal_le ha hx
  have hspec := Nat.find_spec hex
  rcases Nat.eq_zero_or_pos (Nat.find hex) with h0 | hpos
  · refine ⟨0, ?_⟩
    rw [h0] at hspec
    omega
  · obtain ⟨e, he⟩ : ∃ e, Nat.find hex = e + 1 := ⟨Nat.find hex - 1, by omega⟩
    have hprev : ¬ topTotal a x e ≤ 2 * e := Nat.find_min hex (by omega)
    have hstep := topTotal_succ_ge ha hx e
    refine ⟨e + 1, ?_⟩
    rw [he] at hspec
    omega

theorem sq_le_of_window {X j D : ℤ} (h1 : -j ≤ X) (h2 : X ≤ 0) (h3 : j ^ 2 ≤ D) : X ^ 2 ≤ D := by
  nlinarith [mul_nonneg (by linarith : (0 : ℤ) ≤ X + j) (by linarith : (0 : ℤ) ≤ -X),
    mul_nonneg (by linarith : (0 : ℤ) ≤ X + j) (by linarith : (0 : ℤ) ≤ j)]

/-! ### The count for a non-periodic target -/

open Classical in
theorem count_ge_of_atomCount {c : ℚ} (hc : 0 < c) {d0 : ℕ} (H : AtomCount c d0)
    {a x : ℕ} (ha : a % 2 = 1) (h3 : ¬ 3 ∣ a)
    (hnp : ∀ rest : List ℕ, rest ≠ [] → (∀ v ∈ rest, 1 ≤ v) → ¬ Chain a rest a)
    (hx : 2 ^ d0 * a ≤ x) :
    c / 4 * (x : ℚ) / (a : ℚ) ≤
      (((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ Reaches n a)).card : ℚ) := by
  have hapos : 0 < a := by omega
  have hax : a ≤ x := le_trans (Nat.le_mul_of_pos_left a (by positivity)) hx
  obtain ⟨d1, hd1⟩ := exists_topTotal_eq hapos hax
  have h0 : d0 ≤ topTotal a x 0 := by
    apply Nat.le_log_of_pow_le (by norm_num)
    rw [pow_zero, one_mul, Nat.le_div_iff_mul_le hapos]
    exact hx
  have hd1ge : d0 ≤ d1 := by
    have := topTotal_add_ge hapos hax 0 d1
    rw [Nat.zero_add] at this
    omega
  obtain ⟨s, hs⟩ : ∃ s, s = Nat.sqrt d1 := ⟨_, rfl⟩
  have hs2 : s * s ≤ d1 := by rw [hs]; exact Nat.sqrt_le d1
  have hs3 : d1 < (s + 1) * (s + 1) := by rw [hs]; exact Nat.lt_succ_sqrt d1
  have hwin : ∀ j, j ≤ s → d0 ≤ d1 + j ∧
      ((topTotal a x (d1 + j) : ℤ) - 2 * ((d1 + j : ℕ) : ℤ)) ^ 2 ≤ ((d1 + j : ℕ) : ℤ) ∧
      Nat.sqrt (d1 + j) + 1 ≤ s + 2 := by
    intro j hj
    have hlo := topTotal_add_ge hapos hax d1 j
    have hhi := topTotal_add_le hapos hax d1 j
    refine ⟨by omega, ?_, ?_⟩
    · have k1 : (-(j : ℤ)) ≤ (topTotal a x (d1 + j) : ℤ) - 2 * ((d1 + j : ℕ) : ℤ) := by
        push_cast; omega
      have k2 : (topTotal a x (d1 + j) : ℤ) - 2 * ((d1 + j : ℕ) : ℤ) ≤ 0 := by
        push_cast; omega
      have k3 : ((j : ℤ)) ^ 2 ≤ ((d1 + j : ℕ) : ℤ) := by
        have : j * j ≤ d1 + j := by nlinarith
        rw [sq]; exact_mod_cast this
      exact sq_le_of_window k1 k2 k3
    · have : Nat.sqrt (d1 + j) < s + 2 := by
        rw [Nat.sqrt_lt]
        nlinarith
      omega
  have hW : ∀ j : ℕ, ∃ W : Finset (List ℕ), j ≤ s →
      (∀ vs ∈ W, vs.length = d1 + j ∧ vs.sum = topTotal a x (d1 + j) ∧ (∀ v ∈ vs, 1 ≤ v) ∧
        ((3 : ℤ) ^ (d1 + j) ∣ 2 ^ topTotal a x (d1 + j) * (a : ℤ) - (Bv vs : ℤ))) ∧
      c * (2 : ℚ) ^ topTotal a x (d1 + j) ≤
        (W.card : ℚ) * (3 : ℚ) ^ (d1 + j) * ((Nat.sqrt (d1 + j) : ℚ) + 1) := by
    intro j
    by_cases hj : j ≤ s
    · obtain ⟨W, hW1, hW2⟩ := H (d1 + j) (topTotal a x (d1 + j)) a (hwin j hj).1
        (hwin j hj).2.1 ha h3
      exact ⟨W, fun _ => ⟨hW1, hW2⟩⟩
    · exact ⟨∅, fun h => absurd h hj⟩
  choose Wf hWf using hW
  have hmem : ∀ j ∈ Finset.range (s + 1), j ≤ s := fun j hj => by
    have := Finset.mem_range.mp hj; omega
  have hcount := word_count_le (x := x) ha hnp ((Finset.range (s + 1)).biUnion Wf) (by
    intro vs hvs
    obtain ⟨j, hj, hvj⟩ := Finset.mem_biUnion.mp hvs
    obtain ⟨hlen, hsum, hpos, hdvd⟩ := (hWf j (hmem j hj)).1 vs hvj
    refine ⟨hpos, ?_, ?_⟩
    · rw [hlen, hsum]; exact hdvd
    · rw [hlen, hsum]; exact topTotal_le hapos hax _)
  have hcard : ((Finset.range (s + 1)).biUnion Wf).card =
      ∑ j ∈ Finset.range (s + 1), (Wf j).card := by
    apply Finset.card_biUnion
    intro j hj j' hj' hne
    show Disjoint (Wf j) (Wf j')
    rw [Finset.disjoint_left]
    intro vs hv hv'
    have l1 := ((hWf j (hmem j (Finset.mem_coe.mp hj))).1 vs hv).1
    have l2 := ((hWf j' (hmem j' (Finset.mem_coe.mp hj'))).1 vs hv').1
    exact hne (by omega)
  have haq : (0 : ℚ) < (a : ℚ) := by exact_mod_cast hapos
  have hterm : ∀ j ∈ Finset.range (s + 1),
      c * (x : ℚ) ≤ 2 * (a : ℚ) * ((s : ℚ) + 2) * ((Wf j).card : ℚ) := by
    intro j hj
    have g1 := (hWf j (hmem j hj)).2
    have g2 : ((3 : ℚ) ^ (d1 + j) * (x : ℚ)) ≤ 2 * (a : ℚ) * (2 : ℚ) ^ topTotal a x (d1 + j) := by
      exact_mod_cast (lt_topTotal (x := x) hapos (d1 + j)).le
    have g3 : ((Nat.sqrt (d1 + j) : ℚ) + 1) ≤ (s : ℚ) + 2 := by
      exact_mod_cast (hwin j (hmem j hj)).2.2
    have hpow : (0 : ℚ) < (3 : ℚ) ^ (d1 + j) := by positivity
    have e1 : c * (x : ℚ) * (3 : ℚ) ^ (d1 + j) ≤
        2 * (a : ℚ) * ((s : ℚ) + 2) * ((Wf j).card : ℚ) * (3 : ℚ) ^ (d1 + j) := by
      calc c * (x : ℚ) * (3 : ℚ) ^ (d1 + j) = c * ((3 : ℚ) ^ (d1 + j) * (x : ℚ)) := by ring
        _ ≤ c * (2 * (a : ℚ) * (2 : ℚ) ^ topTotal a x (d1 + j)) :=
            mul_le_mul_of_nonneg_left g2 hc.le
        _ = 2 * (a : ℚ) * (c * (2 : ℚ) ^ topTotal a x (d1 + j)) := by ring
        _ ≤ 2 * (a : ℚ) * (((Wf j).card : ℚ) * (3 : ℚ) ^ (d1 + j) *
              ((Nat.sqrt (d1 + j) : ℚ) + 1)) := mul_le_mul_of_nonneg_left g1 (by positivity)
        _ ≤ 2 * (a : ℚ) * (((Wf j).card : ℚ) * (3 : ℚ) ^ (d1 + j) * ((s : ℚ) + 2)) := by
            apply mul_le_mul_of_nonneg_left _ (by positivity)
            exact mul_le_mul_of_nonneg_left g3 (by positivity)
        _ = 2 * (a : ℚ) * ((s : ℚ) + 2) * ((Wf j).card : ℚ) * (3 : ℚ) ^ (d1 + j) := by ring
    exact le_of_mul_le_mul_right e1 hpow
  have hsum : ((s : ℚ) + 1) * (c * (x : ℚ)) ≤
      2 * (a : ℚ) * ((s : ℚ) + 2) * (((Finset.range (s + 1)).biUnion Wf).card : ℚ) := by
    have h := Finset.sum_le_sum hterm
    rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul, ← Finset.mul_sum] at h
    rw [hcard]
    push_cast at h ⊢
    exact h
  have hN : (0 : ℚ) ≤ (((Finset.range (s + 1)).biUnion Wf).card : ℚ) := by positivity
  have hsq : (0 : ℚ) ≤ (s : ℚ) := by positivity
  have hfinal : c * (x : ℚ) ≤ 4 * (a : ℚ) * (((Finset.range (s + 1)).biUnion Wf).card : ℚ) := by
    have hs1 : (0 : ℚ) < (s : ℚ) + 1 := by positivity
    have hmul : ((s : ℚ) + 1) * (c * (x : ℚ)) ≤
        ((s : ℚ) + 1) * (4 * (a : ℚ) * (((Finset.range (s + 1)).biUnion Wf).card : ℚ)) := by
      nlinarith [mul_nonneg (mul_nonneg haq.le hN) hsq]
    exact le_of_mul_le_mul_left hmul hs1
  calc c / 4 * (x : ℚ) / (a : ℚ) ≤ (((Finset.range (s + 1)).biUnion Wf).card : ℚ) := by
        rw [div_le_iff₀ haq]; linarith
    _ ≤ _ := by exact_mod_cast hcount

/-! ### A non-periodic predecessor of any target -/

theorem chain_iterate_sum : ∀ (vs : List ℕ) (n a : ℕ), (∀ v ∈ vs, 1 ≤ v) → Chain n vs a →
    T^[vs.sum] n = a := by
  intro vs
  induction vs with
  | nil =>
    intro n a _ h
    have h' : n = a := h
    simp [h']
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
    have hj := ih m a (fun x hx => hpos x (by simp [hx])) hc
    rw [List.sum_cons, Nat.add_comm, Function.iterate_add_apply, Function.iterate_succ_apply, hT,
      two_pow_iterate, hj]

theorem not_chain_self_of_not_per {a : ℕ} (h : a ∉ Per) :
    ∀ rest : List ℕ, rest ≠ [] → (∀ v ∈ rest, 1 ≤ v) → ¬ Chain a rest a := by
  intro rest hne hpos hch
  apply h
  refine ⟨rest.sum, ?_, chain_iterate_sum rest a a hpos hch⟩
  cases rest with
  | nil => exact absurd rfl hne
  | cons v l =>
    have hv : 1 ≤ v := hpos v (by simp)
    simp only [List.sum_cons]
    omega

theorem sib_not_per {z y e : ℕ} (h : Sib z y e) (hy : y ∈ Per) : z ∉ Per := fun hz =>
  three_mul_add_one_not_per h.xodd hy (by rw [← h.iterate_pen]; exact iterate_mem per_invariant _ hz)

theorem sib_reaches {z y e a k : ℕ} (h : Sib z y e) (hk : T^[k + 1] y = a) : Reaches z a :=
  ⟨k + (2 * e + 1), by
    rw [Function.iterate_add_apply, h.iterate_last, ← Function.iterate_succ_apply, hk]⟩

/-- Every odd `a` not divisible by 3 has an odd predecessor that is not periodic, is not divisible
by 3 and is at most `22 * a`. -/
theorem exists_nonper_pred {a : ℕ} (ha : a % 2 = 1) (h3 : ¬ 3 ∣ a) :
    ∃ b, b % 2 = 1 ∧ ¬ 3 ∣ b ∧ b ∉ Per ∧ Reaches b a ∧ b ≤ 22 * a := by
  have hpre : ∃ a' k, a' % 2 = 1 ∧ T^[k + 1] a' = a ∧ 3 * a' + 1 ≤ 4 * a := by
    by_cases hm : a % 3 = 2
    · refine ⟨(2 * a - 1) / 3, 0, by omega, ?_, by omega⟩
      have hodd : ((2 * a - 1) / 3) % 2 = 1 := by omega
      have h2 := T_odd hodd
      rw [Function.iterate_one]
      omega
    · refine ⟨(4 * a - 1) / 3, 1, by omega, ?_, by omega⟩
      have hodd : ((4 * a - 1) / 3) % 2 = 1 := by omega
      have h2 := T_odd hodd
      have h4 : T ((4 * a - 1) / 3) = 2 * a := by omega
      have h5 := T_even (x := 2 * a) (by omega)
      show T (T ((4 * a - 1) / 3)) = a
      rw [h4]
      omega
  obtain ⟨a', k, hodd, hk, hle⟩ := hpre
  have s1 : Sib (4 * a' + 1) a' 1 := ⟨by omega, hodd, le_rfl, by ring⟩
  have s2 : Sib (16 * a' + 5) a' 2 := ⟨by omega, hodd, by norm_num, by ring⟩
  have s12 : Sib (16 * a' + 5) (4 * a' + 1) 1 := ⟨by omega, by omega, le_rfl, by ring⟩
  have r0 : Reaches a' a := ⟨k + 1, hk⟩
  have r1 : Reaches (4 * a' + 1) a := sib_reaches s1 hk
  have r2 : Reaches (16 * a' + 5) a := sib_reaches s2 hk
  have hcases : a' % 3 = 0 ∨ a' % 3 = 1 ∨ a' % 3 = 2 := by omega
  rcases hcases with h | h | h
  · by_cases hp : 4 * a' + 1 ∈ Per
    · exact ⟨16 * a' + 5, by omega, by omega, sib_not_per s12 hp, r2, by omega⟩
    · exact ⟨4 * a' + 1, by omega, by omega, hp, r1, by omega⟩
  · by_cases hp : a' ∈ Per
    · exact ⟨4 * a' + 1, by omega, by omega, sib_not_per s1 hp, r1, by omega⟩
    · exact ⟨a', hodd, by omega, hp, r0, by omega⟩
  · by_cases hp : a' ∈ Per
    · exact ⟨16 * a' + 5, by omega, by omega, sib_not_per s2 hp, r2, by omega⟩
    · exact ⟨a', hodd, by omega, hp, r0, by omega⟩

/-! ### The linear count, and the reciprocal bound, from the atom count -/

open Classical in
/-- The statement of Theorem 36.6 implies the statement of Theorem 36.7. -/
theorem linearCount_of_atomCount {c : ℚ} (hc : 0 < c) {d0 : ℕ} (H : AtomCount c d0) :
    LinearCount (c / 88) (22 * 2 ^ d0) := by
  intro a ha h3 x hx
  obtain ⟨b, hb, hb3, hbper, hreach, hble⟩ := exists_nonper_pred ha h3
  have hbx : 2 ^ d0 * b ≤ x := by
    calc 2 ^ d0 * b ≤ 2 ^ d0 * (22 * a) := Nat.mul_le_mul_left _ hble
      _ = 22 * 2 ^ d0 * a := by ring
      _ ≤ x := hx
  have h1 := count_ge_of_atomCount hc H hb hb3 (not_chain_self_of_not_per hbper) hbx
  have hsub : ((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ Reaches n b)).card ≤
      ((Finset.range (x + 1)).filter (fun n => n % 2 = 1 ∧ Reaches n a)).card := by
    apply Finset.card_le_card
    intro n hn
    simp only [Finset.mem_filter] at hn ⊢
    obtain ⟨k1, hk1⟩ := hn.2.2
    obtain ⟨k2, hk2⟩ := hreach
    exact ⟨hn.1, hn.2.1, ⟨k2 + k1, by rw [Function.iterate_add_apply, hk1, hk2]⟩⟩
  have haq : (0 : ℚ) < (a : ℚ) := by
    have : 0 < a := by omega
    exact_mod_cast this
  have hbq : (0 : ℚ) < (b : ℚ) := by
    have : 0 < b := by omega
    exact_mod_cast this
  have hbl : (b : ℚ) ≤ 22 * (a : ℚ) := by exact_mod_cast hble
  have hxq : (0 : ℚ) ≤ (x : ℚ) := by positivity
  calc c / 88 * (x : ℚ) / (a : ℚ) ≤ c / 4 * (x : ℚ) / (b : ℚ) := by
        rw [div_le_div_iff₀ haq hbq]
        nlinarith [mul_le_mul_of_nonneg_left hbl (mul_nonneg hc.le hxq)]
    _ ≤ _ := h1
    _ ≤ _ := by exact_mod_cast hsub

/-- The statement of Theorem 36.6 implies Theorem 36.12, with the constant made explicit. -/
theorem recip_sum_le_of_atomCount {c : ℚ} (hc : 0 < c) {d0 : ℕ} (H : AtomCount c d0)
    {G : Set ℕ} (hG : ∀ g ∈ G, T g ∈ G) (F : Finset ℕ)
    (hF : ∀ y ∈ F, y % 2 = 1 ∧ y ∈ G ∧ 3 * y + 1 ∉ G) :
    ∑ y ∈ F, (1 : ℚ) / y ≤ 748 / c := by
  have h := recip_sum_le_of_linearCount (by positivity : (0 : ℚ) < c / 88)
    (linearCount_of_atomCount hc H) hG F hF
  have e : (17 : ℚ) / (2 * (c / 88)) = 748 / c := by
    field_simp
    ring
  rwa [e] at h

end Collatz
