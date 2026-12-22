import Mathlib

/-!
# Two arithmetic steps behind the uniform atom bound (ledger Section 35)

The Syracuse offset of a word `(a_1, ..., a_d)` of positive integers with total `A` is
`B = ∑_i 3^(i-1) 2^(A - (a_1 + ... + a_i))`. Read from the last letter, `B` obeys
`B (a_d :: rest) = 2^(a_d) * B rest + 3^(d-1)`.

* `Bv_injective`: for a fixed length and a fixed total, the word is determined by `B`
  (fixed-total injectivity).
* `card_class_le`: a set of integers in one residue class modulo `M` inside an interval of
  length `len` has at most `len / M + 1` elements (the count used in the weighted residue lemma).

These are the two arithmetic inputs of the kernel bound; the measure theory, Tao's mixing
proposition and the construction of the selected blocks are not formalised here.
-/

namespace Collatz.Atoms

/-- The integer offset of a word listed from its last letter to its first. -/
def Bv : List ℕ → ℕ
  | [] => 0
  | a :: l => 2 ^ a * Bv l + 3 ^ l.length

theorem Bv_odd : ∀ l : List ℕ, l ≠ [] → (∀ a ∈ l, 1 ≤ a) → Bv l % 2 = 1 := by
  intro l hl hpos
  cases l with
  | nil => exact absurd rfl hl
  | cons a l' =>
    have ha : 1 ≤ a := hpos a (by simp)
    obtain ⟨k, rfl⟩ : ∃ k, a = k + 1 := ⟨a - 1, by omega⟩
    have h3 : 3 ^ l'.length % 2 = 1 := by
      have : Odd (3 ^ l'.length) := Odd.pow (by decide)
      exact Nat.odd_iff.mp this
    have : Bv ((k + 1) :: l') = 2 * (2 ^ k * Bv l') + 3 ^ l'.length := by
      simp only [Bv]; ring
    omega

/-- Fixed-total injectivity: same length, same total and same offset force the same word. -/
theorem Bv_injective : ∀ l m : List ℕ, (∀ a ∈ l, 1 ≤ a) → (∀ a ∈ m, 1 ≤ a) →
    l.length = m.length → l.sum = m.sum → Bv l = Bv m → l = m := by
  intro l
  induction l with
  | nil =>
    intro m _ _ hlen _ _
    exact (List.length_eq_zero_iff.mp hlen.symm).symm
  | cons a l' ih =>
    intro m hl hm hlen hsum hB
    cases m with
    | nil => simp at hlen
    | cons a' m' =>
      have hlen' : l'.length = m'.length := by simpa using hlen
      have hl' : ∀ x ∈ l', 1 ≤ x := fun x hx => hl x (by simp [hx])
      have hm' : ∀ x ∈ m', 1 ≤ x := fun x hx => hm x (by simp [hx])
      have hmul : 2 ^ a * Bv l' = 2 ^ a' * Bv m' := by
        simp only [Bv, hlen'] at hB; omega
      have hsum' : a + l'.sum = a' + m'.sum := by simpa using hsum
      by_cases hnil : l' = []
      · have hm0 : m' = [] := List.length_eq_zero_iff.mp (by rw [← hlen', hnil]; rfl)
        subst hnil; subst hm0
        simp at hsum'
        rw [hsum']
      · have hmnil : m' ≠ [] := by
          intro h; apply hnil
          exact List.length_eq_zero_iff.mp (by rw [hlen', h]; rfl)
        have ho1 := Bv_odd l' hnil hl'
        have ho2 := Bv_odd m' hmnil hm'
        have haa : a = a' := by
          rcases Nat.lt_trichotomy a a' with h | h | h
          · exfalso
            obtain ⟨k, rfl⟩ : ∃ k, a' = a + (k + 1) := ⟨a' - a - 1, by omega⟩
            have h2 : 2 ^ a * Bv l' = 2 ^ a * (2 * (2 ^ k * Bv m')) := by rw [hmul]; ring
            have h3 : Bv l' = 2 * (2 ^ k * Bv m') := Nat.eq_of_mul_eq_mul_left (by positivity) h2
            omega
          · exact h
          · exfalso
            obtain ⟨k, rfl⟩ : ∃ k, a = a' + (k + 1) := ⟨a - a' - 1, by omega⟩
            have h2 : 2 ^ a' * Bv m' = 2 ^ a' * (2 * (2 ^ k * Bv l')) := by rw [← hmul]; ring
            have h3 : Bv m' = 2 * (2 ^ k * Bv l') := Nat.eq_of_mul_eq_mul_left (by positivity) h2
            omega
        subst haa
        have hBv : Bv l' = Bv m' := Nat.eq_of_mul_eq_mul_left (by positivity) hmul
        have := ih m' hl' hm' hlen' (by omega) hBv
        rw [this]

/-- Integers of one residue class modulo `M` in an interval of length `len`: at most
`len / M + 1` of them. -/
theorem card_class_le (s : Finset ℤ) (M : ℕ) (hM : 0 < M) (lo : ℤ) (len : ℕ) (c : ℤ)
    (hs : ∀ x ∈ s, lo ≤ x ∧ x ≤ lo + len ∧ x % (M : ℤ) = c) :
    s.card ≤ len / M + 1 := by
  have hMz : (0 : ℤ) < (M : ℤ) := by exact_mod_cast hM
  let f : ℤ → ℕ := fun x => ((x - lo) / (M : ℤ)).toNat
  have hmaps : ∀ x ∈ s, f x ∈ Finset.range (len / M + 1) := by
    intro x hx
    obtain ⟨h1, h2, _⟩ := hs x hx
    have h0 : 0 ≤ (x - lo) / (M : ℤ) := Int.ediv_nonneg (by omega) hMz.le
    have hle : (x - lo) / (M : ℤ) ≤ ((len / M : ℕ) : ℤ) := by
      have : (x - lo) / (M : ℤ) ≤ (len : ℤ) / (M : ℤ) := Int.ediv_le_ediv hMz (by omega)
      simpa using this
    simp only [Finset.mem_range, f]
    omega
  have hinj : Set.InjOn f (s : Set ℤ) := by
    intro x hx y hy hxy
    obtain ⟨hx1, _, hx3⟩ := hs x hx
    obtain ⟨hy1, _, hy3⟩ := hs y hy
    have hqx : 0 ≤ (x - lo) / (M : ℤ) := Int.ediv_nonneg (by omega) hMz.le
    have hqy : 0 ≤ (y - lo) / (M : ℤ) := Int.ediv_nonneg (by omega) hMz.le
    have hq : (x - lo) / (M : ℤ) = (y - lo) / (M : ℤ) := by
      simp only [f] at hxy; omega
    have hr : (x - lo) % (M : ℤ) = (y - lo) % (M : ℤ) := by
      rw [Int.sub_emod, Int.sub_emod y, hx3, hy3]
    have ex := Int.emod_add_mul_ediv (x - lo) (M : ℤ)
    have ey := Int.emod_add_mul_ediv (y - lo) (M : ℤ)
    rw [hq, hr] at ex
    omega
  calc s.card = (s.image f).card := (Finset.card_image_of_injOn hinj).symm
    _ ≤ (Finset.range (len / M + 1)).card :=
        Finset.card_le_card (fun y hy => by
          obtain ⟨x, hx, rfl⟩ := Finset.mem_image.mp hy
          exact hmaps x hx)
    _ = len / M + 1 := Finset.card_range _

end Collatz.Atoms

/-!
## The tree criterion (Proposition T of `KL_ASYMPTOTICS.md`) in abstract form

`G` is monotone and superadditive on vectors. If `G^[D] 1 ≥ 1` for some `D ≥ 1`, then
`w = ∑_{i < D} G^[i] 1` satisfies `w ≤ G w`. If moreover `G w = L (G w) + s w` with `s` monotone,
then `c = G w` satisfies `c ≤ L c + s c`: it is a feasible point of the program `c ≤ F c`,
`F c = L c + s c`.
-/

namespace Collatz.Tree

variable {ι : Type*}

theorem superadd_sum (G : (ι → ℝ) → (ι → ℝ)) (hsup : ∀ x y, G x + G y ≤ G (x + y))
    (f : ℕ → ι → ℝ) : ∀ n : ℕ,
    ∑ i ∈ Finset.range (n + 1), G (f i) ≤ G (∑ i ∈ Finset.range (n + 1), f i) := by
  intro n
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ (fun i => f i)]
    exact le_trans (add_le_add ih le_rfl) (hsup _ _)

/-- `w ≤ G w` for the sum of the first `D` iterates of the constant vector. -/
theorem sum_iter_le (G : (ι → ℝ) → (ι → ℝ)) (hsup : ∀ x y, G x + G y ≤ G (x + y))
    (n : ℕ) (hD : (1 : ι → ℝ) ≤ G^[n + 1] 1) :
    ∑ i ∈ Finset.range (n + 1), G^[i] (1 : ι → ℝ) ≤
      G (∑ i ∈ Finset.range (n + 1), G^[i] (1 : ι → ℝ)) := by
  have h1 := superadd_sum G hsup (fun i => G^[i] (1 : ι → ℝ)) n
  have h2 : ∑ i ∈ Finset.range (n + 1), G (G^[i] (1 : ι → ℝ)) =
      ∑ i ∈ Finset.range (n + 1), G^[i + 1] (1 : ι → ℝ) := by
    apply Finset.sum_congr rfl
    intro i _
    exact (Function.iterate_succ_apply' G i 1).symm
  have h3 : ∑ i ∈ Finset.range (n + 1), G^[i + 1] (1 : ι → ℝ) + G^[0] (1 : ι → ℝ) =
      ∑ i ∈ Finset.range (n + 1), G^[i] (1 : ι → ℝ) + G^[n + 1] (1 : ι → ℝ) := by
    rw [← Finset.sum_range_succ' (fun i => G^[i] (1 : ι → ℝ)) (n + 1),
      Finset.sum_range_succ (fun i => G^[i] (1 : ι → ℝ)) (n + 1)]
  have h4 : ∑ i ∈ Finset.range (n + 1), G^[i] (1 : ι → ℝ) ≤
      ∑ i ∈ Finset.range (n + 1), G^[i + 1] (1 : ι → ℝ) := by
    have h0 : G^[0] (1 : ι → ℝ) = 1 := rfl
    rw [h0] at h3
    intro j
    have e := congrFun h3 j
    have d := hD j
    simp only [Pi.add_apply, Pi.one_apply] at e d
    linarith
  calc ∑ i ∈ Finset.range (n + 1), G^[i] (1 : ι → ℝ)
      ≤ ∑ i ∈ Finset.range (n + 1), G^[i + 1] (1 : ι → ℝ) := h4
    _ = ∑ i ∈ Finset.range (n + 1), G (G^[i] (1 : ι → ℝ)) := h2.symm
    _ ≤ G (∑ i ∈ Finset.range (n + 1), G^[i] (1 : ι → ℝ)) := h1

/-- The feasible point: `c = G w` satisfies `c ≤ L c + s c` and `c ≥ 1`. -/
theorem feasible_of_tree (G L s : (ι → ℝ) → (ι → ℝ))
    (hsup : ∀ x y, G x + G y ≤ G (x + y)) (hpos : ∀ x, 0 ≤ x → 0 ≤ G x)
    (hs : ∀ x y, x ≤ y → s x ≤ s y) (hG : ∀ x, G x = L (G x) + s x)
    (n : ℕ) (hD : (1 : ι → ℝ) ≤ G^[n + 1] 1) :
    ∃ c : ι → ℝ, (∀ j, 1 ≤ c j) ∧ c ≤ L c + s c := by
  have hit : ∀ i : ℕ, (0 : ι → ℝ) ≤ G^[i] 1 := by
    intro i
    induction i with
    | zero => intro j; simp
    | succ i ih => rw [Function.iterate_succ_apply']; exact hpos _ ih
  have hw1 : (1 : ι → ℝ) ≤ ∑ i ∈ Finset.range (n + 1), G^[i] (1 : ι → ℝ) := by
    rw [Finset.sum_range_succ' (fun i => G^[i] (1 : ι → ℝ)) n]
    have h0 : (0 : ι → ℝ) ≤ ∑ i ∈ Finset.range n, G^[i + 1] (1 : ι → ℝ) :=
      Finset.sum_nonneg (fun i _ => hit (i + 1))
    intro j
    have := h0 j
    simp only [Pi.add_apply, Function.iterate_zero, id_eq, Pi.one_apply, Pi.zero_apply] at this ⊢
    linarith
  have hw := sum_iter_le G hsup n hD
  refine ⟨G (∑ i ∈ Finset.range (n + 1), G^[i] (1 : ι → ℝ)), ?_, ?_⟩
  · intro j
    exact le_trans (hw1 j) (hw j)
  · have h1 := hG (∑ i ∈ Finset.range (n + 1), G^[i] (1 : ι → ℝ))
    have h2 := hs _ _ hw
    intro j
    have e := congrFun h1 j
    have d := h2 j
    simp only [Pi.add_apply] at e ⊢
    linarith

end Collatz.Tree
