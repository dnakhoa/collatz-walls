import TwistedDecay.SliceCount

/-!
# The blocks (ledger Section 35, item 4, with simpler parameters)

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with the lab's `TwistedDecay` and `CollatzCore` files.

Stage (iii). The parameters chosen here differ from the ledger's (`b₀ = 10 ^ 6`, ratio `1.01`,
window `b ^ (3/5)`); they are polynomial, which exponent 6 allows:

* block `j` has length `J + j` (a parameter `J ≥ 1`, chosen once, below);
* block `N` starts at `dpos J N = N J + N (N - 1) / 2` (`two_mul_dpos`);
* a block `u` of length `b` is *typical* (`Win`) when `9 b ≤ 5 · total u ≤ 11 b`, that is
  `|total u - 2 b| ≤ b / 5`;
* `Good J N w`: `w` has length `dpos J N` and each of its `N` blocks is typical.

Proved here, for `Good J N w`:

* `good_total`: `9 · dpos ≤ 5 · total ≤ 11 · dpos`;
* `exponent_bound`: for `N ≥ 44`, `3 ^ dpos J (N + 2) · 2 ^ N ≤ 2 ^ total` (from `3 ^ 5 ≤ 2 ^ 8`);
* `Bw_good`: `Bw w ≤ B0 J · 2 ^ total`, with `B0 J = 44 · 3 ^ dpos J 44 + 2`;
* `pE_not_good_le`: the probability that a random word of length `dpos J N` is not good is at most
  the sum over the blocks of `2 exp (-(J + j) / 800)` (union bound and the development's Chernoff
  bound `geom2PNatListPMF_centeredWeight_absTail_le_min`).
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao Collatz Collatz.Atoms
open Classical

noncomputable section

/-! ### Positions -/

/-- The start of block `N`. -/
def dpos (J : ℕ) : ℕ → ℕ
  | 0 => 0
  | N + 1 => dpos J N + (J + N)

theorem dpos_succ (J N : ℕ) : dpos J (N + 1) = dpos J N + (J + N) := rfl

theorem two_mul_dpos (J N : ℕ) : 2 * dpos J N + N = N * (N + 2 * J) := by
  induction N with
  | zero => simp [dpos]
  | succ N ih =>
    rw [dpos_succ]
    nlinarith [ih]

theorem dpos_mono (J : ℕ) {M N : ℕ} (h : M ≤ N) : dpos J M ≤ dpos J N := by
  induction N, h using Nat.le_induction with
  | base => exact le_refl _
  | succ N _ ih => rw [dpos_succ]; omega

/-! ### Typical blocks and good heads -/

/-- A typical block: length `J + N`, total within `(J + N) / 5` of twice the length. -/
def Win (J N : ℕ) (u : List ℕ+) : Prop :=
  u.length = J + N ∧ 9 * (J + N) ≤ 5 * taoTupleWeight u ∧ 5 * taoTupleWeight u ≤ 11 * (J + N)

/-- A good head: `N` typical blocks. -/
def Good (J : ℕ) : ℕ → List ℕ+ → Prop
  | 0, w => w = []
  | N + 1, w => Good J N (w.take (dpos J N)) ∧ Win J N (w.drop (dpos J N))

theorem good_length (J : ℕ) : ∀ N (w : List ℕ+), Good J N w → w.length = dpos J N
  | 0, w, h => by
    have : w = [] := h
    subst this
    rfl
  | N + 1, w, h => by
    obtain ⟨h1, h2⟩ := h
    have e1 := good_length J N _ h1
    have e2 := h2.1
    rw [List.length_take] at e1
    rw [List.length_drop] at e2
    rw [dpos_succ]
    omega

theorem good_append_iff (J N : ℕ) (w u : List ℕ+) (hw : w.length = dpos J N) :
    Good J (N + 1) (w ++ u) ↔ Good J N w ∧ Win J N u := by
  show Good J N ((w ++ u).take (dpos J N)) ∧ Win J N ((w ++ u).drop (dpos J N)) ↔ _
  rw [List.take_append_of_le_length (by omega), List.take_of_length_le (by omega),
    List.drop_append_of_le_length (by omega), List.drop_of_length_le (by omega), List.nil_append]

theorem good_split (J N : ℕ) (w : List ℕ+) (h : Good J (N + 1) w) :
    w = w.take (dpos J N) ++ w.drop (dpos J N) ∧ Good J N (w.take (dpos J N)) ∧
      Win J N (w.drop (dpos J N)) :=
  ⟨(List.take_append_drop _ _).symm, h.1, h.2⟩

theorem good_total (J : ℕ) : ∀ N (w : List ℕ+), Good J N w →
    9 * dpos J N ≤ 5 * taoTupleWeight w ∧ 5 * taoTupleWeight w ≤ 11 * dpos J N
  | 0, w, h => by
    have : w = [] := h
    subst this
    simp [dpos]
  | N + 1, w, h => by
    obtain ⟨h1, h2⟩ := h
    have ih := good_total J N _ h1
    have hw : taoTupleWeight w = taoTupleWeight (w.take (dpos J N)) +
        taoTupleWeight (w.drop (dpos J N)) := by
      conv_lhs => rw [← List.take_append_drop (dpos J N) w]
      rw [taoTupleWeight_append]
    rw [hw, dpos_succ]
    obtain ⟨_, h3, h4⟩ := h2
    constructor <;> omega

theorem good_total_bounds (J N : ℕ) (w : List ℕ+) (h : Good J N w) :
    dpos J N ≤ taoTupleWeight w ∧ taoTupleWeight w ≤ 3 * dpos J N := by
  have := good_total J N w h
  constructor <;> omega

/-! ### The finite set of good heads -/

theorem finite_words (n Amax : ℕ) :
    {w : List ℕ+ | w.length = n ∧ taoTupleWeight w ≤ Amax}.Finite := by
  have hsum : Summable fun as : List ℕ+ => (geom2PNatListPMF n as).toReal :=
    ENNReal.summable_toReal (PMF.tsum_coe_ne_top (geom2PNatListPMF n))
  have hpos : (0 : ℝ) < (1 / 2 : ℝ) ^ Amax := by positivity
  have hev := hsum.tendsto_cofinite_zero.eventually (gt_mem_nhds hpos)
  rw [Filter.eventually_cofinite] at hev
  refine hev.subset ?_
  intro w hw
  obtain ⟨hl, hA⟩ := hw
  simp only [Set.mem_setOf_eq, not_lt]
  rw [geom2_apply_toReal_of_length hl]
  exact pow_le_pow_of_le_one (by norm_num) (by norm_num) hA

theorem good_finite (J N : ℕ) : {w : List ℕ+ | Good J N w}.Finite :=
  (finite_words (dpos J N) (3 * dpos J N)).subset (fun w hw =>
    ⟨good_length J N w hw, (good_total_bounds J N w hw).2⟩)

/-- The finite set of good heads. -/
def GoodSet (J N : ℕ) : Finset (List ℕ+) := (good_finite J N).toFinset

theorem mem_goodSet {J N : ℕ} {w : List ℕ+} : w ∈ GoodSet J N ↔ Good J N w := by
  unfold GoodSet
  rw [Set.Finite.mem_toFinset]
  rfl

theorem card_totals_le (J N : ℕ) :
    ((GoodSet J N).image taoTupleWeight).card ≤ 2 * dpos J N + 1 := by
  have hsub : (GoodSet J N).image taoTupleWeight ⊆ Finset.Icc (dpos J N) (3 * dpos J N) := by
    intro A hA
    obtain ⟨w, hw, rfl⟩ := Finset.mem_image.mp hA
    have := good_total_bounds J N w (mem_goodSet.mp hw)
    exact Finset.mem_Icc.mpr this
  calc _ ≤ (Finset.Icc (dpos J N) (3 * dpos J N)).card := Finset.card_le_card hsub
    _ = 2 * dpos J N + 1 := by rw [Nat.card_Icc]; omega

/-! ### The integer offsets of good heads -/

theorem Bv_append (l1 l2 : List ℕ) :
    Bv (l1 ++ l2) = 2 ^ l1.sum * Bv l2 + 3 ^ l2.length * Bv l1 := by
  induction l1 with
  | nil => simp [Bv]
  | cons a l ih =>
    simp only [List.cons_append, Bv, List.length_append, List.sum_cons, ih]
    ring

theorem Bw_append (w u : List ℕ+) :
    Bw (w ++ u) = 2 ^ taoTupleWeight u * Bw w + 3 ^ w.length * Bw u := by
  unfold Bw
  rw [List.reverse_append, List.map_append, Bv_append, sum_map_val_reverse, List.length_map,
    List.length_reverse]

theorem Bv_le (l : List ℕ) (hl : ∀ a ∈ l, 1 ≤ a) :
    2 ^ l.length * Bv l ≤ 3 ^ l.length * 2 ^ l.sum := by
  induction l with
  | nil => simp [Bv]
  | cons a l ih =>
    have ha : 1 ≤ a := hl a (by simp)
    have ih' := ih (fun b hb => hl b (List.mem_cons_of_mem a hb))
    have hls : l.length ≤ l.sum := List.length_le_sum_of_one_le l (fun b hb => hl b
      (List.mem_cons_of_mem a hb))
    have hp : 2 ^ (l.length + 1) ≤ 2 ^ (a + l.sum) :=
      Nat.pow_le_pow_right (by norm_num) (by omega)
    simp only [Bv, List.length_cons, List.sum_cons]
    set X := 3 ^ l.length
    have e1 : 2 ^ (l.length + 1) * (2 ^ a * Bv l + X) =
        2 * 2 ^ a * (2 ^ l.length * Bv l) + 2 ^ (l.length + 1) * X := by ring
    have e2 : 3 ^ (l.length + 1) * 2 ^ (a + l.sum) = 2 * 2 ^ a * (X * 2 ^ l.sum) +
        2 ^ (a + l.sum) * X := by
      simp only [X]
      ring
    rw [e1, e2]
    apply Nat.add_le_add
    · exact Nat.mul_le_mul_left _ ih'
    · exact Nat.mul_le_mul_right _ hp

theorem Bw_le_of_length (u : List ℕ+) :
    2 ^ u.length * Bw u ≤ 3 ^ u.length * 2 ^ taoTupleWeight u := by
  have h := Bv_le (u.reverse.map PNat.val) (by
    intro a ha
    obtain ⟨v, _, rfl⟩ := List.mem_map.mp ha
    exact Nat.succ_le_of_lt v.pos)
  rw [List.length_map, List.length_reverse, sum_map_val_reverse] at h
  exact h

/-- **The exponent bound** (ledger (B3), here with `3 ^ 5 ≤ 2 ^ 8`), for any total `A` with
`9 · dpos J N ≤ 5 A`. -/
theorem exponent_bound_of (J N : ℕ) (hN : 44 ≤ N) (A : ℕ) (ht : 9 * dpos J N ≤ 5 * A) :
    3 ^ dpos J (N + 2) * 2 ^ N ≤ 2 ^ A := by
  have hd := two_mul_dpos J N
  have h2 : dpos J (N + 2) = dpos J N + (J + N) + (J + (N + 1)) := by
    rw [dpos_succ, dpos_succ]
  have hNN : 44 * N ≤ N * N := Nat.mul_le_mul_right N hN
  have hNJ : 44 * J ≤ N * J := Nat.mul_le_mul_right J hN
  have hkey : 8 * dpos J (N + 2) + 5 * N ≤ 5 * A := by
    rw [h2]
    nlinarith
  have h35 : (3 : ℕ) ^ 5 ≤ 2 ^ 8 := by norm_num
  apply (Nat.pow_le_pow_iff_left (show (5 : ℕ) ≠ 0 by norm_num)).mp
  calc (3 ^ dpos J (N + 2) * 2 ^ N) ^ 5 = (3 ^ 5) ^ dpos J (N + 2) * 2 ^ (5 * N) := by
        simp only [mul_pow, ← pow_mul]
        ring
    _ ≤ (2 ^ 8) ^ dpos J (N + 2) * 2 ^ (5 * N) :=
        Nat.mul_le_mul_right _ (Nat.pow_le_pow_left h35 _)
    _ = 2 ^ (8 * dpos J (N + 2) + 5 * N) := by rw [← pow_mul, ← pow_add]
    _ ≤ 2 ^ (5 * A) := Nat.pow_le_pow_right (by norm_num) hkey
    _ = (2 ^ A) ^ 5 := by rw [← pow_mul, mul_comm]

theorem exponent_bound (J N : ℕ) (hN : 44 ≤ N) (w : List ℕ+) (h : Good J N w) :
    3 ^ dpos J (N + 2) * 2 ^ N ≤ 2 ^ taoTupleWeight w :=
  exponent_bound_of J N hN _ (good_total J N w h).1

/-- The increments of the offset bound. -/
def epsB (J j : ℕ) : ℝ := if j < 44 then (3 : ℝ) ^ dpos J 44 else (1 / 2 : ℝ) ^ j

theorem epsB_nonneg (J j : ℕ) : 0 ≤ epsB J j := by
  unfold epsB
  split_ifs <;> positivity

/-- The offset bound of a good head (ledger (B4)). -/
theorem Bw_good_real (J : ℕ) : ∀ N (w : List ℕ+), Good J N w →
    (Bw w : ℝ) ≤ (∑ j ∈ Finset.range N, epsB J j) * 2 ^ taoTupleWeight w
  | 0, w, h => by
    have : w = [] := h
    subst this
    simp [Bw, Bv]
  | N + 1, w, h => by
    obtain ⟨hsplit, hg, hwin⟩ := good_split J N w h
    set w0 := w.take (dpos J N)
    set u := w.drop (dpos J N)
    have ih := Bw_good_real J N w0 hg
    have hl0 : w0.length = dpos J N := good_length J N w0 hg
    have hlu : u.length = J + N := hwin.1
    have hwt : taoTupleWeight w = taoTupleWeight w0 + taoTupleWeight u := by
      rw [hsplit, taoTupleWeight_append]
    have hB : Bw w = 2 ^ taoTupleWeight u * Bw w0 + 3 ^ w0.length * Bw u := by
      rw [hsplit, Bw_append]
    have hu := Bw_le_of_length u
    rw [hlu] at hu
    -- the increment
    have hinc : (3 : ℝ) ^ dpos J (N + 1) ≤ epsB J N * 2 ^ taoTupleWeight w0 := by
      unfold epsB
      split_ifs with hN
      · have h1 : (3 : ℝ) ^ dpos J (N + 1) ≤ 3 ^ dpos J 44 :=
          pow_le_pow_right₀ (by norm_num) (dpos_mono J (by omega))
        have h2 : (1 : ℝ) ≤ 2 ^ taoTupleWeight w0 := one_le_pow₀ (by norm_num)
        nlinarith [pow_nonneg (show (0 : ℝ) ≤ 3 by norm_num) (dpos J 44)]
      · have he := exponent_bound J N (by omega) w0 hg
        have he' : ((3 ^ dpos J (N + 2) * 2 ^ N : ℕ) : ℝ) ≤ ((2 ^ taoTupleWeight w0 : ℕ) : ℝ) := by
          exact_mod_cast he
        push_cast at he'
        have h3 : (3 : ℝ) ^ dpos J (N + 1) ≤ 3 ^ dpos J (N + 2) :=
          pow_le_pow_right₀ (by norm_num) (dpos_mono J (by omega))
        have h4 : (1 / 2 : ℝ) ^ N * 2 ^ N = 1 := by rw [← mul_pow]; norm_num
        calc (3 : ℝ) ^ dpos J (N + 1) ≤ 3 ^ dpos J (N + 2) * ((1 / 2 : ℝ) ^ N * 2 ^ N) := by
              rw [h4, mul_one]; exact h3
          _ = (1 / 2 : ℝ) ^ N * (3 ^ dpos J (N + 2) * 2 ^ N) := by ring
          _ ≤ (1 / 2 : ℝ) ^ N * 2 ^ taoTupleWeight w0 :=
              mul_le_mul_of_nonneg_left he' (by positivity)
    -- assemble
    have hu' : (2 : ℝ) ^ (J + N) * (Bw u : ℝ) ≤ 3 ^ (J + N) * 2 ^ taoTupleWeight u := by
      exact_mod_cast hu
    have hdpos : dpos J (N + 1) = dpos J N + (J + N) := rfl
    rw [hB, hwt, Finset.sum_range_succ]
    push_cast
    rw [hl0]
    have h2u : (0 : ℝ) < 2 ^ taoTupleWeight u := by positivity
    have h2J : (0 : ℝ) < 2 ^ (J + N) := by positivity
    have hBu : (3 : ℝ) ^ dpos J N * (Bw u : ℝ) ≤
        3 ^ dpos J (N + 1) * 2 ^ taoTupleWeight u := by
      rw [hdpos, pow_add]
      have : (Bw u : ℝ) ≤ 3 ^ (J + N) * 2 ^ taoTupleWeight u := by
        have h1 : (1 : ℝ) ≤ 2 ^ (J + N) := one_le_pow₀ (by norm_num)
        nlinarith [Nat.cast_nonneg (α := ℝ) (Bw u)]
      calc (3 : ℝ) ^ dpos J N * (Bw u : ℝ) ≤ 3 ^ dpos J N * (3 ^ (J + N) *
            2 ^ taoTupleWeight u) := mul_le_mul_of_nonneg_left this (by positivity)
        _ = 3 ^ dpos J N * 3 ^ (J + N) * 2 ^ taoTupleWeight u := by ring
    have hS := ih
    set S := ∑ j ∈ Finset.range N, epsB J j
    calc (2 : ℝ) ^ taoTupleWeight u * (Bw w0 : ℝ) + 3 ^ dpos J N * (Bw u : ℝ)
        ≤ 2 ^ taoTupleWeight u * (S * 2 ^ taoTupleWeight w0) +
            3 ^ dpos J (N + 1) * 2 ^ taoTupleWeight u :=
          add_le_add (mul_le_mul_of_nonneg_left hS h2u.le) hBu
      _ ≤ 2 ^ taoTupleWeight u * (S * 2 ^ taoTupleWeight w0) +
            (epsB J N * 2 ^ taoTupleWeight w0) * 2 ^ taoTupleWeight u :=
          add_le_add (le_refl _) (mul_le_mul_of_nonneg_right hinc h2u.le)
      _ = (S + epsB J N) * 2 ^ (taoTupleWeight w0 + taoTupleWeight u) := by ring

theorem sum_epsB_le (J N : ℕ) :
    ∑ j ∈ Finset.range N, epsB J j ≤ 44 * (3 : ℝ) ^ dpos J 44 + 2 := by
  have h1 : ∀ j, epsB J j ≤ (if j < 44 then (3 : ℝ) ^ dpos J 44 else 0) + (1 / 2 : ℝ) ^ j := by
    intro j
    unfold epsB
    split_ifs
    · have : (0 : ℝ) ≤ (1 / 2 : ℝ) ^ j := by positivity
      linarith
    · simp
  calc ∑ j ∈ Finset.range N, epsB J j
      ≤ ∑ j ∈ Finset.range N, ((if j < 44 then (3 : ℝ) ^ dpos J 44 else 0) + (1 / 2 : ℝ) ^ j) :=
        Finset.sum_le_sum (fun j _ => h1 j)
    _ = ∑ j ∈ Finset.range N, (if j < 44 then (3 : ℝ) ^ dpos J 44 else 0) +
          ∑ j ∈ Finset.range N, (1 / 2 : ℝ) ^ j := Finset.sum_add_distrib
    _ ≤ ∑ j ∈ Finset.range 44, (3 : ℝ) ^ dpos J 44 + 2 := by
        apply add_le_add
        · rw [← Finset.sum_filter]
          calc ∑ j ∈ (Finset.range N).filter (fun j => j < 44), (3 : ℝ) ^ dpos J 44
              ≤ ∑ j ∈ Finset.range 44, (3 : ℝ) ^ dpos J 44 := by
                apply Finset.sum_le_sum_of_subset_of_nonneg
                · intro j hj
                  exact Finset.mem_range.mpr (Finset.mem_filter.mp hj).2
                · intro _ _ _
                  positivity
            _ = ∑ j ∈ Finset.range 44, (3 : ℝ) ^ dpos J 44 := rfl
        · calc ∑ j ∈ Finset.range N, (1 / 2 : ℝ) ^ j ≤ ∑' j, (1 / 2 : ℝ) ^ j :=
                Summable.sum_le_tsum _ (fun _ _ => by positivity)
                  (summable_geometric_of_lt_one (by norm_num) (by norm_num))
            _ = 2 := by rw [tsum_geometric_of_lt_one (by norm_num) (by norm_num)]; norm_num
    _ = 44 * (3 : ℝ) ^ dpos J 44 + 2 := by simp

/-- The constant of the offset bound. -/
def B0 (J : ℕ) : ℕ := 44 * 3 ^ dpos J 44 + 2

theorem Bw_good (J N : ℕ) (w : List ℕ+) (h : Good J N w) :
    Bw w ≤ B0 J * 2 ^ taoTupleWeight w := by
  have h1 := Bw_good_real J N w h
  have h2 := sum_epsB_le J N
  have h3 : (Bw w : ℝ) ≤ (44 * (3 : ℝ) ^ dpos J 44 + 2) * 2 ^ taoTupleWeight w :=
    h1.trans (mul_le_mul_of_nonneg_right h2 (by positivity))
  unfold B0
  exact_mod_cast h3

/-! ### The union bound -/

/-- The indicator of a proposition, always with the classical decision (so that no two
occurrences carry different `Decidable` instances). -/
def ind (P : Prop) : ENNReal := @ite _ P (Classical.propDecidable P) 1 0

@[simp] theorem ind_true : ind True = 1 := by unfold ind; rw [if_pos trivial]

@[simp] theorem ind_false : ind False = 0 := by unfold ind; rw [if_neg (fun h => h)]

theorem ind_le_one (P : Prop) : ind P ≤ 1 := by
  unfold ind
  by_cases h : P
  · rw [if_pos h]
  · rw [if_neg h]; exact zero_le _

/-- The probability of a gate, for words of length `n`, in `ℝ≥0∞`. -/
def pE (n : ℕ) (G : List ℕ+ → Prop) : ENNReal :=
  ∑' as, geom2PNatListPMF n as * ind (G as)

theorem pE_le_one (n : ℕ) (G : List ℕ+ → Prop) : pE n G ≤ 1 := by
  calc pE n G ≤ ∑' as, geom2PNatListPMF n as :=
        ENNReal.tsum_le_tsum (fun as => mul_le_of_le_one_right' (ind_le_one _))
    _ = 1 := PMF.tsum_coe _

theorem pE_ne_top (n : ℕ) (G : List ℕ+ → Prop) : pE n G ≠ ⊤ :=
  ne_top_of_le_ne_top ENNReal.one_ne_top (pE_le_one n G)

theorem pE_not_good_zero (J : ℕ) : pE (dpos J 0) (fun w => ¬ Good J 0 w) = 0 := by
  unfold pE
  apply ENNReal.tsum_eq_zero.mpr
  intro as
  by_cases h : as = []
  · have : Good J 0 as := h
    simp [this]
  · have hl : as.length ≠ dpos J 0 := by
      show as.length ≠ 0
      exact fun h0 => h (List.length_eq_zero_iff.mp h0)
    rw [geom2PNatListPMF_apply_eq_zero_of_length_ne _ as hl, zero_mul]

theorem pE_not_good_succ (J N : ℕ) :
    pE (dpos J (N + 1)) (fun w => ¬ Good J (N + 1) w) ≤
      pE (dpos J N) (fun w => ¬ Good J N w) + pE (J + N) (fun u => ¬ Win J N u) := by
  have hin : ∀ w : List ℕ+, (∑' v, geom2PNatListPMF (J + N) v *
      (ind (¬ Good J N w) + ind (¬ Win J N v))) =
      ind (¬ Good J N w) + pE (J + N) (fun u => ¬ Win J N u) := by
    intro w
    simp only [mul_add]
    rw [ENNReal.tsum_add, ENNReal.tsum_mul_right, PMF.tsum_coe, one_mul]
    rfl
  have hstep : pE (dpos J (N + 1)) (fun w => ¬ Good J (N + 1) w) ≤
      ∑' w, geom2PNatListPMF (dpos J N) w * ∑' v, geom2PNatListPMF (J + N) v *
        (ind (¬ Good J N w) + ind (¬ Win J N v)) := by
    unfold pE
    rw [dpos_succ, tsum_geom2_take_drop]
    apply ENNReal.tsum_le_tsum
    intro w
    by_cases hw : w.length = dpos J N
    · apply mul_le_mul_left'
      apply ENNReal.tsum_le_tsum
      intro v
      apply mul_le_mul_left'
      have e := good_append_iff J N w v hw
      by_cases h1 : Good J N w <;> by_cases h2 : Win J N v <;> simp [h1, h2, e]
    · rw [geom2PNatListPMF_apply_eq_zero_of_length_ne _ w hw]
      simp
  refine hstep.trans (le_of_eq ?_)
  rw [tsum_congr (fun w => by rw [hin w])]
  simp only [mul_add]
  rw [ENNReal.tsum_add, ENNReal.tsum_mul_right, PMF.tsum_coe, one_mul]
  rfl

/-- **Chernoff for one block** (from the development's centred-weight tail bound). -/
theorem pE_not_win_le (J N : ℕ) (hb : 0 < J + N) :
    (pE (J + N) (fun u => ¬ Win J N u)).toReal ≤ 2 * Real.exp (-(((J + N : ℕ) : ℝ) / 800)) := by
  set b := J + N with hbdef
  have hbpos : (0 : ℝ) < (b : ℝ) := by exact_mod_cast hb
  have hlam : (0 : ℝ) < (b : ℝ) / 5 := by positivity
  have hC := geom2PNatListPMF_centeredWeight_absTail_le_min hb hlam
  have hsub : pE b (fun u => ¬ Win J N u) ≤ (geom2PNatListPMF b).toOuterMeasure
      {as | (b : ℝ) / 5 < |taoGeom2CenteredListWeight as|} := by
    rw [PMF.toOuterMeasure_apply]
    unfold pE
    apply ENNReal.tsum_le_tsum
    intro as
    by_cases hl : as.length = b
    · by_cases hw : Win J N as
      · simp [hw]
      · have hmem : as ∈ {as : List ℕ+ | (b : ℝ) / 5 < |taoGeom2CenteredListWeight as|} := by
          simp only [Set.mem_setOf_eq, taoGeom2CenteredListWeight, hl]
          have hnot : ¬ (9 * b ≤ 5 * taoTupleWeight as ∧ 5 * taoTupleWeight as ≤ 11 * b) :=
            fun h => hw ⟨hl, h⟩
          rw [lt_abs]
          by_cases h9 : 9 * b ≤ 5 * taoTupleWeight as
          · have h11 : 11 * b < 5 * taoTupleWeight as := by
              by_contra hc
              exact hnot ⟨h9, by omega⟩
            left
            have : ((11 * b : ℕ) : ℝ) < ((5 * taoTupleWeight as : ℕ) : ℝ) := by exact_mod_cast h11
            push_cast at this
            linarith
          · right
            have : ((5 * taoTupleWeight as : ℕ) : ℝ) < ((9 * b : ℕ) : ℝ) := by
              exact_mod_cast (show 5 * taoTupleWeight as < 9 * b by omega)
            push_cast at this
            linarith
        rw [Set.indicator_of_mem hmem]
        simp [hw]
    · rw [geom2PNatListPMF_apply_eq_zero_of_length_ne _ as hl, zero_mul]
      exact zero_le _
  have hfin : (geom2PNatListPMF b).toOuterMeasure
      {as | (b : ℝ) / 5 < |taoGeom2CenteredListWeight as|} ≠ ⊤ := by
    rw [PMF.toOuterMeasure_apply]
    exact ne_top_of_le_ne_top ENNReal.one_ne_top
      ((ENNReal.tsum_le_tsum (fun x => Set.indicator_le_self _ _ x)).trans_eq (PMF.tsum_coe _))
  have hmin : ((b : ℝ) / 800) ≤ min (((b : ℝ) / 5) ^ 2 / (32 * (b : ℝ))) ((b : ℝ) / 5 / 8) := by
    apply le_min
    · rw [le_div_iff₀ (by positivity)]
      nlinarith
    · linarith
  calc (pE b (fun u => ¬ Win J N u)).toReal
      ≤ ((geom2PNatListPMF b).toOuterMeasure
          {as | (b : ℝ) / 5 < |taoGeom2CenteredListWeight as|}).toReal :=
        ENNReal.toReal_mono hfin hsub
    _ ≤ 2 * Real.exp (-min (((b : ℝ) / 5) ^ 2 / (32 * (b : ℝ))) ((b : ℝ) / 5 / 8)) := hC
    _ ≤ 2 * Real.exp (-((b : ℝ) / 800)) := by
        gcongr

/-- **The union bound.** -/
theorem pE_not_good_le (J N : ℕ) :
    (pE (dpos J N) (fun w => ¬ Good J N w)).toReal ≤
      ∑ j ∈ Finset.range N, (pE (J + j) (fun u => ¬ Win J j u)).toReal := by
  induction N with
  | zero => simp [pE_not_good_zero]
  | succ N ih =>
    rw [Finset.sum_range_succ]
    calc (pE (dpos J (N + 1)) (fun w => ¬ Good J (N + 1) w)).toReal
        ≤ (pE (dpos J N) (fun w => ¬ Good J N w) + pE (J + N) (fun u => ¬ Win J N u)).toReal :=
          ENNReal.toReal_mono (ENNReal.add_ne_top.mpr ⟨pE_ne_top _ _, pE_ne_top _ _⟩)
            (pE_not_good_succ J N)
      _ = _ := ENNReal.toReal_add (pE_ne_top _ _) (pE_ne_top _ _)
      _ ≤ _ := by gcongr

/-- The block failure probabilities are summable, and for `J` large their total is at most `1/2`. -/
theorem exists_J_good : ∃ J : ℕ, 1 ≤ J ∧ ∀ N, (pE (dpos J N) (fun w => ¬ Good J N w)).toReal ≤ 1 / 2 := by
  set r : ℝ := Real.exp (-(1 / 800 : ℝ))
  have hr0 : 0 < r := Real.exp_pos _
  have hr1 : r < 1 := by
    rw [← Real.exp_zero]
    exact Real.exp_lt_exp.mpr (by norm_num)
  -- `2 r^J / (1 - r) → 0`
  have ht : Filter.Tendsto (fun J : ℕ => 2 * r ^ J / (1 - r)) Filter.atTop (nhds 0) := by
    have := (tendsto_pow_atTop_nhds_zero_of_lt_one hr0.le hr1).const_mul 2
    simpa using this.div_const (1 - r)
  obtain ⟨J0, hJ0⟩ := (ht.eventually (gt_mem_nhds (show (0 : ℝ) < 1 / 2 by norm_num))).exists_forall_of_atTop
  refine ⟨J0 + 1, by omega, fun N => ?_⟩
  have hexp : ∀ j, (pE (J0 + 1 + j) (fun u => ¬ Win (J0 + 1) j u)).toReal ≤
      2 * r ^ (J0 + 1) * r ^ j := by
    intro j
    have h := pE_not_win_le (J0 + 1) j (by omega)
    have e : Real.exp (-(((J0 + 1 + j : ℕ) : ℝ) / 800)) = r ^ (J0 + 1) * r ^ j := by
      rw [← pow_add]
      simp only [r]
      rw [← Real.exp_nat_mul]
      congr 1
      push_cast
      ring
    rw [e] at h
    linarith
  calc (pE (dpos (J0 + 1) N) (fun w => ¬ Good (J0 + 1) N w)).toReal
      ≤ ∑ j ∈ Finset.range N, (pE (J0 + 1 + j) (fun u => ¬ Win (J0 + 1) j u)).toReal :=
        pE_not_good_le _ N
    _ ≤ ∑ j ∈ Finset.range N, 2 * r ^ (J0 + 1) * r ^ j := Finset.sum_le_sum (fun j _ => hexp j)
    _ = 2 * r ^ (J0 + 1) * ∑ j ∈ Finset.range N, r ^ j := by rw [Finset.mul_sum]
    _ ≤ 2 * r ^ (J0 + 1) * (1 - r)⁻¹ := by
        gcongr
        calc ∑ j ∈ Finset.range N, r ^ j ≤ ∑' j, r ^ j :=
              Summable.sum_le_tsum _ (fun _ _ => by positivity)
                (summable_geometric_of_lt_one hr0.le hr1)
          _ = (1 - r)⁻¹ := tsum_geometric_of_lt_one hr0.le hr1
    _ = 2 * r ^ (J0 + 1) / (1 - r) := by rw [div_eq_mul_inv]
    _ ≤ 1 / 2 := (hJ0 (J0 + 1) (by omega)).le

end

end Erdos1135.ND.PositiveDensity
