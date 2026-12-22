import Mathlib
import CollatzCore.Basic

/-!
# The counting recursion for ballot words

For letter weights `wt : Bool → ℝ`, a word is *ballot* if every non-empty prefix has positive
weight. With `S n` the ballot words of length `n` and `P n` the words of length `n` of positive
total weight,

  `n * |S n| = ∑ k ∈ [1, n], |P k| * |S (n - k)|`      (`sparre_andersen`).

The proof is a bijection, with no generating functions: a ballot word with a marked position
`i < n` is cut at the first `t > i` from which the rest is ballot; the front piece, rotated by
`i`, is a word of positive weight, and the cycle lemma makes that rotation invertible.

For the weights `log 3 - log 2` and `- log 2` the conditions become `2 ^ j < 3 ^ a`, which gives
the recursion of the note (`ballot_recursion`). Nothing here bears on the Collatz conjecture.
-/

namespace Collatz.Ballot

/-- Total weight of a word. -/
def psum (wt : Bool → ℝ) (l : List Bool) : ℝ := (l.map wt).sum

/-- Every non-empty prefix has positive weight. -/
def Ballot (wt : Bool → ℝ) (l : List Bool) : Prop :=
  ∀ j, 1 ≤ j → j ≤ l.length → 0 < psum wt (l.take j)

variable {wt : Bool → ℝ}

@[simp] theorem psum_nil : psum wt [] = 0 := by simp [psum]

theorem psum_append (a b : List Bool) : psum wt (a ++ b) = psum wt a + psum wt b := by
  simp [psum]

theorem psum_take_add_drop (l : List Bool) (p : ℕ) :
    psum wt (l.take p) + psum wt (l.drop p) = psum wt l := by
  rw [← psum_append, List.take_append_drop]

theorem psum_rotate (l : List Bool) (p : ℕ) : psum wt (l.rotate p) = psum wt l := by
  unfold psum
  exact List.Perm.sum_eq ((List.rotate_perm l p).map wt)

theorem ballot_nil : Ballot wt [] := by
  intro j h1 h2
  simp at h2
  omega

theorem Ballot.psum_pos {l : List Bool} (h : Ballot wt l) (hl : 0 < l.length) :
    0 < psum wt l := by
  have := h l.length hl le_rfl
  rwa [List.take_length] at this

theorem Ballot.psum_nonneg {l : List Bool} (h : Ballot wt l) : 0 ≤ psum wt l := by
  rcases Nat.eq_zero_or_pos l.length with h0 | h0
  · have : l = [] := List.length_eq_zero_iff.mp h0
    simp [this]
  · exact (h.psum_pos h0).le

theorem Ballot.append {a b : List Bool} (ha : Ballot wt a) (hb : Ballot wt b) :
    Ballot wt (a ++ b) := by
  intro j h1 h2
  rw [List.length_append] at h2
  rcases le_or_gt j a.length with h | h
  · rw [List.take_append_of_le_length h]
    exact ha j h1 h
  · rw [List.take_append, psum_append, List.take_of_length_le h.le]
    have h3 : 0 < psum wt (b.take (j - a.length)) := hb _ (by omega) (by omega)
    linarith [ha.psum_nonneg]

theorem Ballot.of_append {a b : List Bool} (h : Ballot wt (a ++ b)) : Ballot wt a := by
  intro j h1 h2
  have := h j h1 (by rw [List.length_append]; omega)
  rwa [List.take_append_of_le_length h2] at this

theorem Ballot.take {l : List Bool} (h : Ballot wt l) (t : ℕ) : Ballot wt (l.take t) := by
  have h' : Ballot wt (l.take t ++ l.drop t) := by rwa [List.take_append_drop]
  exact h'.of_append

theorem rotate_length_add (v : List Bool) (q : ℕ) : v.rotate (v.length + q) = v.rotate q := by
  rw [← List.rotate_rotate, List.rotate_length]

/-- **Cycle lemma.** A non-empty word of positive weight has a ballot rotation: rotate to just
after the last position where the partial sum is minimal. -/
theorem exists_ballot_rotate {l : List Bool} (hl : 0 < l.length) (hpos : 0 < psum wt l) :
    ∃ p, p < l.length ∧ Ballot wt (l.rotate p) := by
  classical
  let f : ℕ → ℝ := fun q => psum wt (l.take q)
  obtain ⟨q0, hq0, hmin⟩ :=
    Finset.exists_min_image (Finset.range (l.length + 1)) f ⟨0, by simp⟩
  let M := (Finset.range (l.length + 1)).filter (fun q => f q = f q0)
  have hMne : M.Nonempty := ⟨q0, Finset.mem_filter.mpr ⟨hq0, rfl⟩⟩
  obtain ⟨p, hpM, hpmax⟩ := Finset.exists_max_image M id hMne
  have hp1 : p ≤ l.length := by
    have := (Finset.mem_filter.mp hpM).1
    rw [Finset.mem_range] at this
    omega
  have hp2 : f p = f q0 := (Finset.mem_filter.mp hpM).2
  have hfk : f l.length = psum wt l := by simp [f]
  have hf0 : f 0 = 0 := by simp [f]
  have hm0 : f p ≤ 0 := by
    rw [hp2, ← hf0]
    exact hmin 0 (by simp)
  have hpk : p < l.length := by
    rcases hp1.lt_or_eq with h | h
    · exact h
    · exfalso
      rw [h, hfk] at hm0
      linarith
  have hmin' : ∀ q, q ≤ l.length → f p ≤ f q := fun q hq => by
    rw [hp2]
    exact hmin q (by rw [Finset.mem_range]; omega)
  have hstrict : ∀ q, p < q → q ≤ l.length → f p < f q := by
    intro q hpq hqk
    rcases (hmin' q hqk).lt_or_eq with h | h
    · exact h
    · exfalso
      have hqM : q ∈ M :=
        Finset.mem_filter.mpr ⟨by rw [Finset.mem_range]; omega, by rw [← h, hp2]⟩
      have := hpmax q hqM
      simp only [id] at this
      omega
  refine ⟨p, hpk, ?_⟩
  rw [List.rotate_eq_drop_append_take hpk.le]
  intro j h1 h2
  have hlen : (l.drop p).length = l.length - p := List.length_drop
  have h2' : j ≤ l.length := by
    rw [List.length_append, List.length_drop, List.length_take] at h2
    omega
  rcases le_or_gt j (l.length - p) with h | h
  · rw [List.take_append_of_le_length (by rw [hlen]; exact h)]
    have e : f (p + j) = f p + psum wt ((l.drop p).take j) := by
      change psum wt (l.take (p + j)) = psum wt (l.take p) + psum wt ((l.drop p).take j)
      rw [← psum_append, List.take_add]
    have := hstrict (p + j) (by omega) (by omega)
    linarith
  · rw [List.take_append, psum_append, List.take_of_length_le (by rw [hlen]; omega), hlen,
      List.take_take]
    have e1 : psum wt (l.drop p) = psum wt l - f p := by
      have := psum_take_add_drop (wt := wt) l p
      change psum wt (l.drop p) = psum wt l - psum wt (l.take p)
      linarith
    have h4 : f p ≤ f (min (j - (l.length - p)) p) := hmin' _ (by omega)
    have h5 : f (min (j - (l.length - p)) p) = psum wt (l.take (min (j - (l.length - p)) p)) :=
      rfl
    rw [e1]
    linarith

/-- All binary words of a given length. -/
def words : ℕ → Finset (List Bool)
  | 0 => {[]}
  | n + 1 => (words n).image (List.cons true) ∪ (words n).image (List.cons false)

theorem mem_words {n : ℕ} {l : List Bool} : l ∈ words n ↔ l.length = n := by
  induction n generalizing l with
  | zero => simp [words]
  | succ n ih =>
    simp only [words, Finset.mem_union, Finset.mem_image]
    constructor
    · rintro (⟨a, ha, rfl⟩ | ⟨a, ha, rfl⟩) <;> simp [ih.mp ha]
    · intro h
      cases l with
      | nil => simp at h
      | cons b t =>
        have ht : t.length = n := by simpa using h
        cases b
        · right; exact ⟨t, ih.mpr ht, rfl⟩
        · left; exact ⟨t, ih.mpr ht, rfl⟩

section counting

open Classical

variable (wt)

/-- Ballot words of length `n`. -/
noncomputable def S (n : ℕ) : Finset (List Bool) := (words n).filter (Ballot wt)

/-- Words of length `n` of positive total weight. -/
noncomputable def P (n : ℕ) : Finset (List Bool) := (words n).filter (fun l => 0 < psum wt l)

/-- Ballot words `w` of length `k` with a mark `i < k` such that no rotation of `w` by an
amount strictly between `i` and `k` is ballot ("the mark is in the last piece"). -/
noncomputable def C (k : ℕ) : Finset (List Bool × ℕ) :=
  ((words k) ×ˢ Finset.range k).filter
    (fun x => Ballot wt x.1 ∧ ∀ s, x.2 < s → s < k → ¬ Ballot wt (x.1.rotate s))

variable {wt}

theorem mem_C {k : ℕ} {w : List Bool} {i : ℕ} :
    (w, i) ∈ C wt k ↔
      (w.length = k ∧ i < k) ∧ Ballot wt w ∧ ∀ s, i < s → s < k → ¬ Ballot wt (w.rotate s) := by
  simp only [C, Finset.mem_filter, Finset.mem_product, mem_words, Finset.mem_range]

theorem mem_S {n : ℕ} {l : List Bool} : l ∈ S wt n ↔ l.length = n ∧ Ballot wt l := by
  simp only [S, Finset.mem_filter, mem_words]

theorem mem_P {n : ℕ} {l : List Bool} : l ∈ P wt n ↔ l.length = n ∧ 0 < psum wt l := by
  simp only [P, Finset.mem_filter, mem_words]

/-- Rotation by the mark is a bijection from `C k` onto the words of positive weight. -/
theorem card_C {k : ℕ} (hk : 1 ≤ k) : (C wt k).card = (P wt k).card := by
  have key : ∀ (w w' : List Bool) (i i' : ℕ), w'.length = k → i < i' → i' < k →
      w.rotate i = w'.rotate i' → Ballot wt w' →
      (∀ s, i < s → s < k → ¬ Ballot wt (w.rotate s)) → False := by
    intro w w' i i' hw' hlt hi' heq hb' hc
    have e : w.rotate (i + (k - i')) = w' := by
      rw [← List.rotate_rotate, heq, List.rotate_rotate]
      have : i' + (k - i') = w'.length := by omega
      rw [this, List.rotate_length]
    exact hc (i + (k - i')) (by omega) (by omega) (by rw [e]; exact hb')
  apply Finset.card_bij (fun x _ => x.1.rotate x.2)
  · rintro ⟨w, i⟩ hx
    obtain ⟨⟨hw, hi⟩, hb, -⟩ := mem_C.mp hx
    refine mem_P.mpr ⟨by simp [hw], ?_⟩
    rw [psum_rotate]
    exact hb.psum_pos (by omega)
  · rintro ⟨w, i⟩ hx ⟨w', i'⟩ hx' heq
    obtain ⟨⟨hw, hi⟩, hb, hc⟩ := mem_C.mp hx
    obtain ⟨⟨hw', hi'⟩, hb', hc'⟩ := mem_C.mp hx'
    simp only at heq
    have hii : i = i' := by
      rcases lt_trichotomy i i' with h | h | h
      · exact (key w w' i i' hw' h hi' heq hb' hc).elim
      · exact h
      · exact (key w' w i' i hw h hi heq.symm hb hc').elim
    subst hii
    have : w = w' := List.rotate_injective i heq
    rw [this]
  · intro v hv
    obtain ⟨hvl, hvp⟩ := mem_P.mp hv
    obtain ⟨p0, hp0, hb0⟩ := exists_ballot_rotate (wt := wt) (l := v) (by omega) hvp
    have hex : ∃ p, 1 ≤ p ∧ p ≤ k ∧ Ballot wt (v.rotate p) := by
      rcases Nat.eq_zero_or_pos p0 with h | h
      · refine ⟨k, hk, le_rfl, ?_⟩
        rw [← hvl, List.rotate_length]
        subst h
        simpa using hb0
      · exact ⟨p0, h, by omega, hb0⟩
    obtain ⟨p, ⟨hp1, hpk, hpb⟩, hpmin⟩ :
        ∃ p, (1 ≤ p ∧ p ≤ k ∧ Ballot wt (v.rotate p)) ∧
          ∀ m < p, ¬ (1 ≤ m ∧ m ≤ k ∧ Ballot wt (v.rotate m)) :=
      ⟨Nat.find hex, Nat.find_spec hex, fun m hm => Nat.find_min hex hm⟩
    refine ⟨(v.rotate p, k - p), ?_, ?_⟩
    · refine mem_C.mpr ⟨⟨by simp [hvl], by omega⟩, hpb, ?_⟩
      intro s hs1 hs2 hbs
      rw [List.rotate_rotate] at hbs
      have e : p + s = v.length + (p + s - k) := by omega
      rw [e, rotate_length_add] at hbs
      exact hpmin (p + s - k) (by omega) ⟨by omega, by omega, hbs⟩
    · change (v.rotate p).rotate (k - p) = v
      rw [List.rotate_rotate]
      have : p + (k - p) = v.length := by omega
      rw [this, List.rotate_length]

/-- Two cuts of the same word with the same mark have the same length. -/
theorem no_shorter {k k2 i : ℕ} {w u' w2 u2 : List Bool} (hw : w.length = k)
    (hw2 : w2.length = k2) (happ : w ++ u' = w2 ++ u2) (hik : i < k) (hkk : k < k2)
    (hbu : Ballot wt u') (hb2 : Ballot wt w2)
    (hc2 : ∀ s, i < s → s < k2 → ¬ Ballot wt (w2.rotate s)) : False := by
  have e1 : w2.drop k ++ u2 = u' := by
    have := congrArg (List.drop k) happ
    rw [List.drop_append_of_le_length (by omega), List.drop_append_of_le_length (by omega),
      List.drop_of_length_le (by omega)] at this
    simpa using this.symm
  have hbr : Ballot wt (w2.drop k) := by
    have h : Ballot wt (w2.drop k ++ u2) := by rw [e1]; exact hbu
    exact h.of_append
  apply hc2 k hik hkk
  rw [List.rotate_eq_drop_append_take (by omega)]
  exact hbr.append (hb2.take k)

/-- Cutting a marked ballot word at the first later point from which the rest is ballot. -/
theorem card_mark (n : ℕ) :
    n * (S wt n).card = ∑ k ∈ Finset.Icc 1 n, (C wt k).card * (S wt (n - k)).card := by
  have h1 : n * (S wt n).card = ((S wt n) ×ˢ Finset.range n).card := by
    rw [Finset.card_product, Finset.card_range, mul_comm]
  have h2 : ∑ k ∈ Finset.Icc 1 n, (C wt k).card * (S wt (n - k)).card
      = ((Finset.Icc 1 n).sigma (fun k => (C wt k) ×ˢ (S wt (n - k)))).card := by
    rw [Finset.card_sigma]
    apply Finset.sum_congr rfl
    intro k _
    rw [Finset.card_product]
  rw [h1, h2]
  symm
  apply Finset.card_bij (fun x _ => (x.2.1.1 ++ x.2.2, x.2.1.2))
  · rintro ⟨k, ⟨w, i⟩, u'⟩ hx
    rw [Finset.mem_sigma, Finset.mem_Icc, Finset.mem_product] at hx
    obtain ⟨⟨hk1, hkn⟩, hC, hS⟩ := hx
    dsimp only at hk1 hkn hC hS
    obtain ⟨⟨hw, hi⟩, hb, -⟩ := mem_C.mp hC
    obtain ⟨hu, hbu⟩ := mem_S.mp hS
    rw [Finset.mem_product, Finset.mem_range]
    refine ⟨mem_S.mpr ⟨?_, hb.append hbu⟩, ?_⟩
    · change (w ++ u').length = n
      rw [List.length_append]
      omega
    · change i < n
      omega
  · rintro ⟨k, ⟨w, i⟩, u'⟩ hx ⟨k2, ⟨w2, i2⟩, u2⟩ hx2 heq
    rw [Finset.mem_sigma, Finset.mem_Icc, Finset.mem_product] at hx hx2
    obtain ⟨⟨hk1, hkn⟩, hC, hS⟩ := hx
    dsimp only at hk1 hkn hC hS
    obtain ⟨⟨hw, hi⟩, hb, hc⟩ := mem_C.mp hC
    obtain ⟨hu, hbu⟩ := mem_S.mp hS
    obtain ⟨⟨hk1', hkn'⟩, hC2, hS2⟩ := hx2
    dsimp only at hk1' hkn' hC2 hS2
    obtain ⟨⟨hw2, hi2⟩, hb2, hc2⟩ := mem_C.mp hC2
    obtain ⟨hu2, hbu2⟩ := mem_S.mp hS2
    simp only [Prod.mk.injEq] at heq
    obtain ⟨happ, hii⟩ := heq
    subst hii
    have hkk : k = k2 := by
      rcases lt_trichotomy k k2 with h | h | h
      · exact (no_shorter hw hw2 happ hi h hbu hb2 hc2).elim
      · exact h
      · exact (no_shorter hw2 hw happ.symm hi2 h hbu2 hb hc).elim
    subst hkk
    obtain ⟨e1, e2⟩ := List.append_inj happ (by rw [hw, hw2])
    subst e1
    subst e2
    rfl
  · rintro ⟨u, i⟩ hx
    rw [Finset.mem_product, Finset.mem_range] at hx
    obtain ⟨hS, hi⟩ := hx
    dsimp only at hS hi
    obtain ⟨hu, hb⟩ := mem_S.mp hS
    have hnil : Ballot wt (u.drop n) := by
      rw [List.drop_of_length_le (by omega)]
      exact ballot_nil
    have hex : ∃ t, i < t ∧ Ballot wt (u.drop t) := ⟨n, hi, hnil⟩
    obtain ⟨t, ⟨hit, hbt⟩, htmin⟩ :
        ∃ t, (i < t ∧ Ballot wt (u.drop t)) ∧ ∀ m < t, ¬ (i < m ∧ Ballot wt (u.drop m)) :=
      ⟨Nat.find hex, Nat.find_spec hex, fun m hm => Nat.find_min hex hm⟩
    have htn : t ≤ n := by
      by_contra h
      exact htmin n (by omega) ⟨hi, hnil⟩
    have hlt : (u.take t).length = t := by
      rw [List.length_take]
      omega
    refine ⟨⟨t, (u.take t, i), u.drop t⟩, ?_, ?_⟩
    · rw [Finset.mem_sigma, Finset.mem_Icc, Finset.mem_product]
      dsimp only
      refine ⟨⟨by omega, htn⟩, mem_C.mpr ⟨⟨hlt, hit⟩, hb.take t, ?_⟩,
        mem_S.mpr ⟨by rw [List.length_drop]; omega, hbt⟩⟩
      intro s hs1 hs2 hbs
      rw [List.rotate_eq_drop_append_take (by omega)] at hbs
      have h3 : Ballot wt ((u.take t).drop s) := hbs.of_append
      have e : u.drop s = (u.take t).drop s ++ u.drop t := by
        conv_lhs => rw [← List.take_append_drop t u]
        rw [List.drop_append_of_le_length (by omega)]
      exact htmin s hs2 ⟨hs1, by rw [e]; exact h3.append hbt⟩
    · change (u.take t ++ u.drop t, i) = (u, i)
      rw [List.take_append_drop]

/-- **Sparre Andersen's identity, counting form.** -/
theorem sparre_andersen (n : ℕ) :
    n * (S wt n).card = ∑ k ∈ Finset.Icc 1 n, (P wt k).card * (S wt (n - k)).card := by
  rw [card_mark]
  apply Finset.sum_congr rfl
  intro k hk
  rw [card_C (Finset.mem_Icc.mp hk).1]

end counting

/-! ## The Collatz weights -/

/-- Weight `log 3 - log 2` for an odd step and `- log 2` for an even step. -/
noncomputable def cw : Bool → ℝ := fun b => if b then Real.log 3 - Real.log 2 else -Real.log 2

theorem psum_cw (l : List Bool) :
    psum cw l = (l.count true : ℝ) * Real.log 3 - (l.length : ℝ) * Real.log 2 := by
  induction l with
  | nil => simp [psum]
  | cons b t ih =>
    have h : psum cw (b :: t) = cw b + psum cw t := by simp [psum]
    rw [h, ih]
    cases b <;> simp [cw] <;> ring

theorem psum_cw_pos_iff (l : List Bool) :
    0 < psum cw l ↔ 2 ^ l.length < 3 ^ (l.count true) := by
  rw [psum_cw, sub_pos, ← Real.log_pow, ← Real.log_pow,
    Real.log_lt_log_iff (by positivity) (by positivity)]
  norm_cast

/-- The ballot condition of the note: `2 ^ j < 3 ^ a_j` for `1 ≤ j ≤ K`, where `a_j` is the
number of odd letters among the first `j`. -/
def IsBallotWord (l : List Bool) : Prop :=
  ∀ j, 1 ≤ j → j ≤ l.length → 2 ^ j < 3 ^ ((l.take j).count true)

theorem ballot_cw_iff (l : List Bool) : Ballot cw l ↔ IsBallotWord l := by
  constructor
  · intro h j h1 h2
    have := (psum_cw_pos_iff _).mp (h j h1 h2)
    rwa [List.length_take, min_eq_left h2] at this
  · intro h j h1 h2
    rw [psum_cw_pos_iff, List.length_take, min_eq_left h2]
    exact h j h1 h2

open Classical in
/-- `|S_K|`: the number of ballot words of length `K`. -/
noncomputable def ballotCount (K : ℕ) : ℕ := ((words K).filter IsBallotWord).card

/-- `N_k`: the number of words of length `k` with `2 ^ k < 3 ^ a`. -/
def posCount (k : ℕ) : ℕ := ((words k).filter (fun l => 2 ^ l.length < 3 ^ (l.count true))).card

theorem card_S_cw (K : ℕ) : (S cw K).card = ballotCount K := by
  classical
  unfold ballotCount
  congr 1
  ext l
  simp only [mem_S, Finset.mem_filter, mem_words, ballot_cw_iff]

theorem card_P_cw (k : ℕ) : (P cw k).card = posCount k := by
  classical
  unfold posCount
  congr 1
  ext l
  simp only [mem_P, Finset.mem_filter, mem_words, psum_cw_pos_iff]

/-- **The recursion of the note:** `K |S_K| = ∑_{k=1}^{K} N_k |S_{K-k}|`. -/
theorem ballot_recursion (K : ℕ) :
    K * ballotCount K = ∑ k ∈ Finset.Icc 1 K, posCount k * ballotCount (K - k) := by
  have h := sparre_andersen (wt := cw) K
  rw [card_S_cw] at h
  rw [h]
  apply Finset.sum_congr rfl
  intro k _
  rw [card_P_cw, card_S_cw]

/-! ## `N_k` as a binomial sum -/

theorem card_words_count (k a : ℕ) :
    ((words k).filter (fun l => l.count true = a)).card = k.choose a := by
  induction k generalizing a with
  | zero => cases a <;> simp [words, Finset.filter_singleton]
  | succ k ih =>
    have ht : ((words k).image (List.cons true)).filter (fun l => l.count true = a)
        = ((words k).filter (fun l => l.count true + 1 = a)).image (List.cons true) := by
      ext l
      simp only [Finset.mem_filter, Finset.mem_image]
      constructor
      · rintro ⟨⟨t, ht, rfl⟩, h⟩
        exact ⟨t, ⟨ht, by simpa using h⟩, rfl⟩
      · rintro ⟨t, ⟨ht, h⟩, rfl⟩
        exact ⟨⟨t, ht, rfl⟩, by simpa using h⟩
    have hf : ((words k).image (List.cons false)).filter (fun l => l.count true = a)
        = ((words k).filter (fun l => l.count true = a)).image (List.cons false) := by
      ext l
      simp only [Finset.mem_filter, Finset.mem_image]
      constructor
      · rintro ⟨⟨t, ht, rfl⟩, h⟩
        exact ⟨t, ⟨ht, by simpa using h⟩, rfl⟩
      · rintro ⟨t, ⟨ht, h⟩, rfl⟩
        exact ⟨⟨t, ht, rfl⟩, by simpa using h⟩
    have hd : Disjoint (((words k).image (List.cons true)).filter (fun l => l.count true = a))
        (((words k).image (List.cons false)).filter (fun l => l.count true = a)) := by
      rw [Finset.disjoint_left]
      intro l h1 h2
      simp only [Finset.mem_filter, Finset.mem_image] at h1 h2
      obtain ⟨⟨t, -, rfl⟩, -⟩ := h1
      obtain ⟨⟨t', -, h⟩, -⟩ := h2
      simp at h
    rw [words, Finset.filter_union, Finset.card_union_of_disjoint hd, ht, hf,
      Finset.card_image_of_injective _ List.cons_injective,
      Finset.card_image_of_injective _ List.cons_injective, ih]
    cases a with
    | zero => simp
    | succ a =>
      have e : ((words k).filter (fun l => l.count true + 1 = a + 1))
          = (words k).filter (fun l => l.count true = a) := by
        apply Finset.filter_congr
        intro l _
        omega
      rw [e, ih, Nat.choose_succ_succ]

/-- `N_k = ∑_{a : 3^a > 2^k} C(k, a)`. -/
theorem posCount_eq (k : ℕ) :
    posCount k = ∑ a ∈ Finset.range (k + 1), if 2 ^ k < 3 ^ a then k.choose a else 0 := by
  unfold posCount
  rw [Finset.card_eq_sum_card_fiberwise (f := fun l => l.count true)
    (t := Finset.range (k + 1))]
  · apply Finset.sum_congr rfl
    intro a _
    rw [Finset.filter_filter]
    split_ifs with h
    · rw [← card_words_count k a]
      congr 1
      apply Finset.filter_congr
      intro l hl
      rw [mem_words] at hl
      constructor
      · rintro ⟨-, h2⟩
        exact h2
      · intro h2
        exact ⟨by rw [hl, h2]; exact h, h2⟩
    · rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
      intro l hl
      rw [mem_words] at hl
      rintro ⟨h1, h2⟩
      rw [hl, h2] at h1
      exact h h1
  · intro l hl
    have hl' := Finset.mem_filter.mp hl
    have := List.count_le_length (a := true) (l := l)
    have hlen := mem_words.mp hl'.1
    simp only [Finset.coe_range, Set.mem_Iio]
    omega

/-! ## The integers behind the words -/

/-- The parity word of `n` of length `K`. -/
def pw (K n : ℕ) : List Bool := List.ofFn (parityVec K n)

theorem length_pw (K n : ℕ) : (pw K n).length = K := by simp [pw]

theorem count_take_pw (K n : ℕ) :
    ∀ j, j ≤ K → ((pw K n).take j).count true = oddCount n j := by
  intro j
  induction j with
  | zero => intro _; simp [oddCount]
  | succ j ih =>
    intro hj
    have hlt : j < (pw K n).length := by rw [length_pw]; omega
    rw [List.take_succ_eq_append_getElem hlt, List.count_append, ih (by omega)]
    have hget : (pw K n)[j] = decide ((T^[j] n) % 2 = 1) := by simp [pw, parityVec]
    rw [hget]
    rcases Nat.mod_two_eq_zero_or_one (T^[j] n) with h | h <;> simp [oddCount, h]

theorem isBallotWord_pw (K n : ℕ) :
    IsBallotWord (pw K n) ↔ ∀ j, 1 ≤ j → j ≤ K → 2 ^ j < 3 ^ (oddCount n j) := by
  constructor
  · intro h j h1 h2
    have := h j h1 (by rw [length_pw]; exact h2)
    rwa [count_take_pw K n j h2] at this
  · intro h j h1 h2
    rw [length_pw] at h2
    rw [count_take_pw K n j h2]
    exact h j h1 h2

section integers

open Classical

/-- The integers below `2 ^ K` whose first `K` steps satisfy the ballot condition. -/
noncomputable def ballotIntegers (K : ℕ) : Finset ℕ :=
  (Finset.range (2 ^ K)).filter (fun n => ∀ j, 1 ≤ j → j ≤ K → 2 ^ j < 3 ^ (oddCount n j))

/-- Terras's bijection carries the ballot integers below `2 ^ K` onto the ballot words. -/
theorem card_ballotIntegers (K : ℕ) : (ballotIntegers K).card = ballotCount K := by
  unfold ballotCount ballotIntegers
  apply Finset.card_bij (fun n _ => pw K n)
  · intro n hn
    rw [Finset.mem_filter, Finset.mem_range] at hn
    rw [Finset.mem_filter, mem_words]
    exact ⟨length_pw K n, (isBallotWord_pw K n).mpr hn.2⟩
  · intro n hn n' hn' heq
    rw [Finset.mem_filter, Finset.mem_range] at hn hn'
    have h1 : parityVec K n = parityVec K n' := List.ofFn_injective heq
    have h2 := (parityVec_bijective K).injective (a₁ := ⟨n, hn.1⟩) (a₂ := ⟨n', hn'.1⟩) h1
    exact congrArg Fin.val h2
  · intro l hl
    rw [Finset.mem_filter, mem_words] at hl
    obtain ⟨hlen, hb⟩ := hl
    subst hlen
    obtain ⟨n, hn⟩ := (parityVec_bijective l.length).surjective l.get
    have e : pw l.length n.val = l := by
      unfold pw
      dsimp only at hn
      rw [hn]
      exact List.ofFn_get l
    refine ⟨n.val, ?_, e⟩
    rw [Finset.mem_filter, Finset.mem_range]
    exact ⟨n.isLt, (isBallotWord_pw _ _).mp (by rw [e]; exact hb)⟩

/-- **The recursion for the map `T` itself.** With `B K` the number of `n < 2 ^ K` whose
coefficient `3 ^ a_j / 2 ^ j` exceeds `1` for every `1 ≤ j ≤ K`,
`K * B K = ∑_{k=1}^{K} (∑_{a : 3^a > 2^k} C(k, a)) * B (K - k)`. -/
theorem ballotIntegers_recursion (K : ℕ) :
    K * (ballotIntegers K).card = ∑ k ∈ Finset.Icc 1 K,
      (∑ a ∈ Finset.range (k + 1), if 2 ^ k < 3 ^ a then k.choose a else 0)
        * (ballotIntegers (K - k)).card := by
  rw [card_ballotIntegers, ballot_recursion]
  apply Finset.sum_congr rfl
  intro k _
  rw [card_ballotIntegers, posCount_eq]

end integers

/-! ## Small values, as a check that the definitions are not vacuous -/

theorem isBallotWord_nil : IsBallotWord [] := by
  intro j h1 h2
  simp at h2
  omega

theorem ballotCount_zero : ballotCount 0 = 1 := by
  classical
  unfold ballotCount
  have h : (words 0).filter IsBallotWord = {[]} := by
    apply Finset.filter_true_of_mem
    intro l hl
    rw [mem_words] at hl
    rw [List.length_eq_zero_iff.mp hl]
    exact isBallotWord_nil
  rw [h, Finset.card_singleton]

theorem ballotCount_small : ballotCount 1 = 1 ∧ ballotCount 2 = 1 ∧ ballotCount 3 = 2 := by
  have p1 : posCount 1 = 1 := by rw [posCount_eq]; decide
  have p2 : posCount 2 = 1 := by rw [posCount_eq]; decide
  have p3 : posCount 3 = 4 := by rw [posCount_eq]; decide
  have h1 := ballot_recursion 1
  rw [show Finset.Icc 1 1 = {1} from by decide, Finset.sum_singleton, p1] at h1
  simp only [Nat.sub_self, ballotCount_zero] at h1
  have b1 : ballotCount 1 = 1 := by omega
  have h2 := ballot_recursion 2
  rw [show Finset.Icc 1 2 = {1, 2} from by decide, Finset.sum_pair (by decide), p1, p2] at h2
  simp only [Nat.sub_self, ballotCount_zero, show 2 - 1 = 1 from rfl, b1] at h2
  have b2 : ballotCount 2 = 1 := by omega
  have h3 := ballot_recursion 3
  rw [show Finset.Icc 1 3 = {1, 2, 3} from by decide, Finset.sum_insert (by decide),
    Finset.sum_pair (by decide), p1, p2, p3] at h3
  simp only [Nat.sub_self, ballotCount_zero, show 3 - 1 = 2 from rfl, show 3 - 2 = 1 from rfl,
    b1, b2] at h3
  exact ⟨b1, b2, by omega⟩

end Collatz.Ballot
