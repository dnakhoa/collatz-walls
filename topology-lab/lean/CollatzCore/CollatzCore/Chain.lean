import Mathlib

/-!
# The induction behind "the exits numbered in `R` are all bad"

A finite weighted sample space `Ω` carries, at each step `ν < N`, an event
"exit at `ν`" and a sub-event "bad exit at `ν`".  If, for every `r`, every step
`ν` and every set `R` of earlier exit numbers,

  weight(`ν` is the `r`-th exit, it is bad, exits in `R` bad)
    ≤ q · weight(`ν` is the `r`-th exit, exits in `R` bad),

then the weight of "the exits numbered in `R` are all bad" is at most `q ^ |R|`.

This is the summation and induction bookkeeping of the Claim in Step 3 of the
proof of Theorem B.  The hypothesis `hyp` is taken as given here: deriving it
from the prefix lemma, and the measurability it needs, are not formalised.
-/

namespace Collatz.Chain

open Finset

open Classical

variable {Ω : Type*} [Fintype Ω]

/-- Number of exits strictly before step `ν`. -/
noncomputable def exitsBefore (exit : Ω → ℕ → Prop) (ω : Ω) (ν : ℕ) : ℕ :=
  ((range ν).filter (fun i => exit ω i)).card

/-- Step `ν` is the `r`-th exit of `ω` (numbered from 1). -/
def IsRth (exit : Ω → ℕ → Prop) (ω : Ω) (r ν : ℕ) : Prop :=
  exit ω ν ∧ exitsBefore exit ω ν + 1 = r

/-- The exits numbered in `R` all occur before step `N` and are bad. -/
def AllBad (exit bad : Ω → ℕ → Prop) (N : ℕ) (ω : Ω) (R : Finset ℕ) : Prop :=
  ∀ r ∈ R, ∃ ν, ν < N ∧ IsRth exit ω r ν ∧ bad ω ν

/-- Weight of an event. -/
noncomputable def P (w : Ω → ℝ) (S : Ω → Prop) : ℝ :=
  ∑ ω, if S ω then w ω else 0

omit [Fintype Ω] in
lemma exitsBefore_lt {exit : Ω → ℕ → Prop} {ω : Ω} {ν ν' : ℕ} (h : exit ω ν) (hlt : ν < ν') :
    exitsBefore exit ω ν + 1 ≤ exitsBefore exit ω ν' := by
  unfold exitsBefore
  have hsub : insert ν ((range ν).filter (fun i => exit ω i)) ⊆
      (range ν').filter (fun i => exit ω i) := by
    intro x hx
    rcases mem_insert.mp hx with hx | hx
    · subst hx
      exact mem_filter.mpr ⟨mem_range.mpr hlt, h⟩
    · have hx' := mem_filter.mp hx
      exact mem_filter.mpr ⟨mem_range.mpr (lt_trans (mem_range.mp hx'.1) hlt), hx'.2⟩
  have hnot : ν ∉ (range ν).filter (fun i => exit ω i) := by
    intro hx
    exact absurd (mem_range.mp (mem_filter.mp hx).1) (lt_irrefl _)
  calc ((range ν).filter (fun i => exit ω i)).card + 1
      = (insert ν ((range ν).filter (fun i => exit ω i))).card := (card_insert_of_notMem hnot).symm
    _ ≤ ((range ν').filter (fun i => exit ω i)).card := card_le_card hsub

omit [Fintype Ω] in
/-- The `r`-th exit happens at one step only. -/
lemma IsRth.unique {exit : Ω → ℕ → Prop} {ω : Ω} {r ν ν' : ℕ}
    (h : IsRth exit ω r ν) (h' : IsRth exit ω r ν') : ν = ν' := by
  rcases lt_trichotomy ν ν' with hlt | heq | hgt
  · have h1 := exitsBefore_lt h.1 hlt
    have h2 := h.2
    have h3 := h'.2
    omega
  · exact heq
  · have h1 := exitsBefore_lt h'.1 hgt
    have h2 := h.2
    have h3 := h'.2
    omega

/-- **The chain induction.** -/
theorem allBad_le {w : Ω → ℝ} (hw : ∀ ω, 0 ≤ w ω) (hw1 : ∑ ω, w ω ≤ 1)
    {exit bad : Ω → ℕ → Prop} {N : ℕ} {q : ℝ} (hq : 0 ≤ q)
    (hyp : ∀ (r ν : ℕ) (R : Finset ℕ), (∀ x ∈ R, x < r) → ν < N →
      P w (fun ω => IsRth exit ω r ν ∧ bad ω ν ∧ AllBad exit bad N ω R)
        ≤ q * P w (fun ω => IsRth exit ω r ν ∧ AllBad exit bad N ω R))
    (R : Finset ℕ) : P w (fun ω => AllBad exit bad N ω R) ≤ q ^ R.card := by
  refine Finset.induction_on_max R ?_ ?_
  · -- no exit is constrained
    simp only [card_empty, pow_zero]
    refine le_trans ?_ hw1
    simp only [P]
    apply sum_le_sum
    intro ω _
    split_ifs
    exacts [le_rfl, hw ω]
  · intro r R hlt ih
    have hr : r ∉ R := fun h => lt_irrefl _ (hlt r h)
    rw [card_insert_of_notMem hr, pow_succ]
    -- the event is covered by "the r-th exit is at ν and is bad", ν < N
    have h1 : P w (fun ω => AllBad exit bad N ω (insert r R)) ≤
        ∑ ν ∈ range N, P w (fun ω => IsRth exit ω r ν ∧ bad ω ν ∧ AllBad exit bad N ω R) := by
      simp only [P]
      rw [sum_comm]
      apply sum_le_sum
      intro ω _
      by_cases hA : AllBad exit bad N ω (insert r R)
      · rw [if_pos hA]
        obtain ⟨ν, hν, hrth, hbad⟩ := hA r (mem_insert_self r R)
        have hAR : AllBad exit bad N ω R := fun x hx => hA x (mem_insert_of_mem hx)
        refine le_trans (le_of_eq ?_) (single_le_sum (fun i _ => ?_) (mem_range.mpr hν))
        · rw [if_pos ⟨hrth, hbad, hAR⟩]
        · split_ifs
          exacts [hw ω, le_rfl]
      · rw [if_neg hA]
        apply sum_nonneg
        intro i _
        split_ifs
        exacts [hw ω, le_rfl]
    -- the events "the r-th exit is at ν", ν < N, are disjoint
    have h3 : ∑ ν ∈ range N, P w (fun ω => IsRth exit ω r ν ∧ AllBad exit bad N ω R) ≤
        P w (fun ω => AllBad exit bad N ω R) := by
      simp only [P]
      rw [sum_comm]
      apply sum_le_sum
      intro ω _
      by_cases hA : AllBad exit bad N ω R
      · rw [if_pos hA]
        by_cases hex : ∃ ν₀ ∈ range N, IsRth exit ω r ν₀
        · obtain ⟨ν₀, hν₀, h0⟩ := hex
          rw [sum_eq_single ν₀]
          · rw [if_pos ⟨h0, hA⟩]
          · intro b _ hb
            rw [if_neg]
            intro hh
            exact hb (hh.1.unique h0)
          · intro h
            exact absurd hν₀ h
        · refine le_trans (le_of_eq (sum_eq_zero ?_)) (hw ω)
          intro ν hν
          rw [if_neg]
          intro hh
          exact hex ⟨ν, hν, hh.1⟩
      · rw [if_neg hA]
        apply le_of_eq
        apply sum_eq_zero
        intro ν _
        rw [if_neg]
        intro hh
        exact hA hh.2
    calc P w (fun ω => AllBad exit bad N ω (insert r R))
        ≤ ∑ ν ∈ range N, P w (fun ω => IsRth exit ω r ν ∧ bad ω ν ∧ AllBad exit bad N ω R) := h1
      _ ≤ ∑ ν ∈ range N, q * P w (fun ω => IsRth exit ω r ν ∧ AllBad exit bad N ω R) :=
          sum_le_sum (fun ν hν => hyp r ν R hlt (mem_range.mp hν))
      _ = q * ∑ ν ∈ range N, P w (fun ω => IsRth exit ω r ν ∧ AllBad exit bad N ω R) :=
          (mul_sum _ _ _).symm
      _ ≤ q * P w (fun ω => AllBad exit bad N ω R) := mul_le_mul_of_nonneg_left h3 hq
      _ ≤ q * q ^ R.card := mul_le_mul_of_nonneg_left ih hq
      _ = q ^ R.card * q := mul_comm _ _

end Collatz.Chain
