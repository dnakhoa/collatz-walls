import Mathlib

/-!
The two abstract steps of Proposition 32.A of the ledger (a feasible Krasikov-Lagarias exponent bounds
Tao's constant for the Syracuse law).

* `le_iterate_of_le`: a sub-fixed point of a monotone map stays below all its iterates.  Applied to the
  resummed row operator of the linear program this gives `c ≤ G^[D] c ≤ max c * Z_D`.
* `sum_rpow_interp`: for non-negative weights, `∑ w^(t + (1-t) s) ≤ (∑ w)^t * (∑ w^s)^(1-t)`.
  With `γ = t + (1-t) s` this turns a lower bound for the `γ`-sum and an upper bound for the `s`-sum
  into a lower bound for the plain sum (`plain_sum_lower`).

Nothing here is specific to the 3x+1 tree: which sums these are, and the bound for the `s`-sum, are on
paper in the ledger.
-/

namespace Collatz.Interp

open Finset

theorem le_iterate_of_le {α : Type*} [Preorder α] {G : α → α} (hG : Monotone G) {c : α}
    (h : c ≤ G c) (D : ℕ) : c ≤ G^[D] c := by
  induction D with
  | zero => exact le_rfl
  | succ D ih =>
    rw [Function.iterate_succ_apply']
    exact h.trans (hG ih)

theorem sum_rpow_interp {ι : Type*} (S : Finset ι) (w : ι → ℝ) (hw : ∀ i ∈ S, 0 ≤ w i)
    {t s : ℝ} (ht0 : 0 < t) (ht1 : t < 1) (hs : 0 ≤ s) :
    ∑ i ∈ S, w i ^ (t + (1 - t) * s) ≤ (∑ i ∈ S, w i) ^ t * (∑ i ∈ S, w i ^ s) ^ (1 - t) := by
  have h1t : 0 < 1 - t := by linarith
  have h := Real.inner_le_Lp_mul_Lq_of_nonneg S (f := fun i => w i ^ t)
    (g := fun i => w i ^ ((1 - t) * s)) (Real.HolderConjugate.inv_one_sub_inv ht0 ht1)
    (fun i hi => Real.rpow_nonneg (hw i hi) _) (fun i hi => Real.rpow_nonneg (hw i hi) _)
  have e1 : ∑ i ∈ S, w i ^ t * w i ^ ((1 - t) * s) = ∑ i ∈ S, w i ^ (t + (1 - t) * s) :=
    sum_congr rfl fun i hi =>
      (Real.rpow_add_of_nonneg (hw i hi) ht0.le (mul_nonneg h1t.le hs)).symm
  have e2 : ∑ i ∈ S, (w i ^ t) ^ t⁻¹ = ∑ i ∈ S, w i :=
    sum_congr rfl fun i hi => by
      rw [← Real.rpow_mul (hw i hi), mul_inv_cancel₀ ht0.ne', Real.rpow_one]
  have e3 : ∑ i ∈ S, (w i ^ ((1 - t) * s)) ^ (1 - t)⁻¹ = ∑ i ∈ S, w i ^ s :=
    sum_congr rfl fun i hi => by
      rw [← Real.rpow_mul (hw i hi)]
      congr 1
      field_simp
  rw [e1, e2, e3, one_div, inv_inv, one_div, inv_inv] at h
  exact h

/-- If the `γ`-sum is at least `κ` and the `s`-sum is at most `B`, then `κ ≤ (∑ w)^t * B^(1-t)`. -/
theorem plain_sum_lower {ι : Type*} (S : Finset ι) (w : ι → ℝ) (hw : ∀ i ∈ S, 0 ≤ w i)
    {t s κ B : ℝ} (ht0 : 0 < t) (ht1 : t < 1) (hs : 0 ≤ s)
    (hκ : κ ≤ ∑ i ∈ S, w i ^ (t + (1 - t) * s)) (hB : ∑ i ∈ S, w i ^ s ≤ B) :
    κ ≤ (∑ i ∈ S, w i) ^ t * B ^ (1 - t) := by
  have h1t : 0 ≤ 1 - t := by linarith
  have hsum : 0 ≤ ∑ i ∈ S, w i := sum_nonneg hw
  have hs' : 0 ≤ ∑ i ∈ S, w i ^ s := sum_nonneg fun i hi => Real.rpow_nonneg (hw i hi) _
  calc κ ≤ ∑ i ∈ S, w i ^ (t + (1 - t) * s) := hκ
    _ ≤ (∑ i ∈ S, w i) ^ t * (∑ i ∈ S, w i ^ s) ^ (1 - t) := sum_rpow_interp S w hw ht0 ht1 hs
    _ ≤ (∑ i ∈ S, w i) ^ t * B ^ (1 - t) :=
        mul_le_mul_of_nonneg_left (Real.rpow_le_rpow hs' hB h1t) (Real.rpow_nonneg hsum _)

/-- Soundness of the chain step of the `rho_k` certificate (ledger Section 32, item 9).
On a finite set with any self-map `σ`, if `g = s + g ∘ σ / 4` and `h ≤ s + h ∘ σ / 4` then `h ≤ g`:
at a point where `g - h` is smallest, `g - h ≥ (g - h) / 4`. No tree structure is needed, so the
statement covers the single cycle of `m ↦ 4 m`. -/
theorem chain_sub_le {ι : Type*} [Finite ι] [Nonempty ι] (σ : ι → ι) (s g h : ι → ℝ)
    (hg : ∀ j, g j = s j + g (σ j) / 4) (hh : ∀ j, h j ≤ s j + h (σ j) / 4) :
    ∀ j, h j ≤ g j := by
  obtain ⟨j0, hj0⟩ := Finite.exists_min (fun j => g j - h j)
  have h1 := hj0 (σ j0)
  have h2 := hg j0
  have h3 := hh j0
  have h0 : 0 ≤ g j0 - h j0 := by linarith
  intro j
  have := hj0 j
  linarith

/-- The integer certificate: `4 H ≤ S4 + H ∘ σ` and `p C ≤ 2^20 H` give `(p / 2^20) C ≤ g` for the
solution `g` of `g = S4 / 4 + g ∘ σ / 4`. These are the two families of inequalities the programs
`syracuse_rho.c` and `syracuse_rho16.c` check. -/
theorem cert_sound {ι : Type*} [Finite ι] [Nonempty ι] (σ : ι → ι) (S4 H C : ι → ℤ) (g : ι → ℝ) (p : ℤ)
    (hg : ∀ j, g j = (S4 j : ℝ) / 4 + g (σ j) / 4)
    (h1 : ∀ j, 4 * H j ≤ S4 j + H (σ j))
    (h2 : ∀ j, p * C j ≤ 2 ^ 20 * H j) :
    ∀ j, (p : ℝ) / 2 ^ 20 * (C j : ℝ) ≤ g j := by
  have hH : ∀ j, (H j : ℝ) ≤ g j := by
    apply chain_sub_le σ (fun j => (S4 j : ℝ) / 4) g (fun j => (H j : ℝ)) hg
    intro j
    have := h1 j
    have h' : (4 : ℝ) * (H j : ℝ) ≤ (S4 j : ℝ) + (H (σ j) : ℝ) := by exact_mod_cast this
    linarith
  intro j
  have h' : (p : ℝ) * (C j : ℝ) ≤ 2 ^ 20 * (H j : ℝ) := by exact_mod_cast h2 j
  have hpos : (0 : ℝ) < 2 ^ 20 := by positivity
  have : (p : ℝ) / 2 ^ 20 * (C j : ℝ) = (p : ℝ) * (C j : ℝ) / 2 ^ 20 := by ring
  rw [this, div_le_iff₀ hpos]
  nlinarith [hH j]

end Collatz.Interp
