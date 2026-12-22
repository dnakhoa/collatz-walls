import CollatzCore.CycleLength
import CollatzCore.Reciprocals

/-!
# Cycles, their reciprocal sums and `A log 2 - L log 3` (ledger Section 36, item 20)

For a cycle of the odd-step map with `L` odd elements `x i` and total valuation `A`,

  `A * log 2 - L * log 3 = ∑ log (1 + 1 / (3 x i)) ≤ ∑ 1 / (3 x i)`   (`Cycle.log_le`).

The elements of a cycle with odd elements are periodic points of `T` (`Cycle.mem_per`). So, **given
the hypothesis `LinearCount c C`** (the statement of Theorem 36.7 of the ledger, not proved in this
repository's Lean code), the bound on the reciprocals of all odd periodic points gives, for every
finite family of pairwise disjoint cycles with all elements at least 2,

  `∑ over the cycles of (A * log 2 - L * log 3) ≤ (17 / (2 c) - 1) / 3`   (`cycles_log_sum_le`).

With `Λ_L = ⌈L log₂ 3⌉ log 2 - L log 3 > 0` (`gapLB`, `gapLB_pos`), a cycle with `L` odd elements has
`A log 2 - L log 3 ≥ Λ_L` (`Cycle.gapLB_le`), so the number of disjoint cycles with exactly `L` odd
elements, times `Λ_L`, is at most the same constant (`card_mul_gapLB_le`).

Nothing here says whether a cycle other than `1, 2` exists.
-/

namespace Collatz.CycleLength

open Finset

/-! ### Odd steps as iterates of `T` -/

theorem T_two_mul (u : ℕ) : T (2 * u) = u := by
  have h := T_even (x := 2 * u) (by omega)
  omega

theorem T_iterate_two_pow_mul (y : ℕ) : ∀ w : ℕ, T^[w] (2 ^ w * y) = y := by
  intro w
  induction w with
  | zero => simp
  | succ w ih =>
    have e : 2 ^ (w + 1) * y = 2 * (2 ^ w * y) := by ring
    rw [Function.iterate_succ_apply, e, T_two_mul, ih]

/-- One odd step: if `x` and `y` are odd and `3 x + 1 = 2 ^ v * y`, then `T^[v] x = y`. -/
theorem T_iterate_of_step {x y v : ℕ} (hx : x % 2 = 1) (hy : y % 2 = 1)
    (h : 3 * x + 1 = 2 ^ v * y) : T^[v] x = y := by
  cases v with
  | zero =>
    rw [pow_zero, one_mul] at h
    omega
  | succ w =>
    have e : 2 ^ (w + 1) * y = 2 * (2 ^ w * y) := by ring
    rw [e] at h
    have h2 := T_odd hx
    have hT : T x = 2 ^ w * y := by omega
    rw [Function.iterate_succ_apply, hT, T_iterate_two_pow_mul]

theorem per_iterate {g : ℕ} (hg : g ∈ Per) : ∀ n : ℕ, T^[n] g ∈ Per := by
  intro n
  induction n with
  | zero => simpa using hg
  | succ n ih =>
    rw [Function.iterate_succ_apply']
    exact per_invariant _ ih

/-! ### A cycle with odd elements consists of periodic points -/

theorem Cycle.iterate_eq {K m : ℕ} {x v : ℕ → ℕ} (c : Cycle K m x v)
    (hodd : ∀ i, i ≤ K → x i % 2 = 1) :
    ∀ i, i ≤ K → T^[∑ t ∈ range i, v t] (x 0) = x i := by
  intro i
  induction i with
  | zero => intro _; simp
  | succ i ih =>
    intro hi
    rw [sum_range_succ, add_comm, Function.iterate_add_apply, ih (by omega)]
    exact T_iterate_of_step (hodd i (by omega)) (hodd (i + 1) hi) (c.step i (by omega))

theorem Cycle.mem_per {K m : ℕ} {x v : ℕ → ℕ} (hm : 0 < m) (hK : 0 < K) (c : Cycle K m x v)
    (hodd : ∀ i, i ≤ K → x i % 2 = 1) : ∀ i, i < K → x i ∈ Per := by
  have h0 : x 0 ∈ Per := by
    refine ⟨∑ t ∈ range K, v t, ?_, ?_⟩
    · by_contra hA
      have hA0 : ∑ t ∈ range K, v t = 0 := by omega
      have hlt := (c.three_pow_lt hm hK).1
      rw [hA0, pow_zero] at hlt
      have hge : 1 ≤ 3 ^ K := Nat.one_le_pow _ _ (by norm_num)
      omega
    · rw [c.iterate_eq hodd K le_rfl, c.closed]
  intro i hi
  rw [← c.iterate_eq hodd i hi.le]
  exact per_iterate h0 _

/-! ### The product identity and its logarithm -/

theorem Cycle.prod_eq {K m : ℕ} {x v : ℕ → ℕ} (hm : 0 < m) (hK : 0 < K) (c : Cycle K m x v) :
    ∏ i ∈ range K, (3 * x i + 1) = 2 ^ (∑ i ∈ range K, v i) * ∏ i ∈ range K, x i := by
  have hshift : ∏ i ∈ range K, x (i + 1) = ∏ i ∈ range K, x i := by
    have h1 := prod_range_succ (fun i => x i) K
    have h2 := prod_range_succ' (fun i => x i) K
    rw [h1, c.closed] at h2
    exact Nat.eq_of_mul_eq_mul_right (lt_of_lt_of_le hm (c.large 0 hK)) h2.symm
  rw [prod_congr rfl (fun i hi => c.step i (mem_range.mp hi)), prod_mul_distrib, prod_pow_eq_pow_sum,
    hshift]

/-- `A log 2 - L log 3 ≤ ∑ 1 / (3 x i)` for a cycle with `L` odd elements and total valuation `A`. -/
theorem Cycle.log_le {K m : ℕ} {x v : ℕ → ℕ} (hm : 0 < m) (hK : 0 < K) (c : Cycle K m x v) :
    ((∑ i ∈ range K, v i : ℕ) : ℝ) * Real.log 2 - (K : ℝ) * Real.log 3
      ≤ ∑ i ∈ range K, 1 / (3 * (x i : ℝ)) := by
  have hpos : ∀ i ∈ range K, (0 : ℝ) < x i := fun i hi => by
    exact_mod_cast lt_of_lt_of_le hm (c.large i (mem_range.mp hi))
  have hPpos : (0 : ℝ) < ∏ i ∈ range K, (x i : ℝ) := prod_pos hpos
  have hprod : (∏ i ∈ range K, (3 * (x i : ℝ) + 1))
      = (2 : ℝ) ^ (∑ i ∈ range K, v i) * ∏ i ∈ range K, (x i : ℝ) := by
    have h := c.prod_eq hm hK
    have h2 : ((∏ i ∈ range K, (3 * x i + 1) : ℕ) : ℝ)
        = ((2 ^ (∑ i ∈ range K, v i) * ∏ i ∈ range K, x i : ℕ) : ℝ) := by rw [h]
    push_cast at h2
    exact h2
  have hle : (∏ i ∈ range K, (3 * (x i : ℝ) + 1))
      ≤ (3 : ℝ) ^ K * (∏ i ∈ range K, (x i : ℝ)) * Real.exp (∑ i ∈ range K, 1 / (3 * (x i : ℝ))) := by
    calc (∏ i ∈ range K, (3 * (x i : ℝ) + 1))
        ≤ ∏ i ∈ range K, (3 * (x i : ℝ) * Real.exp (1 / (3 * (x i : ℝ)))) := by
          have h0 : ∀ i ∈ range K, (0 : ℝ) ≤ 3 * (x i : ℝ) + 1 := fun i _ => by positivity
          have hstep : ∀ i ∈ range K,
              3 * (x i : ℝ) + 1 ≤ 3 * (x i : ℝ) * Real.exp (1 / (3 * (x i : ℝ))) := by
            intro i hi
            have hx := hpos i hi
            have hne3 : (3 * (x i : ℝ)) ≠ 0 := (mul_pos (by norm_num) hx).ne'
            have h1 := Real.add_one_le_exp (1 / (3 * (x i : ℝ)))
            have h3 : 3 * (x i : ℝ) + 1 = 3 * (x i : ℝ) * (1 / (3 * (x i : ℝ)) + 1) := by
              rw [mul_add, mul_one, mul_one_div_cancel hne3]
              ring
            rw [h3]
            exact mul_le_mul_of_nonneg_left h1 (by positivity)
          -- the lemma's name differs between Mathlib versions; both forms are tried
          first
            | exact prod_le_prod h0 hstep
            | exact prod_le_prod₀ h0 hstep
      _ = (3 : ℝ) ^ K * (∏ i ∈ range K, (x i : ℝ))
            * Real.exp (∑ i ∈ range K, 1 / (3 * (x i : ℝ))) := by
          rw [prod_mul_distrib, prod_mul_distrib, prod_const, card_range, Real.exp_sum]
  rw [hprod] at hle
  have h2 : (2 : ℝ) ^ (∑ i ∈ range K, v i)
      ≤ (3 : ℝ) ^ K * Real.exp (∑ i ∈ range K, 1 / (3 * (x i : ℝ))) := by
    have hmul : (2 : ℝ) ^ (∑ i ∈ range K, v i) * ∏ i ∈ range K, (x i : ℝ)
        ≤ ((3 : ℝ) ^ K * Real.exp (∑ i ∈ range K, 1 / (3 * (x i : ℝ))))
          * ∏ i ∈ range K, (x i : ℝ) := by
      refine hle.trans (le_of_eq ?_)
      ring
    exact le_of_mul_le_mul_right hmul hPpos
  have h3 := Real.log_le_log (by positivity) h2
  rw [Real.log_pow, Real.log_mul (by positivity) (Real.exp_pos _).ne', Real.log_pow,
    Real.log_exp] at h3
  linarith

/-! ### All cycles together, given the linear count -/

/-- Given the linear count: for a finite family `J` of pairwise disjoint cycles of the odd-step map
with odd elements, all at least 2, each listed once, the sum of `A log 2 - L log 3` over the family
is at most `(17 / (2 c) - 1) / 3`. -/
theorem cycles_log_sum_le {c : ℚ} (hc : 0 < c) {C : ℕ} (H : LinearCount c C)
    (J : Finset ℕ) (K : ℕ → ℕ) (x v : ℕ → ℕ → ℕ)
    (hcyc : ∀ j ∈ J, 0 < K j ∧ Cycle (K j) 2 (x j) (v j))
    (hodd : ∀ j ∈ J, ∀ i, i ≤ K j → x j i % 2 = 1)
    (hinj : ∀ j ∈ J, ∀ i, i < K j → ∀ i', i' < K j → x j i = x j i' → i = i')
    (hdisj : ∀ j ∈ J, ∀ j' ∈ J, j ≠ j' → ∀ i, i < K j → ∀ i', i' < K j' → x j i ≠ x j' i') :
    ∑ j ∈ J, (((∑ i ∈ range (K j), v j i : ℕ) : ℝ) * Real.log 2 - (K j : ℝ) * Real.log 3)
      ≤ (17 / (2 * (c : ℝ)) - 1) / 3 := by
  classical
  have hlarge : ∀ j ∈ J, ∀ i, i < K j → 2 ≤ x j i := fun j hj i hi => (hcyc j hj).2.large i hi
  have hF : ∀ y ∈ insert 1 (J.biUnion fun j => (range (K j)).image (x j)),
      y % 2 = 1 ∧ y ∈ Per := by
    intro y hy
    rcases mem_insert.mp hy with rfl | hy
    · exact ⟨rfl, ⟨2, by norm_num, by decide⟩⟩
    · obtain ⟨j, hj, hy⟩ := mem_biUnion.mp hy
      obtain ⟨i, hi, rfl⟩ := mem_image.mp hy
      have hi' := mem_range.mp hi
      exact ⟨hodd j hj i hi'.le,
        (hcyc j hj).2.mem_per (by norm_num) (hcyc j hj).1 (hodd j hj) i hi'⟩
  have key := recip_sum_periodic_le hc H _ hF
  have h1 : (1 : ℕ) ∉ J.biUnion fun j => (range (K j)).image (x j) := by
    intro h
    obtain ⟨j, hj, hy⟩ := mem_biUnion.mp h
    obtain ⟨i, hi, hxi⟩ := mem_image.mp hy
    have h2 := hlarge j hj i (mem_range.mp hi)
    omega
  have hpd : (J : Set ℕ).PairwiseDisjoint fun j => (range (K j)).image (x j) := by
    intro j hj j' hj' hne
    change Disjoint ((range (K j)).image (x j)) ((range (K j')).image (x j'))
    rw [disjoint_left]
    intro y hy hy'
    obtain ⟨i, hi, rfl⟩ := mem_image.mp hy
    obtain ⟨i', hi', h⟩ := mem_image.mp hy'
    exact hdisj j (mem_coe.mp hj) j' (mem_coe.mp hj') hne i (mem_range.mp hi) i'
      (mem_range.mp hi') h.symm
  have hsum : ∑ y ∈ insert 1 (J.biUnion fun j => (range (K j)).image (x j)), (1 : ℚ) / y
      = 1 + ∑ j ∈ J, ∑ i ∈ range (K j), (1 : ℚ) / (x j i) := by
    rw [sum_insert h1, sum_biUnion hpd]
    congr 1
    · norm_num
    · apply sum_congr rfl
      intro j hj
      rw [sum_image]
      intro i hi i' hi' h
      exact hinj j hj i (mem_range.mp hi) i' (mem_range.mp hi') h
  rw [hsum] at key
  have keyR : (1 : ℝ) + ∑ j ∈ J, ∑ i ∈ range (K j), (1 : ℝ) / (x j i : ℝ)
      ≤ 17 / (2 * (c : ℝ)) := by
    have h := (Rat.cast_le (K := ℝ)).mpr key
    push_cast at h
    exact h
  have hper : ∀ j ∈ J,
      ((∑ i ∈ range (K j), v j i : ℕ) : ℝ) * Real.log 2 - (K j : ℝ) * Real.log 3
        ≤ (1 / 3) * ∑ i ∈ range (K j), (1 : ℝ) / (x j i : ℝ) := by
    intro j hj
    have h := (hcyc j hj).2.log_le (by norm_num) (hcyc j hj).1
    refine h.trans (le_of_eq ?_)
    rw [mul_sum]
    apply sum_congr rfl
    intro i _
    ring
  calc ∑ j ∈ J, (((∑ i ∈ range (K j), v j i : ℕ) : ℝ) * Real.log 2 - (K j : ℝ) * Real.log 3)
      ≤ ∑ j ∈ J, (1 / 3) * ∑ i ∈ range (K j), (1 : ℝ) / (x j i : ℝ) := sum_le_sum hper
    _ = (1 / 3) * ∑ j ∈ J, ∑ i ∈ range (K j), (1 : ℝ) / (x j i : ℝ) := by rw [mul_sum]
    _ ≤ (17 / (2 * (c : ℝ)) - 1) / 3 := by linarith

/-! ### Cycles of one length -/

/-- `Λ_L = ⌈L log₂ 3⌉ log 2 - L log 3`: the least value of `A log 2 - L log 3` that an integer `A`
with `2 ^ A > 3 ^ L` allows. -/
noncomputable def gapLB (L : ℕ) : ℝ :=
  (⌈(L : ℝ) * Real.logb 2 3⌉₊ : ℝ) * Real.log 2 - (L : ℝ) * Real.log 3

theorem gapLB_pos {L : ℕ} (hL : 0 < L) : 0 < gapLB L := by
  unfold gapLB
  have hlog2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hle : (L : ℝ) * Real.logb 2 3 ≤ (⌈(L : ℝ) * Real.logb 2 3⌉₊ : ℝ) := Nat.le_ceil _
  generalize ⌈(L : ℝ) * Real.logb 2 3⌉₊ = n at hle ⊢
  have hle' : (L : ℝ) * Real.log 3 ≤ (n : ℝ) * Real.log 2 := by
    rw [Real.logb, ← mul_div_assoc, div_le_iff₀ hlog2] at hle
    exact hle
  rcases hle'.lt_or_eq with h | h
  · linarith
  · exfalso
    have h2 : Real.log ((3 : ℝ) ^ L) = Real.log ((2 : ℝ) ^ n) := by
      rw [Real.log_pow, Real.log_pow]
      exact h
    have h3 : (3 : ℝ) ^ L = (2 : ℝ) ^ n :=
      Real.log_injOn_pos (Set.mem_Ioi.mpr (by positivity)) (Set.mem_Ioi.mpr (by positivity)) h2
    have h4 : 3 ^ L = 2 ^ n := by exact_mod_cast h3
    have h5 : 3 ^ L % 2 = 1 := three_pow_mod_two L
    rcases Nat.eq_zero_or_pos n with h0 | h0
    · rw [h0, pow_zero] at h4
      have h7 : 3 ^ 1 ≤ 3 ^ L := Nat.pow_le_pow_right (by norm_num) hL
      omega
    · obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
      rw [pow_succ] at h4
      omega

/-- For a cycle with `K` odd elements and total valuation `A`: `Λ_K ≤ A log 2 - K log 3`. -/
theorem Cycle.gapLB_le {K m : ℕ} {x v : ℕ → ℕ} (hm : 0 < m) (hK : 0 < K) (c : Cycle K m x v) :
    gapLB K ≤ ((∑ i ∈ range K, v i : ℕ) : ℝ) * Real.log 2 - (K : ℝ) * Real.log 3 := by
  have h := (c.three_pow_lt hm hK).1
  have hlog2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hR : (3 : ℝ) ^ K < (2 : ℝ) ^ (∑ i ∈ range K, v i) := by exact_mod_cast h
  have h1 := Real.log_lt_log (by positivity) hR
  rw [Real.log_pow, Real.log_pow] at h1
  have h2 : (K : ℝ) * Real.logb 2 3 ≤ ((∑ i ∈ range K, v i : ℕ) : ℝ) := by
    rw [Real.logb, ← mul_div_assoc, div_le_iff₀ hlog2]
    exact h1.le
  have h3 : ⌈(K : ℝ) * Real.logb 2 3⌉₊ ≤ ∑ i ∈ range K, v i := Nat.ceil_le.mpr h2
  have h4 : ((⌈(K : ℝ) * Real.logb 2 3⌉₊ : ℕ) : ℝ) ≤ ((∑ i ∈ range K, v i : ℕ) : ℝ) := by
    exact_mod_cast h3
  have h5 := mul_le_mul_of_nonneg_right h4 hlog2.le
  unfold gapLB
  linarith

/-- Given the linear count: the number of pairwise disjoint cycles with exactly `L` odd elements,
all at least 2, times `Λ_L`, is at most `(17 / (2 c) - 1) / 3`. -/
theorem card_mul_gapLB_le {c : ℚ} (hc : 0 < c) {C : ℕ} (H : LinearCount c C)
    (J : Finset ℕ) {L : ℕ} (hL : 0 < L) (x v : ℕ → ℕ → ℕ)
    (hcyc : ∀ j ∈ J, Cycle L 2 (x j) (v j))
    (hodd : ∀ j ∈ J, ∀ i, i ≤ L → x j i % 2 = 1)
    (hinj : ∀ j ∈ J, ∀ i, i < L → ∀ i', i' < L → x j i = x j i' → i = i')
    (hdisj : ∀ j ∈ J, ∀ j' ∈ J, j ≠ j' → ∀ i, i < L → ∀ i', i' < L → x j i ≠ x j' i') :
    (J.card : ℝ) * gapLB L ≤ (17 / (2 * (c : ℝ)) - 1) / 3 := by
  have h := cycles_log_sum_le hc H J (fun _ => L) x v (fun j hj => ⟨hL, hcyc j hj⟩)
    hodd hinj hdisj
  have h2 : ∑ _j ∈ J, gapLB L
      ≤ ∑ j ∈ J, (((∑ i ∈ range L, v j i : ℕ) : ℝ) * Real.log 2 - (L : ℝ) * Real.log 3) :=
    sum_le_sum (fun j hj => (hcyc j hj).gapLB_le (by norm_num) hL)
  rw [sum_const, nsmul_eq_mul] at h2
  exact h2.trans h

end Collatz.CycleLength
