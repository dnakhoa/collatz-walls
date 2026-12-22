/-
`2` generates the units of `ZMod (3 ^ k)`.

Used for the last step of Theorem 36.6 of the ledger (one letter out of the cylinder): every
residue modulo `3 ^ k` that is not divisible by 3 is a power of 2, and the inverse of a power
of 2.  Mathlib only; every statement is proved.

Main statements:

* `orderOf_two : orderOf (2 : ZMod (3 ^ (n + 1))) = 2 * 3 ^ n`
* `exists_two_pow_eq : IsUnit u → ∃ j < 2 * 3 ^ n, 2 ^ j = u`
* `exists_two_pow_eq_pos`, `exists_inv_two_pow_eq`: the same with `1 ≤ j ≤ 2 * 3 ^ (k - 1)`,
  for `2 ^ j` and for `(2 ^ j)⁻¹`, in `ZMod (3 ^ k)` with `1 ≤ k`.
-/
import Mathlib

namespace Collatz.TwoGen

/-- `4` has order `3 ^ n` modulo `3 ^ (n + 1)`. -/
theorem orderOf_four (n : ℕ) : orderOf (4 : ZMod (3 ^ (n + 1))) = 3 ^ n := by
  have h := ZMod.orderOf_one_add_prime (p := 3) Nat.prime_three (by norm_num) n
  have e : (1 + ((3 : ℕ) : ZMod (3 ^ (n + 1)))) = 4 := by
    push_cast
    norm_num
  rw [e] at h
  exact h

/-- A power of `2` is `1` modulo `3 ^ (n + 1)` exactly when the exponent is a multiple of
`2 * 3 ^ n`. -/
theorem two_pow_eq_one_iff (n j : ℕ) :
    (2 : ZMod (3 ^ (n + 1))) ^ j = 1 ↔ 2 * 3 ^ n ∣ j := by
  constructor
  · intro h
    have hdvd : 3 ∣ 3 ^ (n + 1) := dvd_pow_self 3 (Nat.succ_ne_zero n)
    have h3 : (2 : ZMod 3) ^ j = 1 := by
      have := congrArg (ZMod.castHom hdvd (ZMod 3)) h
      rw [map_pow, map_one, map_ofNat] at this
      exact this
    have hev : Even j := by
      have h2 : (2 : ZMod 3) = -1 := by decide
      rw [h2] at h3
      exact (neg_one_pow_eq_one_iff_even (by decide)).mp h3
    obtain ⟨i, rfl⟩ := hev
    have h4 : (4 : ZMod (3 ^ (n + 1))) ^ i = 1 := by
      have e4 : (4 : ZMod (3 ^ (n + 1))) = 2 * 2 := by norm_num
      rw [e4, mul_pow, ← pow_add]
      exact h
    have hd := orderOf_dvd_of_pow_eq_one h4
    rw [orderOf_four] at hd
    obtain ⟨t, rfl⟩ := hd
    exact ⟨t, by ring⟩
  · rintro ⟨t, rfl⟩
    have h4 : (4 : ZMod (3 ^ (n + 1))) ^ (3 ^ n) = 1 := by
      have := pow_orderOf_eq_one (4 : ZMod (3 ^ (n + 1)))
      rwa [orderOf_four] at this
    have e2 : (2 : ZMod (3 ^ (n + 1))) ^ 2 = 4 := by norm_num
    calc (2 : ZMod (3 ^ (n + 1))) ^ (2 * 3 ^ n * t)
        = (((2 : ZMod (3 ^ (n + 1))) ^ 2) ^ (3 ^ n)) ^ t := by
          rw [← pow_mul, ← pow_mul, mul_assoc]
      _ = 1 := by rw [e2, h4, one_pow]

/-- `2` has order `2 * 3 ^ n` modulo `3 ^ (n + 1)`. -/
theorem orderOf_two (n : ℕ) : orderOf (2 : ZMod (3 ^ (n + 1))) = 2 * 3 ^ n := by
  apply Nat.dvd_antisymm
  · exact orderOf_dvd_of_pow_eq_one ((two_pow_eq_one_iff n _).mpr dvd_rfl)
  · exact (two_pow_eq_one_iff n _).mp (pow_orderOf_eq_one _)

/-- Every unit modulo `3 ^ (n + 1)` is a power of `2`, with exponent below `2 * 3 ^ n`. -/
theorem exists_two_pow_eq (n : ℕ) (u : ZMod (3 ^ (n + 1))) (hu : IsUnit u) :
    ∃ j : ℕ, j < 2 * 3 ^ n ∧ (2 : ZMod (3 ^ (n + 1))) ^ j = u := by
  haveI : NeZero (3 ^ (n + 1)) := ⟨pow_ne_zero _ (by norm_num)⟩
  have hpos : 0 < 2 * 3 ^ n := by positivity
  have h2u : IsUnit (2 : ZMod (3 ^ (n + 1))) :=
    IsUnit.of_pow_eq_one ((two_pow_eq_one_iff n (2 * 3 ^ n)).mpr dvd_rfl) hpos.ne'
  obtain ⟨g, hg⟩ := h2u
  obtain ⟨v, rfl⟩ := hu
  have hord : orderOf g = 2 * 3 ^ n := by
    rw [← orderOf_units, hg, orderOf_two]
  have hcard : Nat.card (ZMod (3 ^ (n + 1)))ˣ = 2 * 3 ^ n := by
    rw [Nat.card_eq_fintype_card, ZMod.card_units_eq_totient,
      Nat.totient_prime_pow_succ Nat.prime_three, show (3 : ℕ) - 1 = 2 from rfl, mul_comm]
  have htop : Subgroup.zpowers g = ⊤ := by
    apply Subgroup.eq_top_of_card_eq
    rw [Nat.card_zpowers, hord, hcard]
  have hv : v ∈ Subgroup.zpowers g := by
    rw [htop]
    exact Subgroup.mem_top v
  rw [← mem_powers_iff_mem_zpowers] at hv
  obtain ⟨k, hk⟩ := (Submonoid.mem_powers_iff _ _).mp hv
  refine ⟨k % (2 * 3 ^ n), Nat.mod_lt _ hpos, ?_⟩
  have hkv : g ^ (k % (2 * 3 ^ n)) = v := by
    rw [← hord, pow_mod_orderOf]
    exact hk
  rw [← hg, ← Units.val_pow_eq_pow_val, hkv]

/-- Every unit modulo `3 ^ k`, `k ≥ 1`, is `2 ^ j` with `1 ≤ j ≤ 2 * 3 ^ (k - 1)`. -/
theorem exists_two_pow_eq_pos {k : ℕ} (hk : 1 ≤ k) (u : ZMod (3 ^ k)) (hu : IsUnit u) :
    ∃ j : ℕ, 1 ≤ j ∧ j ≤ 2 * 3 ^ (k - 1) ∧ (2 : ZMod (3 ^ k)) ^ j = u := by
  obtain ⟨n, rfl⟩ : ∃ n, k = n + 1 := ⟨k - 1, by omega⟩
  obtain ⟨j, hj, h⟩ := exists_two_pow_eq n u hu
  rw [Nat.add_sub_cancel]
  rcases Nat.eq_zero_or_pos j with rfl | hpos
  · refine ⟨2 * 3 ^ n, Nat.succ_le_of_lt (by positivity), le_rfl, ?_⟩
    rw [(two_pow_eq_one_iff n _).mpr dvd_rfl, ← h, pow_zero]
  · exact ⟨j, hpos, hj.le, h⟩

/-- Every unit modulo `3 ^ k`, `k ≥ 1`, is `(2 ^ j)⁻¹` with `1 ≤ j ≤ 2 * 3 ^ (k - 1)`. -/
theorem exists_inv_two_pow_eq {k : ℕ} (hk : 1 ≤ k) (u : ZMod (3 ^ k)) (hu : IsUnit u) :
    ∃ j : ℕ, 1 ≤ j ∧ j ≤ 2 * 3 ^ (k - 1) ∧ ((2 : ZMod (3 ^ k)) ^ j)⁻¹ = u := by
  obtain ⟨v, rfl⟩ := hu
  obtain ⟨j, hj1, hj2, h⟩ := exists_two_pow_eq_pos hk ((v⁻¹ : (ZMod (3 ^ k))ˣ) : ZMod (3 ^ k))
    (Units.isUnit _)
  refine ⟨j, hj1, hj2, ?_⟩
  rw [h, ZMod.inv_coe_unit, inv_inv]

end Collatz.TwoGen
