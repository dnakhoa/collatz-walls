/-!
# Stage 208: Exact 1-Circuit Divisibility Pinch (Pure Lean 4 Core)

Zero `Mathlib` imports and zero `sorry`s; checks in < 1s via
`lean topology-lab/lean/CollatzCore/CollatzCore/CircuitPinch.lean`
(run directly with `lean` to avoid fetching/building Mathlib via `lake`).

Proves unconditionally for all `L k m : Nat` (`L ≥ 1`, `k ≥ 2`, `m ≥ 1`):
  1. `one_circuit_divisibility_pinch` :
     From `(2^(L+k-1) - 3^L) * (m * 2^L - 1) = 3^L - 2^L` and `3^L < 2^(L+k-1)`:
       - `(2^(L+k-1) - 3^L) * m = 2^(k-1) - 1`
       - `(2^(L+k-1) - 3^L) ∣ (2^(k-1) - 1)`
       - `2^(L+k-1) - 3^L ≤ 2^(k-1) - 1`
  2. `one_circuit_gap_upper` :
     `2^(k-1) * (2^L - 1) ≤ 3^L - 1` (pure elementary pinch upper bound on `k`).
-/

namespace Collatz.CircuitPinch

theorem pow2_pos (n : Nat) : 1 ≤ 2 ^ n :=
  Nat.pow_le_pow_right (by decide) (Nat.zero_le n)

theorem pow3_pos (n : Nat) : 1 ≤ 3 ^ n :=
  Nat.pow_le_pow_right (by decide) (Nat.zero_le n)

theorem pow2_le_pow3 (L : Nat) : 2 ^ L ≤ 3 ^ L :=
  Nat.pow_le_pow_left (by decide : 2 ≤ 3) L

/-- **Exact 1-Circuit Divisibility Pinch (`q = 3, c = +1`):**
    Any 1-circuit `(L, k)` solution `y = m * 2^L - 1` forces `D = 2^(L+k-1) - 3^L`
    to satisfy `D * m = 2^(k-1) - 1`, `D ∣ (2^(k-1) - 1)`, and `D ≤ 2^(k-1) - 1`. -/
theorem one_circuit_divisibility_pinch
    (L k m : Nat)
    (_hL : L ≥ 1)
    (hk : k ≥ 2)
    (hm : m ≥ 1)
    (h_pos : 3 ^ L < 2 ^ (L + k - 1))
    (h_eq : (2 ^ (L + k - 1) - 3 ^ L) * (m * 2 ^ L - 1) = 3 ^ L - 2 ^ L) :
    (2 ^ (L + k - 1) - 3 ^ L) * m = 2 ^ (k - 1) - 1 ∧
    (2 ^ (L + k - 1) - 3 ^ L) ∣ (2 ^ (k - 1) - 1) ∧
    2 ^ (L + k - 1) - 3 ^ L ≤ 2 ^ (k - 1) - 1 := by
  have h2L_pos : 1 ≤ 2 ^ L := pow2_pos L
  have h2km1_pos : 1 ≤ 2 ^ (k - 1) := pow2_pos (k - 1)
  have h2_le_3 : 2 ^ L ≤ 3 ^ L := pow2_le_pow3 L
  have hm2L_pos : 1 ≤ m * 2 ^ L := Nat.mul_pos hm h2L_pos
  have hexp : L + k - 1 = L + (k - 1) := by omega
  have hpow_split : 2 ^ (L + k - 1) = 2 ^ L * 2 ^ (k - 1) := by
    rw [hexp, Nat.pow_add]
  have hD_mul :
      (2 ^ (L + k - 1) - 3 ^ L) * (m * 2 ^ L) =
      (2 ^ (L + k - 1) - 3 ^ L) * (m * 2 ^ L - 1) + (2 ^ (L + k - 1) - 3 ^ L) := by
    calc (2 ^ (L + k - 1) - 3 ^ L) * (m * 2 ^ L)
        = (2 ^ (L + k - 1) - 3 ^ L) * ((m * 2 ^ L - 1) + 1) :=
          congrArg ((2 ^ (L + k - 1) - 3 ^ L) * ·) (by omega)
      _ = (2 ^ (L + k - 1) - 3 ^ L) * (m * 2 ^ L - 1) + (2 ^ (L + k - 1) - 3 ^ L) := by
          rw [Nat.mul_add, Nat.mul_one]
  have hrhs :
      (2 ^ (L + k - 1) - 3 ^ L) * (m * 2 ^ L) = (2 ^ (k - 1) - 1) * 2 ^ L := by
    rw [hD_mul, h_eq]
    have hsum : (3 ^ L - 2 ^ L) + (2 ^ (L + k - 1) - 3 ^ L) = 2 ^ (L + k - 1) - 2 ^ L := by
      omega
    rw [hsum, hpow_split]
    have hmul_sub : (2 ^ (k - 1) - 1) * 2 ^ L = 2 ^ (k - 1) * 2 ^ L - 2 ^ L := by
      rw [Nat.sub_mul, Nat.one_mul]
    rw [hmul_sub, Nat.mul_comm (2 ^ L) (2 ^ (k - 1))]
  have h_dm : (2 ^ (L + k - 1) - 3 ^ L) * m = 2 ^ (k - 1) - 1 := by
    have h_assoc : ((2 ^ (L + k - 1) - 3 ^ L) * m) * 2 ^ L = (2 ^ (k - 1) - 1) * 2 ^ L := by
      rw [Nat.mul_assoc]
      exact hrhs
    exact Nat.eq_of_mul_eq_mul_right (by omega : 0 < 2 ^ L) h_assoc
  have h_dvd : (2 ^ (L + k - 1) - 3 ^ L) ∣ (2 ^ (k - 1) - 1) := ⟨m, h_dm.symm⟩
  have h_le : 2 ^ (L + k - 1) - 3 ^ L ≤ 2 ^ (k - 1) - 1 := by
    have h1 := Nat.le_mul_of_pos_right (2 ^ (L + k - 1) - 3 ^ L) hm
    rw [h_dm] at h1
    exact h1
  exact ⟨h_dm, h_dvd, h_le⟩

/-- **Exact Elementary 1-Circuit Pinch Bound:** `2^(k-1) * (2^L - 1) ≤ 3^L - 1`. -/
theorem one_circuit_gap_upper
    (L k m : Nat)
    (hL : L ≥ 1)
    (hk : k ≥ 2)
    (hm : m ≥ 1)
    (h_pos : 3 ^ L < 2 ^ (L + k - 1))
    (h_eq : (2 ^ (L + k - 1) - 3 ^ L) * (m * 2 ^ L - 1) = 3 ^ L - 2 ^ L) :
    2 ^ (k - 1) * (2 ^ L - 1) ≤ 3 ^ L - 1 := by
  have hle := (one_circuit_divisibility_pinch L k m hL hk hm h_pos h_eq).2.2
  have h2L_pos : 1 ≤ 2 ^ L := pow2_pos L
  have h2km1_pos : 1 ≤ 2 ^ (k - 1) := pow2_pos (k - 1)
  have h3_pos : 1 ≤ 3 ^ L := pow3_pos L
  have hexp : L + k - 1 = (k - 1) + L := by omega
  have hpow_split : 2 ^ (L + k - 1) = 2 ^ (k - 1) * 2 ^ L := by
    rw [hexp, Nat.pow_add]
  have hmul : 2 ^ (k - 1) * (2 ^ L - 1) = 2 ^ (L + k - 1) - 2 ^ (k - 1) := by
    rw [Nat.mul_sub_left_distrib, Nat.mul_one, hpow_split]
  rw [hmul]
  omega

#print axioms one_circuit_divisibility_pinch
#print axioms one_circuit_gap_upper

end Collatz.CircuitPinch
