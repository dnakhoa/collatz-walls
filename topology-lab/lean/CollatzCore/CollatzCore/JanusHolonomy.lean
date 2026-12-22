/-!
Pure Lean 4 Core formalization for Stage 221: The Janus Horizon-Splice & Cooper-Pair Carry Calculus.

1. Fermionic Cooper-Pair Carry Quantization (`3x+1`):
   - `carry_no_101` : carries cannot drop `1 -> 0` and immediately jump back to `1`
   - `carry_no_010` : carries cannot jump `0 -> 1` and immediately drop back to `0`
2. Closed-Horizon Seam Conservation (`Nat`):
   - `horizon_width_telescope` : `W n + ∑ k_i = W 0 + ∑ alpha_i`
   - `horizon_cycle_conservation` : `W a = W 0 → ∑ sigma_i + a = ∑ k_i`
3. Janus Mirror Cycle Law & Non-Canceling Denominator (`Int`):
   - `janusMult_eq`, `janus_mirror_telescope`, `janus_mirror_cycle_law`, `janus_denom_pos`

Zero Mathlib, zero sorry, zero Classical.choice; axioms strictly in `[]`, `[propext]`, `[propext, Quot.sound]`.
Compile directly with:
  lean topology-lab/lean/CollatzCore/CollatzCore/JanusHolonomy.lean
-/

namespace Collatz.JanusHolonomy

-- ---------------------------------------------------------------------------
-- Part 1: Fermionic Cooper-Pair Carry Quantization (No 101 & No 010)
-- ---------------------------------------------------------------------------

def carryStep (prevBit curBit cin : Nat) : Nat :=
  (prevBit + curBit + cin) / 2

theorem carry_no_101 (prev cur nxt : Nat)
    (hc : cur ≤ 1) (hn : nxt ≤ 1)
    (hdrop : carryStep prev cur 1 = 0) :
    prev = 0 ∧ cur = 0 ∧ carryStep cur nxt 0 = 0 := by
  unfold carryStep at *
  have hprev : prev = 0 := by omega
  have hcur : cur = 0 := by omega
  refine ⟨hprev, hcur, ?_⟩
  subst hcur
  omega

theorem carry_no_010 (prev cur nxt : Nat)
    (hp : prev ≤ 1) (hc : cur ≤ 1) (hn : nxt ≤ 1)
    (hrise : carryStep prev cur 0 = 1) :
    prev = 1 ∧ cur = 1 ∧ carryStep cur nxt 1 = 1 := by
  unfold carryStep at *
  have hprev : prev = 1 := by omega
  have hcur : cur = 1 := by omega
  refine ⟨hprev, hcur, ?_⟩
  subst hcur
  omega

-- ---------------------------------------------------------------------------
-- Part 2: Closed-Horizon Seam Conservation (∑ alpha_i = b on every cycle)
-- ---------------------------------------------------------------------------

def sumNat (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumNat f n + f n

theorem sumNat_one_add (sigma : Nat → Nat) :
    ∀ n : Nat, sumNat (fun i => 1 + sigma i) n = n + sumNat sigma n
  | 0 => rfl
  | n + 1 => by
      have ih := sumNat_one_add sigma n
      simp only [sumNat]
      rw [ih]
      omega

theorem horizon_width_telescope (W k alpha : Nat → Nat)
    (hstep : ∀ i : Nat, W (i + 1) + k i = W i + alpha i) :
    ∀ n : Nat, W n + sumNat k n = W 0 + sumNat alpha n
  | 0 => by simp [sumNat]
  | n + 1 => by
      have ih := horizon_width_telescope W k alpha hstep n
      have hs := hstep n
      simp only [sumNat]
      omega

theorem horizon_cycle_conservation (W k sigma : Nat → Nat) (a : Nat)
    (hstep : ∀ i : Nat, W (i + 1) + k i = W i + (1 + sigma i))
    (hper : W a = W 0) :
    sumNat sigma a + a = sumNat k a := by
  have htel := horizon_width_telescope W k (fun i => 1 + sigma i) hstep a
  rw [hper, sumNat_one_add sigma a] at htel
  omega

-- ---------------------------------------------------------------------------
-- Part 3: Illegal Janus Mirror Cycle Law & Non-Canceling Denominator (Int)
-- ---------------------------------------------------------------------------

def janusMult (sigma : Nat → Nat) : Nat → Int
  | 0 => 1
  | n + 1 => janusMult sigma n * (3 * (2 : Int) ^ (sigma n))

def janusW (sigma : Nat → Nat) (defect : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => (3 * (2 : Int) ^ (sigma n)) * janusW sigma defect n + defect n

theorem janusMult_eq (sigma : Nat → Nat) :
    ∀ n : Nat, janusMult sigma n = (3 : Int) ^ n * (2 : Int) ^ (sumNat sigma n)
  | 0 => by simp [janusMult, sumNat]
  | n + 1 => by
      have ih := janusMult_eq sigma n
      simp only [janusMult, sumNat]
      rw [ih, Int.pow_succ, Int.pow_add]
      have h1 :
          ((3 : Int) ^ n * (2 : Int) ^ sumNat sigma n) * (3 * (2 : Int) ^ sigma n) =
            ((3 : Int) ^ n * 3) * ((2 : Int) ^ sumNat sigma n * (2 : Int) ^ sigma n) := by
        rw [← Int.mul_assoc, Int.mul_assoc ((3 : Int) ^ n) ((2 : Int) ^ sumNat sigma n) 3,
            Int.mul_comm ((2 : Int) ^ sumNat sigma n) 3, ← Int.mul_assoc, Int.mul_assoc]
      exact h1

theorem janus_mirror_telescope (sigma : Nat → Nat) (xRev defect : Nat → Int)
    (hstep : ∀ i : Nat, xRev (i + 1) = (3 * (2 : Int) ^ (sigma i)) * xRev i - defect i) :
    ∀ n : Nat, janusMult sigma n * xRev 0 - xRev n = janusW sigma defect n
  | 0 => by
      simp only [janusMult, janusW, Int.one_mul]
      omega
  | n + 1 => by
      have ih := janus_mirror_telescope sigma xRev defect hstep n
      have hs := hstep n
      simp only [janusMult, janusW]
      have hcomm :
          janusMult sigma n * (3 * (2 : Int) ^ sigma n) * xRev 0 =
            (3 * (2 : Int) ^ sigma n) * (janusMult sigma n * xRev 0) := by
        rw [Int.mul_comm (janusMult sigma n) (3 * (2 : Int) ^ sigma n), Int.mul_assoc]
      have hmul :
          (3 * (2 : Int) ^ sigma n) * (janusMult sigma n * xRev 0 - xRev n) =
            (3 * (2 : Int) ^ sigma n) * (janusMult sigma n * xRev 0) -
              (3 * (2 : Int) ^ sigma n) * xRev n :=
        Int.mul_sub _ _ _
      rw [← ih]
      rw [hmul, ← hcomm]
      rw [hs]
      omega

theorem janus_mirror_cycle_law (sigma : Nat → Nat) (xRev defect : Nat → Int) (a : Nat)
    (hstep : ∀ i : Nat, xRev (i + 1) = (3 * (2 : Int) ^ (sigma i)) * xRev i - defect i)
    (hper : xRev a = xRev 0) :
    ((3 : Int) ^ a * (2 : Int) ^ (sumNat sigma a) - 1) * xRev 0 = janusW sigma defect a := by
  have htel := janus_mirror_telescope sigma xRev defect hstep a
  rw [hper, janusMult_eq sigma a] at htel
  rw [Int.sub_mul, Int.one_mul]
  exact htel

private theorem pow2_pos : ∀ s : Nat, (1 : Int) ≤ (2 : Int) ^ s
  | 0 => by decide
  | s + 1 => by
      have ih := pow2_pos s
      rw [Int.pow_succ]
      omega

private theorem pow3_ge_three : ∀ a : Nat, 1 ≤ a → (3 : Int) ≤ (3 : Int) ^ a
  | 0, ha => by omega
  | 1, _ => by decide
  | a + 2, _ => by
      have ih := pow3_ge_three (a + 1) (by omega)
      rw [Int.pow_succ]
      omega

theorem janus_denom_pos (a s : Nat) (ha : 1 ≤ a) :
    (2 : Int) ≤ (3 : Int) ^ a * (2 : Int) ^ s - 1 := by
  have h3 : (3 : Int) ≤ (3 : Int) ^ a := pow3_ge_three a ha
  have h2 : (1 : Int) ≤ (2 : Int) ^ s := pow2_pos s
  have hmul : (3 : Int) * 1 ≤ (3 : Int) ^ a * (2 : Int) ^ s := by
    have h0 : (0 : Int) ≤ (3 : Int) ^ a := by omega
    calc (3 : Int) * 1 ≤ (3 : Int) ^ a * 1 := by omega
      _ ≤ (3 : Int) ^ a * (2 : Int) ^ s := by
          have hsub : (0 : Int) ≤ (3 : Int) ^ a * ((2 : Int) ^ s - 1) :=
            Int.mul_nonneg h0 (by omega)
          rw [Int.mul_sub, Int.mul_one] at hsub
          omega
  omega

#print axioms carry_no_101
#print axioms carry_no_010
#print axioms horizon_width_telescope
#print axioms horizon_cycle_conservation
#print axioms janusMult_eq
#print axioms janus_mirror_telescope
#print axioms janus_mirror_cycle_law
#print axioms janus_denom_pos

end Collatz.JanusHolonomy
