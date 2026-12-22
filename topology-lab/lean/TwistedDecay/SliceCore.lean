import TwistedDecay.JointMixing
import TwistedDecay.AtomsBridge
import TwistedDecay.CentralBinom

/-!
# Gated masses of words: the head/tail decomposition and the mixture over a free suffix

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports,
together with the lab's `TwistedDecay` and `CollatzCore` files.

Stage (i) of the proof of `SliceLower` (ledger Section 36, items 5 to 7). For words of length `n`
with law `geom2PNatListPMF n`, a gate `G` and a level `j`, `gmass n G j x` is the probability that
the gate holds and the offset modulo `3 ^ j` is `x`.

* `gmass_head_tail`: for a finite set `Γ` of heads of length `d`, a gate `T` on the tail and a total
  `a`, the gated mass at level `L = d + q` is a sum over the heads `w ∈ Γ` of `2 ^ (- total w)`
  times the tail masses at level `q`, moved by the affine map `hit L d w` (the transport of the
  ledger, Section 35, item 2).
* `gmass_free_suffix`: the letters after level `q` only shift the total; the mass is a finite
  mixture, over the total `s` of those letters, of masses of words of length `q`.
* `hit_injective`, `proj_hit`, `exists_hit`: the transport is injective, commutes with reduction
  to a lower level, and reaches every residue that its reduction reaches.
* `sum_hit_fiber`: hence the transport of a fibre sum is the fibre sum of the transport.
-/

open scoped BigOperators

namespace Erdos1135.ND.PositiveDensity

open Tao Collatz Collatz.Atoms
open Classical

noncomputable section

/-! ### Gated masses in `ℝ≥0∞` -/

/-- `if` congruence for any two decidability instances. -/
theorem ite_congr_iff {α : Sort*} {P Q : Prop} {hP : Decidable P} {hQ : Decidable Q}
    (h : P ↔ Q) (a b : α) : @ite α P hP a b = @ite α Q hQ a b := by
  by_cases hp : P
  · rw [if_pos hp, if_pos (h.mp hp)]
  · rw [if_neg hp, if_neg (fun hq => hp (h.mpr hq))]

/-- A gated mass, as a sum in `ℝ≥0∞`. -/
def gmE {α β : Type*} (p : PMF α) (G : α → Prop) (f : α → β) (y : β) : ENNReal :=
  ∑' a, if G a ∧ f a = y then p a else 0

theorem gmE_le_one {α β : Type*} (p : PMF α) (G : α → Prop) (f : α → β) (y : β) :
    gmE p G f y ≤ 1 := by
  calc gmE p G f y ≤ ∑' a, p a := ENNReal.tsum_le_tsum (fun a => by split_ifs <;> simp)
    _ = 1 := PMF.tsum_coe p

theorem gmE_ne_top {α β : Type*} (p : PMF α) (G : α → Prop) (f : α → β) (y : β) :
    gmE p G f y ≠ ⊤ :=
  ne_top_of_le_ne_top ENNReal.one_ne_top (gmE_le_one p G f y)

theorem taoGatedSubmass_eq_gmE {α β : Type*} (p : PMF α) (G : α → Prop) (f : α → β) (y : β) :
    taoGatedSubmass p G f y = (gmE p G f y).toReal := by
  rw [taoGatedSubmass_eq_tsum, gmE, ENNReal.tsum_toReal_eq]
  · apply tsum_congr
    intro a
    split_ifs <;> simp
  · intro a
    split_ifs
    · exact PMF.apply_ne_top p a
    · simp

/-- Pushing a gated mass through a map to a finite type. -/
theorem gmE_comp {α β γ : Type*} [Fintype β] [DecidableEq γ] (p : PMF α) (G : α → Prop) (f : α → β)
    (g : β → γ) (x : γ) :
    gmE p G (fun a => g (f a)) x = ∑ z, if g z = x then gmE p G f z else 0 := by
  unfold gmE
  have h1 : ∀ z : β, (if g z = x then ∑' a, (if G a ∧ f a = z then p a else 0) else 0) =
      ∑' a, (if g z = x ∧ G a ∧ f a = z then p a else 0) := by
    intro z
    by_cases hz : g z = x
    · rw [if_pos hz]
      apply tsum_congr
      intro a
      by_cases h : G a ∧ f a = z
      · rw [if_pos h, if_pos ⟨hz, h⟩]
      · rw [if_neg h, if_neg (fun h' => h h'.2)]
    · rw [if_neg hz]
      symm
      refine (tsum_congr fun a => ?_).trans tsum_zero
      rw [if_neg (fun h' => hz h'.1)]
  rw [Finset.sum_congr rfl (fun z _ => h1 z)]
  rw [← Summable.tsum_finsetSum (fun _ _ => ENNReal.summable)]
  apply tsum_congr
  intro a
  rw [Finset.sum_eq_single (f a)]
  · by_cases h : G a ∧ g (f a) = x
    · rw [if_pos h, if_pos ⟨h.2, h.1, rfl⟩]
    · rw [if_neg h, if_neg (fun h' => h ⟨h'.2.1, h'.1⟩)]
  · intro z _ hz
    rw [if_neg (fun h' => hz h'.2.2.symm)]
  · intro h
    exact absurd (Finset.mem_univ _) h

theorem gmE_eq_tsum_mul {α β : Type*} (p : PMF α) (G : α → Prop) (f : α → β) (y : β) :
    gmE p G f y = ∑' a, p a * (if G a ∧ f a = y then 1 else 0) := by
  unfold gmE
  apply tsum_congr
  intro a
  split_ifs <;> simp

/-- The integral against a push-forward. -/
theorem tsum_pmf_map_mul {α β : Type*} (p : PMF α) (φ : α → β) (g : β → ENNReal) :
    ∑' b, p.map φ b * g b = ∑' a, p a * g (φ a) := by
  simp_rw [PMF.map_apply, ← ENNReal.tsum_mul_right]
  rw [ENNReal.tsum_comm]
  apply tsum_congr
  intro a
  rw [tsum_eq_single (φ a)]
  · simp
  · intro b hb
    simp [hb]

/-- A word of length `d + m` is a head of length `d` and an independent tail of length `m`. -/
theorem tsum_geom2_take_drop (d m : ℕ) (F : List ℕ+ → ENNReal) :
    ∑' as, geom2PNatListPMF (d + m) as * F as =
      ∑' w, geom2PNatListPMF d w * ∑' v, geom2PNatListPMF m v * F (w ++ v) := by
  let φ : List ℕ+ → List ℕ+ × List ℕ+ := fun full => (full.take d, full.drop d)
  let G : List ℕ+ × List ℕ+ → ENNReal := fun pr => F (pr.1 ++ pr.2)
  have h1 : ∀ as : List ℕ+, F as = G (φ as) := by
    intro as
    simp only [G, φ, List.take_append_drop]
  calc ∑' as, geom2PNatListPMF (d + m) as * F as
      = ∑' as, geom2PNatListPMF (d + m) as * G (φ as) := tsum_congr (fun as => by rw [← h1])
    _ = ∑' pr, (geom2PNatListPMF (d + m)).map φ pr * G pr :=
        (tsum_pmf_map_mul (geom2PNatListPMF (d + m)) φ G).symm
    _ = ∑' w, geom2PNatListPMF d w * ∑' v, geom2PNatListPMF m v * F (w ++ v) := by
        rw [geom2PNatListPMF_map_take_drop_eq]
        simp_rw [PMF.bind_apply, ← ENNReal.tsum_mul_right]
        rw [ENNReal.tsum_comm]
        apply tsum_congr
        intro w
        simp_rw [mul_assoc, ENNReal.tsum_mul_left]
        congr 1
        rw [tsum_pmf_map_mul]

theorem geom2_apply_toReal_of_length {d : ℕ} {w : List ℕ+} (hw : w.length = d) :
    (geom2PNatListPMF d w).toReal = (1 / 2 : ℝ) ^ taoTupleWeight w := by
  subst hw
  exact geom2PNatListPMF_apply_length_toReal_eq_weight w

/-! ### The main object -/

/-- The gated mass of words of length `n` at level `j`. -/
def gmass (n : ℕ) (G : List ℕ+ → Prop) (j : ℕ) (x : ZMod (3 ^ j)) : ℝ :=
  taoGatedSubmass (geom2PNatListPMF n) G (taoSection7OffsetZMod j) x

theorem gmass_eq (n : ℕ) (G : List ℕ+ → Prop) (j : ℕ) (x : ZMod (3 ^ j)) :
    gmass n G j x = (gmE (geom2PNatListPMF n) G (taoSection7OffsetZMod j) x).toReal :=
  taoGatedSubmass_eq_gmE _ _ _ _

theorem gmass_nonneg (n : ℕ) (G : List ℕ+ → Prop) (j : ℕ) (x : ZMod (3 ^ j)) :
    0 ≤ gmass n G j x := by
  rw [gmass_eq]
  exact ENNReal.toReal_nonneg

theorem gmass_le_one (n : ℕ) (G : List ℕ+ → Prop) (j : ℕ) (x : ZMod (3 ^ j)) :
    gmass n G j x ≤ 1 := by
  rw [gmass_eq]
  exact ENNReal.toReal_le_of_le_ofReal zero_le_one (by simpa using gmE_le_one _ _ _ _)

theorem gmE_congr {n : ℕ} {G G' : List ℕ+ → Prop}
    (h : ∀ as : List ℕ+, as.length = n → (G as ↔ G' as)) {β : Type*} (f : List ℕ+ → β) (y : β) :
    gmE (geom2PNatListPMF n) G f y = gmE (geom2PNatListPMF n) G' f y := by
  unfold gmE
  apply tsum_congr
  intro as
  by_cases hl : as.length = n
  · have := h as hl
    by_cases hG : G as
    · have hG' : G' as := this.mp hG
      by_cases hf : f as = y
      · rw [if_pos ⟨hG, hf⟩, if_pos ⟨hG', hf⟩]
      · rw [if_neg (fun h' => hf h'.2), if_neg (fun h' => hf h'.2)]
    · have hG' : ¬ G' as := fun h' => hG (this.mpr h')
      rw [if_neg (fun h' => hG h'.1), if_neg (fun h' => hG' h'.1)]
  · rw [geom2PNatListPMF_apply_eq_zero_of_length_ne n as hl]
    simp

theorem gmass_congr {n : ℕ} {G G' : List ℕ+ → Prop}
    (h : ∀ as : List ℕ+, as.length = n → (G as ↔ G' as)) (j : ℕ) (x : ZMod (3 ^ j)) :
    gmass n G j x = gmass n G' j x := by
  rw [gmass_eq, gmass_eq, gmE_congr h]

theorem gmE_mono {α β : Type*} (p : PMF α) {G G' : α → Prop} (h : ∀ a, G a → G' a)
    (f : α → β) (y : β) : gmE p G f y ≤ gmE p G' f y := by
  unfold gmE
  refine ENNReal.tsum_le_tsum (fun a => ?_)
  by_cases hG : G a ∧ f a = y
  · rw [if_pos hG, if_pos ⟨h a hG.1, hG.2⟩]
  · rw [if_neg hG]
    exact zero_le _

theorem gmass_mono {n : ℕ} {G G' : List ℕ+ → Prop} (h : ∀ as, G as → G' as) (j : ℕ)
    (x : ZMod (3 ^ j)) : gmass n G j x ≤ gmass n G' j x := by
  rw [gmass_eq, gmass_eq]
  exact ENNReal.toReal_mono (gmE_ne_top _ _ _ _) (gmE_mono _ h _ _)

theorem jointSlice_eq_gmass (n a : ℕ) (y : ZMod (3 ^ n)) :
    jointSlice n a y = gmass n (fun as => taoTupleWeight as = a) n y := by
  rw [jointSlice_eq_gated]
  rfl

/-! ### Offsets -/

theorem offset_take (j : ℕ) (as : List ℕ+) :
    taoSection7OffsetZMod j (as.take j) = taoSection7OffsetZMod j as := by
  rw [taoSection7OffsetZMod_eq_offsetPrefix, taoSection7OffsetZMod_eq_offsetPrefix]
  unfold taoSection7OffsetPrefix
  apply Finset.sum_congr rfl
  intro i hi
  unfold taoSection7OffsetSummand
  rw [List.take_take, Nat.min_eq_left (Finset.mem_range.mp hi)]

theorem offset_append_left {q : ℕ} (u v : List ℕ+) (hu : u.length = q) :
    taoSection7OffsetZMod q (u ++ v) = taoSection7OffsetZMod q u := by
  rw [← offset_take q (u ++ v), List.take_append_of_le_length (by omega), List.take_of_length_le
    (by omega)]

theorem proj_val {q L : ℕ} (h : q ≤ L) (y : ZMod (3 ^ L)) :
    (taoZModThreeProjection h y).val = y.val % 3 ^ q := by
  unfold taoZModThreeProjection
  rw [ZMod.castHom_apply, ZMod.cast_eq_val, ZMod.val_natCast]

theorem proj_offset (q : ℕ) {L : ℕ} (h : q ≤ L) (as : List ℕ+) :
    taoZModThreeProjection h (taoSection7OffsetZMod L as) = taoSection7OffsetZMod q as := by
  rw [taoSection7OffsetZMod_projection_eq_take_of_le, offset_take]

theorem proj_offsetPrefix (q : ℕ) {L : ℕ} (h : q ≤ L) (v : List ℕ+) :
    taoZModThreeProjection h (taoSection7OffsetPrefix L q v) = taoSection7OffsetZMod q v := by
  obtain ⟨K, rfl⟩ := Nat.exists_eq_add_of_le h
  exact taoSection7OffsetPrefix_projection_eq_offsetZMod q K v

/-- `3 ^ d * x` modulo `3 ^ L` depends only on `x` modulo `3 ^ k`, when `L ≤ d + k`. -/
theorem three_pow_mul_natCast_eq {d k L : ℕ} (hL : L ≤ d + k) {n1 n2 : ℕ}
    (h : n1 % 3 ^ k = n2 % 3 ^ k) :
    (3 : ZMod (3 ^ L)) ^ d * (n1 : ZMod (3 ^ L)) = (3 : ZMod (3 ^ L)) ^ d * (n2 : ZMod (3 ^ L)) := by
  have hmod : 3 ^ d * n1 ≡ 3 ^ d * n2 [MOD 3 ^ L] := by
    have h1 : n1 ≡ n2 [MOD 3 ^ k] := h
    have h2 := Nat.ModEq.mul_left' (3 ^ d) h1
    rw [← pow_add] at h2
    exact Nat.ModEq.of_dvd (pow_dvd_pow 3 hL) h2
  have := (ZMod.natCast_eq_natCast_iff _ _ _).mpr hmod
  push_cast at this
  exact this

theorem three_pow_mul_proj {d q L : ℕ} (hL : L ≤ d + q) (hq : q ≤ L) (y : ZMod (3 ^ L)) :
    (3 : ZMod (3 ^ L)) ^ d * (((taoZModThreeProjection hq y).val : ℕ) : ZMod (3 ^ L)) =
      (3 : ZMod (3 ^ L)) ^ d * y := by
  conv_rhs => rw [← ZMod.natCast_zmod_val y]
  apply three_pow_mul_natCast_eq hL
  rw [proj_val, Nat.mod_mod]

theorem two_pow_mul_inv (L A : ℕ) :
    (2 : ZMod (3 ^ L)) ^ A * ((2 : ZMod (3 ^ L)) ^ A)⁻¹ = 1 :=
  ZMod.mul_inv_of_unit _ (isUnit_two_pow_zmod L A)

/-! ### The transport -/

/-- The transport of the ledger (Section 35, item 2): the offset modulo `3 ^ L` of `w ++ v` when the
offset of `v` modulo `3 ^ q` is `z`. -/
def hit (L d : ℕ) (w : List ℕ+) {q : ℕ} (z : ZMod (3 ^ q)) : ZMod (3 ^ L) :=
  taoSection7OffsetPrefix L d w +
    (3 : ZMod (3 ^ L)) ^ d * ((2 : ZMod (3 ^ L)) ^ taoTupleWeight w)⁻¹ * ((z.val : ℕ) : ZMod (3 ^ L))

theorem offset_append_eq_hit {d q L : ℕ} (hL : d + q = L) (w v : List ℕ+) (hw : w.length = d) :
    taoSection7OffsetZMod L (w ++ v) = hit L d w (taoSection7OffsetZMod q v) := by
  have h0 : taoSection7OffsetZMod L (w ++ v) = taoSection7OffsetPrefix L (d + q) (w ++ v) := by
    rw [hL]
    rfl
  rw [h0, taoSection7OffsetPrefix_append L d q w v hw]
  unfold hit
  have hq : q ≤ L := by omega
  have h1 := three_pow_mul_proj (d := d) (le_of_eq hL.symm) hq (taoSection7OffsetPrefix L q v)
  rw [proj_offsetPrefix q hq] at h1
  rw [show ∀ Y : ZMod (3 ^ L), (3 : ZMod (3 ^ L)) ^ d * ((2 : ZMod (3 ^ L)) ^ taoTupleWeight w)⁻¹ * Y
      = ((2 : ZMod (3 ^ L)) ^ taoTupleWeight w)⁻¹ * ((3 : ZMod (3 ^ L)) ^ d * Y) from
      fun Y => by ring, ← h1]
  ring

theorem hit_injective {L d q : ℕ} (hL : L = d + q) (w : List ℕ+) :
    Function.Injective (fun z : ZMod (3 ^ q) => hit L d w z) := by
  intro z1 z2 h
  simp only [hit, add_right_inj] at h
  have h2 : (3 : ZMod (3 ^ L)) ^ d * ((z1.val : ℕ) : ZMod (3 ^ L)) =
      (3 : ZMod (3 ^ L)) ^ d * ((z2.val : ℕ) : ZMod (3 ^ L)) := by
    have hu := two_pow_mul_inv L (taoTupleWeight w)
    calc (3 : ZMod (3 ^ L)) ^ d * ((z1.val : ℕ) : ZMod (3 ^ L))
        = (2 : ZMod (3 ^ L)) ^ taoTupleWeight w * ((3 : ZMod (3 ^ L)) ^ d *
            ((2 : ZMod (3 ^ L)) ^ taoTupleWeight w)⁻¹ * ((z1.val : ℕ) : ZMod (3 ^ L))) := by
          rw [← mul_assoc, ← mul_assoc, mul_comm ((2 : ZMod (3 ^ L)) ^ _) ((3 : ZMod (3 ^ L)) ^ d),
            mul_assoc ((3 : ZMod (3 ^ L)) ^ d), hu, mul_one]
      _ = (2 : ZMod (3 ^ L)) ^ taoTupleWeight w * ((3 : ZMod (3 ^ L)) ^ d *
            ((2 : ZMod (3 ^ L)) ^ taoTupleWeight w)⁻¹ * ((z2.val : ℕ) : ZMod (3 ^ L))) := by rw [h]
      _ = (3 : ZMod (3 ^ L)) ^ d * ((z2.val : ℕ) : ZMod (3 ^ L)) := by
          rw [← mul_assoc, ← mul_assoc, mul_comm ((2 : ZMod (3 ^ L)) ^ _) ((3 : ZMod (3 ^ L)) ^ d),
            mul_assoc ((3 : ZMod (3 ^ L)) ^ d), hu, mul_one]
  have h3 : 3 ^ d * z1.val ≡ 3 ^ d * z2.val [MOD 3 ^ d * 3 ^ q] := by
    rw [← pow_add, ← hL]
    apply (ZMod.natCast_eq_natCast_iff _ _ _).mp
    push_cast
    exact h2
  have h4 : z1.val ≡ z2.val [MOD 3 ^ q] :=
    Nat.ModEq.mul_left_cancel' (by positivity) h3
  apply ZMod.val_injective
  exact Nat.ModEq.eq_of_lt_of_lt h4 (ZMod.val_lt z1) (ZMod.val_lt z2)

theorem proj_inv_two_pow {r T : ℕ} (h : r ≤ T) (A : ℕ) :
    taoZModThreeProjection h (((2 : ZMod (3 ^ T)) ^ A)⁻¹) = ((2 : ZMod (3 ^ r)) ^ A)⁻¹ := by
  symm
  apply ZMod.inv_eq_of_mul_eq_one
  have h2 : taoZModThreeProjection h ((2 : ZMod (3 ^ T)) ^ A) = (2 : ZMod (3 ^ r)) ^ A := by
    rw [map_pow, map_ofNat]
  rw [← h2, ← map_mul, two_pow_mul_inv, map_one]

theorem proj_offsetPrefix_mod {r T : ℕ} (h : r ≤ T) (d : ℕ) (w : List ℕ+) :
    taoZModThreeProjection h (taoSection7OffsetPrefix T d w) = taoSection7OffsetPrefix r d w := by
  unfold taoSection7OffsetPrefix taoSection7OffsetSummand
  rw [map_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [map_mul, taoZModThreeProjection_three_pow, proj_inv_two_pow]

/-- The transport commutes with reduction to a lower level. -/
theorem proj_hit {d k q L L' : ℕ} (hL' : L' = d + k) (hkq : k ≤ q) (hle : L' ≤ L) (w : List ℕ+)
    (z : ZMod (3 ^ q)) :
    taoZModThreeProjection hle (hit L d w z) = hit L' d w (taoZModThreeProjection hkq z) := by
  unfold hit
  rw [map_add, map_mul, map_mul, map_pow, map_ofNat, proj_offsetPrefix_mod, proj_inv_two_pow,
    taoZModThreeProjection_natCast]
  congr 1
  rw [mul_comm ((3 : ZMod (3 ^ L')) ^ d), mul_assoc, mul_assoc]
  congr 1
  apply three_pow_mul_natCast_eq (le_of_eq hL')
  rw [proj_val, Nat.mod_mod]

theorem proj_three_pow_self {d T : ℕ} (h : d ≤ T) :
    taoZModThreeProjection h ((3 : ZMod (3 ^ T)) ^ d) = 0 := by
  rw [taoZModThreeProjection_three_pow]
  exact_mod_cast ZMod.natCast_self (3 ^ d)

theorem proj_d_hit {d q L : ℕ} (hdL : d ≤ L) (w : List ℕ+) (z : ZMod (3 ^ q)) :
    taoZModThreeProjection hdL (hit L d w z) =
      taoZModThreeProjection hdL (taoSection7OffsetPrefix L d w) := by
  unfold hit
  rw [map_add, map_mul, map_mul, proj_three_pow_self, zero_mul, zero_mul, add_zero]

theorem card_fiber_filter {r n : ℕ} (h : r ≤ n) (x : ZMod (3 ^ r)) :
    (Finset.univ.filter (fun y : ZMod (3 ^ n) => taoZModThreeProjection h y = x)).card =
      3 ^ (n - r) := by
  have hfc := taoZModThreeProjection_fiber_card h x
  rw [Fintype.card_subtype] at hfc
  simpa using hfc

/-- Every residue above the head's offset is reached by the transport. -/
theorem hit_surj {d q L : ℕ} (hL : L = d + q) (w : List ℕ+) (x : ZMod (3 ^ L))
    (hx : taoZModThreeProjection (show d ≤ L by omega) x =
      taoZModThreeProjection (show d ≤ L by omega) (taoSection7OffsetPrefix L d w)) :
    ∃ z : ZMod (3 ^ q), hit L d w z = x := by
  have hdL : d ≤ L := by omega
  set S : Finset (ZMod (3 ^ L)) := Finset.univ.filter (fun y =>
    taoZModThreeProjection hdL y = taoZModThreeProjection hdL (taoSection7OffsetPrefix L d w))
  have hsub : (Finset.univ.image (fun z : ZMod (3 ^ q) => hit L d w z)) ⊆ S := by
    intro y hy
    obtain ⟨z, _, rfl⟩ := Finset.mem_image.mp hy
    exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, proj_d_hit hdL w z⟩
  have hcard1 : (Finset.univ.image (fun z : ZMod (3 ^ q) => hit L d w z)).card = 3 ^ q := by
    rw [Finset.card_image_of_injective _ (hit_injective hL w), Finset.card_univ, ZMod.card]
  have hcard2 : S.card = 3 ^ q := by
    simp only [S]
    rw [card_fiber_filter, hL, Nat.add_sub_cancel_left]
  have heq := Finset.eq_of_subset_of_card_le hsub (by rw [hcard1, hcard2])
  have hxS : x ∈ S := Finset.mem_filter.mpr ⟨Finset.mem_univ _, hx⟩
  rw [← heq] at hxS
  obtain ⟨z, _, hz⟩ := Finset.mem_image.mp hxS
  exact ⟨z, hz⟩

/-- If the coarse transport reaches the reduction of `x`, the fine transport reaches `x`, from a
residue above the coarse one. -/
theorem exists_hit {d k q L L' : ℕ} (hL : L = d + q) (hL' : L' = d + k) (hkq : k ≤ q)
    (hle : L' ≤ L) (w : List ℕ+) (x : ZMod (3 ^ L)) (z' : ZMod (3 ^ k))
    (hz' : hit L' d w z' = taoZModThreeProjection hle x) :
    ∃ z : ZMod (3 ^ q), hit L d w z = x ∧ taoZModThreeProjection hkq z = z' := by
  have hdL : d ≤ L := by omega
  have hdL' : d ≤ L' := by omega
  have hx : taoZModThreeProjection hdL x =
      taoZModThreeProjection hdL (taoSection7OffsetPrefix L d w) := by
    have e1 := congrArg (taoZModThreeProjection hdL') hz'
    rw [proj_d_hit hdL' w z', taoZModThreeProjection_comp_apply, proj_offsetPrefix_mod] at e1
    rw [← e1, proj_offsetPrefix_mod]
  obtain ⟨z, hz⟩ := hit_surj hL w x hx
  refine ⟨z, hz, ?_⟩
  apply hit_injective hL' w
  simp only
  rw [hz', ← proj_hit hL' hkq hle w z, hz]

/-- The transport of a fibre sum is the fibre sum of the transport. -/
theorem sum_hit_fiber {d k q L L' : ℕ} (hL : L = d + q) (hL' : L' = d + k) (hkq : k ≤ q)
    (hle : L' ≤ L) (w : List ℕ+) (x : ZMod (3 ^ L)) (J : ZMod (3 ^ q) → ℝ) :
    (∑ z' : ZMod (3 ^ k), if hit L' d w z' = taoZModThreeProjection hle x then
        ∑ z : ZMod (3 ^ q), (if taoZModThreeProjection hkq z = z' then J z else 0) else 0) =
      ∑ z : ZMod (3 ^ q), if hit L d w z = x then
        ∑ z'' : ZMod (3 ^ q), (if taoZModThreeProjection hkq z'' = taoZModThreeProjection hkq z
          then J z'' else 0) else 0 := by
  -- both sides are `∑ z'', J z'' * (indicator)`
  have hL1 : ∀ z' : ZMod (3 ^ k), (if hit L' d w z' = taoZModThreeProjection hle x then
        ∑ z : ZMod (3 ^ q), (if taoZModThreeProjection hkq z = z' then J z else 0) else 0) =
      ∑ z : ZMod (3 ^ q), if taoZModThreeProjection hkq z = z' ∧
        hit L' d w z' = taoZModThreeProjection hle x then J z else 0 := by
    intro z'
    by_cases h : hit L' d w z' = taoZModThreeProjection hle x
    · rw [if_pos h]
      apply Finset.sum_congr rfl
      intro z _
      by_cases h2 : taoZModThreeProjection hkq z = z'
      · rw [if_pos h2, if_pos ⟨h2, h⟩]
      · rw [if_neg h2, if_neg (fun h' => h2 h'.1)]
    · rw [if_neg h]
      symm
      apply Finset.sum_eq_zero
      intro z _
      rw [if_neg (fun h' => h h'.2)]
  rw [Finset.sum_congr rfl (fun z' _ => hL1 z'), Finset.sum_comm]
  have hR1 : ∀ z : ZMod (3 ^ q), (if hit L d w z = x then
        ∑ z'' : ZMod (3 ^ q), (if taoZModThreeProjection hkq z'' = taoZModThreeProjection hkq z
          then J z'' else 0) else 0) =
      ∑ z'' : ZMod (3 ^ q), if hit L d w z = x ∧
        taoZModThreeProjection hkq z'' = taoZModThreeProjection hkq z then J z'' else 0 := by
    intro z
    by_cases h : hit L d w z = x
    · rw [if_pos h]
      apply Finset.sum_congr rfl
      intro z'' _
      by_cases h2 : taoZModThreeProjection hkq z'' = taoZModThreeProjection hkq z
      · rw [if_pos h2, if_pos ⟨h, h2⟩]
      · rw [if_neg h2, if_neg (fun h' => h2 h'.2)]
    · rw [if_neg h]
      symm
      apply Finset.sum_eq_zero
      intro z'' _
      rw [if_neg (fun h' => h h'.1)]
  rw [Finset.sum_congr rfl (fun z _ => hR1 z)]
  conv_rhs => rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro z'' _
  -- left: one term `z' = π z''`; right: the unique `z` above `π z''` with `hit z = x`
  rw [Finset.sum_eq_single (taoZModThreeProjection hkq z'')]
  · by_cases hc : hit L' d w (taoZModThreeProjection hkq z'') = taoZModThreeProjection hle x
    · rw [if_pos ⟨rfl, hc⟩]
      obtain ⟨z0, hz0, hpz0⟩ := exists_hit hL hL' hkq hle w x _ hc
      rw [Finset.sum_eq_single z0]
      · rw [if_pos ⟨hz0, hpz0.symm⟩]
      · intro z _ hz
        rw [if_neg]
        rintro ⟨h1, _⟩
        exact hz (hit_injective hL w (h1.trans hz0.symm))
      · intro h
        exact absurd (Finset.mem_univ _) h
    · rw [if_neg (fun h' => hc h'.2)]
      symm
      apply Finset.sum_eq_zero
      intro z _
      rw [if_neg]
      rintro ⟨h1, h2⟩
      apply hc
      rw [h2, ← proj_hit hL' hkq hle w z, h1]
  · intro z' _ hz'
    rw [if_neg (fun h' => hz' h'.1.symm)]
  · intro h
    exact absurd (Finset.mem_univ _) h

/-! ### The head/tail decomposition -/

theorem gmE_head_tail {d m q L : ℕ} (hL : d + q = L) (Γ : Finset (List ℕ+))
    (hΓ : ∀ w ∈ Γ, w.length = d) (T : List ℕ+ → Prop) (a : ℕ) (x : ZMod (3 ^ L)) :
    gmE (geom2PNatListPMF (d + m))
        (fun as => as.take d ∈ Γ ∧ T (as.drop d) ∧ taoTupleWeight as = a)
        (taoSection7OffsetZMod L) x =
      ∑ w ∈ Γ, geom2PNatListPMF d w * ∑ z : ZMod (3 ^ q), if hit L d w z = x then
        gmE (geom2PNatListPMF m) (fun v => T v ∧ taoTupleWeight w + taoTupleWeight v = a)
          (taoSection7OffsetZMod q) z else 0 := by
  rw [gmE_eq_tsum_mul, tsum_geom2_take_drop]
  beta_reduce
  rw [tsum_eq_sum (s := Γ)]
  · apply Finset.sum_congr rfl
    intro w hw
    have hwl := hΓ w hw
    congr 1
    rw [← gmE_comp (geom2PNatListPMF m) (fun v => T v ∧ taoTupleWeight w + taoTupleWeight v = a)
      (taoSection7OffsetZMod q) (fun z => hit L d w z) x, gmE_eq_tsum_mul]
    apply tsum_congr
    intro v
    congr 1
    have h1 : (w ++ v).take d = w := by
      rw [List.take_append_of_le_length (by omega), List.take_of_length_le (by omega)]
    have h2 : (w ++ v).drop d = v := by
      rw [List.drop_append_of_le_length (by omega), List.drop_of_length_le (by omega),
        List.nil_append]
    apply ite_congr_iff
    rw [h1, h2, taoTupleWeight_append, offset_append_eq_hit hL w v hwl]
    simp only [hw, true_and]
  · intro w hw
    by_cases hwl : w.length = d
    · apply mul_eq_zero_of_right
      apply ENNReal.tsum_eq_zero.mpr
      intro v
      have h1 : (w ++ v).take d = w := by
        rw [List.take_append_of_le_length (by omega), List.take_of_length_le (by omega)]
      rw [if_neg, mul_zero]
      rintro ⟨⟨hmem, _⟩, _⟩
      rw [h1] at hmem
      exact hw hmem
    · rw [geom2PNatListPMF_apply_eq_zero_of_length_ne d w hwl, zero_mul]

/-- **Head/tail decomposition** (ledger Section 35, (T1), cut down to a set of heads). -/
theorem gmass_head_tail {d m q L : ℕ} (hL : d + q = L) (Γ : Finset (List ℕ+))
    (hΓ : ∀ w ∈ Γ, w.length = d) (T : List ℕ+ → Prop) (a : ℕ) (x : ZMod (3 ^ L)) :
    gmass (d + m) (fun as => as.take d ∈ Γ ∧ T (as.drop d) ∧ taoTupleWeight as = a) L x =
      ∑ w ∈ Γ, (1 / 2 : ℝ) ^ taoTupleWeight w * ∑ z : ZMod (3 ^ q), if hit L d w z = x then
        gmass m (fun v => T v ∧ taoTupleWeight w + taoTupleWeight v = a) q z else 0 := by
  rw [gmass_eq, gmE_head_tail hL Γ hΓ T a x, ENNReal.toReal_sum]
  · apply Finset.sum_congr rfl
    intro w hw
    rw [ENNReal.toReal_mul, geom2_apply_toReal_of_length (hΓ w hw), ENNReal.toReal_sum]
    · congr 1
      apply Finset.sum_congr rfl
      intro z _
      split_ifs
      · rw [gmass_eq]
      · rfl
    · intro z _
      split_ifs
      · exact gmE_ne_top _ _ _ _
      · exact ENNReal.zero_ne_top
  · intro w _
    apply ENNReal.mul_ne_top (PMF.apply_ne_top _ _)
    apply ENNReal.sum_ne_top.mpr
    intro z _
    split_ifs
    · exact gmE_ne_top _ _ _ _
    · exact ENNReal.zero_ne_top

/-! ### The mixture over a free suffix -/

/-- The law of the total of `r` letters. -/
def totLaw (r s : ℕ) : ℝ := (((geom2PNatListPMF r).map taoTupleWeight) s).toReal

theorem totLaw_nonneg (r s : ℕ) : 0 ≤ totLaw r s := ENNReal.toReal_nonneg

theorem gmE_free_suffix (q r : ℕ) (G : List ℕ+ → Prop) (A a : ℕ) (z : ZMod (3 ^ q)) :
    gmE (geom2PNatListPMF (q + r)) (fun as => G (as.take q) ∧ A + taoTupleWeight as = a)
        (taoSection7OffsetZMod q) z =
      ∑ s ∈ Finset.range (a + 1), ((geom2PNatListPMF r).map taoTupleWeight) s *
        gmE (geom2PNatListPMF q) (fun u => G u ∧ A + s + taoTupleWeight u = a)
          (taoSection7OffsetZMod q) z := by
  have hR : (∑ s ∈ Finset.range (a + 1), ((geom2PNatListPMF r).map taoTupleWeight) s *
        gmE (geom2PNatListPMF q) (fun u => G u ∧ A + s + taoTupleWeight u = a)
          (taoSection7OffsetZMod q) z) =
      ∑' v, geom2PNatListPMF r v * gmE (geom2PNatListPMF q)
        (fun u => G u ∧ A + taoTupleWeight v + taoTupleWeight u = a) (taoSection7OffsetZMod q) z := by
    rw [← tsum_pmf_map_mul (geom2PNatListPMF r) taoTupleWeight
      (fun s => gmE (geom2PNatListPMF q) (fun u => G u ∧ A + s + taoTupleWeight u = a)
        (taoSection7OffsetZMod q) z)]
    symm
    apply tsum_eq_sum
    intro s hs
    have hsa : a < s := by
      rw [Finset.mem_range] at hs
      omega
    apply mul_eq_zero_of_right
    unfold gmE
    apply ENNReal.tsum_eq_zero.mpr
    intro u
    rw [if_neg]
    rintro ⟨⟨_, h⟩, _⟩
    omega
  rw [hR, gmE_eq_tsum_mul, tsum_geom2_take_drop]
  beta_reduce
  simp_rw [gmE_eq_tsum_mul, ← ENNReal.tsum_mul_left]
  conv_rhs => rw [ENNReal.tsum_comm]
  apply tsum_congr
  intro u
  apply tsum_congr
  intro v
  by_cases hu : u.length = q
  · have h1 : (u ++ v).take q = u := by
      rw [List.take_append_of_le_length (by omega), List.take_of_length_le (by omega)]
    rw [mul_left_comm]
    congr 2
    apply ite_congr_iff
    rw [h1, taoTupleWeight_append, offset_append_left u v hu]
    constructor
    · rintro ⟨⟨hG, hA⟩, ho⟩
      exact ⟨⟨hG, by omega⟩, ho⟩
    · rintro ⟨⟨hG, hA⟩, ho⟩
      exact ⟨⟨hG, by omega⟩, ho⟩
  · rw [geom2PNatListPMF_apply_eq_zero_of_length_ne q u hu]
    simp

/-- **Mixture over a free suffix** (ledger Section 36, (J4) and (J5)). -/
theorem gmass_free_suffix (q r : ℕ) (G : List ℕ+ → Prop) (A a : ℕ) (z : ZMod (3 ^ q)) :
    gmass (q + r) (fun as => G (as.take q) ∧ A + taoTupleWeight as = a) q z =
      ∑ s ∈ Finset.range (a + 1), totLaw r s *
        gmass q (fun u => G u ∧ A + s + taoTupleWeight u = a) q z := by
  rw [gmass_eq, gmE_free_suffix, ENNReal.toReal_sum]
  · apply Finset.sum_congr rfl
    intro s _
    rw [ENNReal.toReal_mul, gmass_eq]
    rfl
  · intro s _
    exact ENNReal.mul_ne_top (PMF.apply_ne_top _ _) (gmE_ne_top _ _ _ _)

/-- A coarser level is a fibre sum of a finer one. -/
theorem gmass_coarse {n k q : ℕ} (hkq : k ≤ q) (G : List ℕ+ → Prop) (z' : ZMod (3 ^ k)) :
    gmass n G k z' = ∑ z : ZMod (3 ^ q),
      if taoZModThreeProjection hkq z = z' then gmass n G q z else 0 := by
  rw [gmass_eq]
  have hf : (taoSection7OffsetZMod k) =
      fun as => taoZModThreeProjection hkq (taoSection7OffsetZMod q as) := by
    funext as
    rw [proj_offset k hkq]
  rw [hf, gmE_comp, ENNReal.toReal_sum]
  · apply Finset.sum_congr rfl
    intro z _
    split_ifs
    · rw [gmass_eq]
    · rfl
  · intro z _
    split_ifs
    · exact gmE_ne_top _ _ _ _
    · exact ENNReal.zero_ne_top

end

end Erdos1135.ND.PositiveDensity
