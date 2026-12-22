import Erdos1135.ND.PositiveDensity.ExplicitNumericalPrimitiveDecay
import Batteries.Tactic.OpenPrivate

/-!
# The Syracuse characteristic function twisted by the total valuation

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports.
The development proves Tao's bound (7.5): the characteristic function of the Syracuse offset is at
most a real "envelope", which it then bounds by `C / n ^ 6409` at primitive frequencies. Here the
same envelope is shown to bound the characteristic function multiplied by `exp (i θ · total)`, for
every real `θ`: the twist depends only on the sums of consecutive pairs of letters, and the envelope
is obtained by averaging inside each pair with its sum fixed.

The proofs of `twistExpectation_add_two_eq_pair_tsum`, `norm_twistExpectation_le_sourceEnvelope`
and `sourceEnvelope_le_holdExpectation` follow, line by line, the development's proofs of the
untwisted statements in `Section7PairExpectation.lean` and `Section7SChiActualQ.lean`.
-/

open scoped BigOperators

namespace Erdos1135

namespace Tao

open private taoSection7Pair_tsum_eq_fiber_tsum tsum_list_eq_tsum_twoCons_of_nil_singleton_zero
  pmf_tsum_toReal_eq_one taoSection7PairSourceEnvelope_succ taoSection7PairSourceEnvelope_zero
  taoSection7PairSourceEnvelope_nonneg taoSection7PairSourceEnvelope_le_one
  from Erdos1135.Tao.Fourier.Section7PairExpectation

/-- The twist `exp (i θ t)`. -/
noncomputable def twist (θ : ℝ) (t : ℕ) : ℂ :=
  Complex.exp (((θ * (t : ℝ) : ℝ) : ℂ) * Complex.I)

theorem norm_twist (θ : ℝ) (t : ℕ) : ‖twist θ t‖ = 1 := by
  unfold twist
  exact Complex.norm_exp_ofReal_mul_I _

theorem twist_add (θ : ℝ) (a b : ℕ) : twist θ (a + b) = twist θ a * twist θ b := by
  unfold twist
  rw [← Complex.exp_add]
  congr 1
  push_cast
  ring

noncomputable def twistExpectation
    (θ : ℝ) (N : ℕ) (xi : ZMod (3 ^ N)) (k : ℕ) (j : ℕ+) (s : ℕ) : ℂ :=
  ∑' as : List ℕ+,
    ((geom2PNatListPMF k as).toReal : ℂ) *
      (twist θ (taoTupleWeight as) * taoSection7PairExpansionFrom N xi j s as)

theorem twistExpectation_summable
    (θ : ℝ) (N : ℕ) (xi : ZMod (3 ^ N)) (k : ℕ) (j : ℕ+) (s : ℕ) :
    Summable fun as : List ℕ+ =>
      ((geom2PNatListPMF k as).toReal : ℂ) *
        (twist θ (taoTupleWeight as) * taoSection7PairExpansionFrom N xi j s as) := by
  refine Summable.of_norm_bounded
    (pmf_summable_toReal (geom2PNatListPMF k)) ?_
  intro as
  rw [norm_mul, norm_mul, norm_twist, norm_taoSection7PairExpansionFrom_eq_one]
  simp

theorem norm_twistExpectation_le_one
    (θ : ℝ) (N : ℕ) (xi : ZMod (3 ^ N)) (k : ℕ) (j : ℕ+) (s : ℕ) :
    ‖twistExpectation θ N xi k j s‖ ≤ 1 := by
  unfold twistExpectation
  calc
    ‖∑' as : List ℕ+,
        ((geom2PNatListPMF k as).toReal : ℂ) *
          (twist θ (taoTupleWeight as) * taoSection7PairExpansionFrom N xi j s as)‖ ≤
        ∑' as : List ℕ+,
          ‖((geom2PNatListPMF k as).toReal : ℂ) *
            (twist θ (taoTupleWeight as) * taoSection7PairExpansionFrom N xi j s as)‖ :=
      norm_tsum_le_tsum_norm (twistExpectation_summable θ N xi k j s).norm
    _ = ∑' as : List ℕ+, (geom2PNatListPMF k as).toReal := by
      apply tsum_congr
      intro as
      rw [norm_mul, norm_mul, norm_twist, norm_taoSection7PairExpansionFrom_eq_one]
      simp
    _ = 1 := by
      exact pmf_tsum_toReal_eq_one (geom2PNatListPMF k)

theorem twistExpectation_add_two_eq_pair_tsum
    (θ : ℝ) (N : ℕ) (xi : ZMod (3 ^ N)) (k : ℕ) (j : ℕ+) (s : ℕ) :
    twistExpectation θ N xi (k + 2) j s =
      ∑' a : ℕ+ × ℕ+,
        ((taoSection7Geom2PairPMF a).toReal : ℂ) *
          taoSection7PairPhase N xi
            (taoSection7PairX N j
              (Int.ofNat (s + (a.1 : ℕ) + (a.2 : ℕ)))) a.2 *
          (twist θ ((a.1 : ℕ) + (a.2 : ℕ)) *
            twistExpectation θ N xi k
              ⟨(j : ℕ) + 1, by omega⟩
              (s + (a.1 : ℕ) + (a.2 : ℕ))) := by
  unfold twistExpectation
  have hphase : ∀ (z : ZMod (3 ^ N)) (m : ℕ+), ‖taoSection7PairPhase N xi z m‖ = 1 := by
    intro z m
    unfold taoSection7PairPhase
    exact norm_taoForwardDFTKernel_eq_one _ _
  have hnil :
      ((geom2PNatListPMF (k + 2) []).toReal : ℂ) *
          (twist θ (taoTupleWeight []) * taoSection7PairExpansionFrom N xi j s []) = 0 := by
    rw [show k + 2 = (k + 1) + 1 by omega,
      geom2PNatListPMF_succ_apply_nil]
    simp
  have hsingle : ∀ a : ℕ+,
      ((geom2PNatListPMF (k + 2) [a]).toReal : ℂ) *
          (twist θ (taoTupleWeight [a]) * taoSection7PairExpansionFrom N xi j s [a]) = 0 := by
    intro a
    rw [show k + 2 = (k + 1) + 1 by omega,
      geom2PNatListPMF_succ_apply_cons,
      geom2PNatListPMF_succ_apply_nil]
    simp
  calc
    (∑' as : List ℕ+,
        ((geom2PNatListPMF (k + 2) as).toReal : ℂ) *
          (twist θ (taoTupleWeight as) * taoSection7PairExpansionFrom N xi j s as)) =
        ∑' x : (ℕ+ × ℕ+) × List ℕ+,
          ((geom2PNatListPMF (k + 2)
            (x.1.1 :: x.1.2 :: x.2)).toReal : ℂ) *
            (twist θ (taoTupleWeight (x.1.1 :: x.1.2 :: x.2)) *
              taoSection7PairExpansionFrom N xi j s
                (x.1.1 :: x.1.2 :: x.2)) := by
      exact tsum_list_eq_tsum_twoCons_of_nil_singleton_zero
        (fun as : List ℕ+ => ((geom2PNatListPMF (k + 2) as).toReal : ℂ) *
          (twist θ (taoTupleWeight as) * taoSection7PairExpansionFrom N xi j s as)) hnil hsingle
    _ = ∑' x : (ℕ+ × ℕ+) × List ℕ+,
          ((taoSection7Geom2PairPMF x.1).toReal : ℂ) *
            taoSection7PairPhase N xi
              (taoSection7PairX N j
                (Int.ofNat
                  (s + (x.1.1 : ℕ) + (x.1.2 : ℕ)))) x.1.2 *
            (twist θ ((x.1.1 : ℕ) + (x.1.2 : ℕ)) *
              (((geom2PNatListPMF k x.2).toReal : ℂ) *
                (twist θ (taoTupleWeight x.2) *
                  taoSection7PairExpansionFrom N xi
                    ⟨(j : ℕ) + 1, by omega⟩
                    (s + (x.1.1 : ℕ) + (x.1.2 : ℕ)) x.2))) := by
      apply tsum_congr
      rintro ⟨⟨a₁, a₂⟩, tail⟩
      have hw : twist θ (taoTupleWeight (a₁ :: a₂ :: tail)) =
          twist θ ((a₁ : ℕ) + (a₂ : ℕ)) * twist θ (taoTupleWeight tail) := by
        rw [taoTupleWeight_cons, taoTupleWeight_cons, ← add_assoc, twist_add]
      simp only []
      rw [hw, show k + 2 = (k + 1) + 1 by omega,
        geom2PNatListPMF_succ_apply_cons,
        geom2PNatListPMF_succ_apply_cons,
        ENNReal.toReal_mul, ENNReal.toReal_mul,
        taoSection7PairExpansionFrom]
      rw [taoSection7Geom2PairPMF_apply_toReal]
      unfold geom2PNatPairMass
      push_cast
      ring
    _ = ∑' a : ℕ+ × ℕ+,
          ((taoSection7Geom2PairPMF a).toReal : ℂ) *
            taoSection7PairPhase N xi
              (taoSection7PairX N j
                (Int.ofNat (s + (a.1 : ℕ) + (a.2 : ℕ)))) a.2 *
            (twist θ ((a.1 : ℕ) + (a.2 : ℕ)) *
              (∑' tail : List ℕ+,
                ((geom2PNatListPMF k tail).toReal : ℂ) *
                  (twist θ (taoTupleWeight tail) *
                    taoSection7PairExpansionFrom N xi
                      ⟨(j : ℕ) + 1, by omega⟩
                      (s + (a.1 : ℕ) + (a.2 : ℕ)) tail))) := by
      have hmass : Summable fun x : (ℕ+ × ℕ+) × List ℕ+ =>
          (taoSection7Geom2PairPMF x.1).toReal *
            (geom2PNatListPMF k x.2).toReal :=
        Summable.mul_of_nonneg
          (f := fun a : ℕ+ × ℕ+ =>
            (taoSection7Geom2PairPMF a).toReal)
          (g := fun tail : List ℕ+ =>
            (geom2PNatListPMF k tail).toReal)
          (pmf_summable_toReal taoSection7Geom2PairPMF)
          (pmf_summable_toReal (geom2PNatListPMF k))
          (fun _ => ENNReal.toReal_nonneg)
          (fun _ => ENNReal.toReal_nonneg)
      have hsum : Summable fun x : (ℕ+ × ℕ+) × List ℕ+ =>
          ((taoSection7Geom2PairPMF x.1).toReal : ℂ) *
            taoSection7PairPhase N xi
              (taoSection7PairX N j
                (Int.ofNat
                  (s + (x.1.1 : ℕ) + (x.1.2 : ℕ)))) x.1.2 *
            (twist θ ((x.1.1 : ℕ) + (x.1.2 : ℕ)) *
              (((geom2PNatListPMF k x.2).toReal : ℂ) *
                (twist θ (taoTupleWeight x.2) *
                  taoSection7PairExpansionFrom N xi
                    ⟨(j : ℕ) + 1, by omega⟩
                    (s + (x.1.1 : ℕ) + (x.1.2 : ℕ)) x.2))) := by
        refine Summable.of_norm_bounded hmass ?_
        intro x
        rw [norm_mul, norm_mul, norm_mul, norm_mul, norm_mul, norm_twist, norm_twist,
          norm_taoSection7PairExpansionFrom_eq_one, hphase]
        simp
      have hfiber : ∀ a : ℕ+ × ℕ+,
          Summable fun tail : List ℕ+ =>
            ((taoSection7Geom2PairPMF a).toReal : ℂ) *
              taoSection7PairPhase N xi
                (taoSection7PairX N j
                  (Int.ofNat (s + (a.1 : ℕ) + (a.2 : ℕ)))) a.2 *
              (twist θ ((a.1 : ℕ) + (a.2 : ℕ)) *
                (((geom2PNatListPMF k tail).toReal : ℂ) *
                  (twist θ (taoTupleWeight tail) *
                    taoSection7PairExpansionFrom N xi
                      ⟨(j : ℕ) + 1, by omega⟩
                      (s + (a.1 : ℕ) + (a.2 : ℕ)) tail))) := by
        intro a
        exact ((twistExpectation_summable θ N xi k
          ⟨(j : ℕ) + 1, by omega⟩
          (s + (a.1 : ℕ) + (a.2 : ℕ))).mul_left
            (twist θ ((a.1 : ℕ) + (a.2 : ℕ)))).mul_left
            (((taoSection7Geom2PairPMF a).toReal : ℂ) *
              taoSection7PairPhase N xi
                (taoSection7PairX N j
                  (Int.ofNat (s + (a.1 : ℕ) + (a.2 : ℕ)))) a.2)
      rw [Summable.tsum_prod' hsum hfiber]
      apply tsum_congr
      intro a
      dsimp only
      rw [tsum_mul_left, tsum_mul_left]

theorem twistExpectation_add_two_eq_fiber_tsum
    (θ : ℝ) (N : ℕ) (xi : ZMod (3 ^ N)) (k : ℕ) (j : ℕ+) (s : ℕ) :
    twistExpectation θ N xi (k + 2) j s =
      ∑' b : ℕ,
        taoSection7PairFiberCharacterMass N xi
            (taoSection7PairX N j (Int.ofNat (s + b))) b *
          (twist θ b * twistExpectation θ N xi k
            ⟨(j : ℕ) + 1, by omega⟩ (s + b)) := by
  rw [twistExpectation_add_two_eq_pair_tsum]
  simpa [add_assoc] using
    taoSection7Pair_tsum_eq_fiber_tsum N xi j s
      (fun b => twist θ b * twistExpectation θ N xi k
        ⟨(j : ℕ) + 1, by omega⟩ (s + b))
      (fun b => by
        rw [norm_mul, norm_twist, one_mul]
        exact norm_twistExpectation_le_one θ N xi k ⟨(j : ℕ) + 1, by omega⟩ (s + b))

theorem norm_twistExpectation_le_sourceEnvelope
    (θ : ℝ) (N : ℕ) (xi : ZMod (3 ^ N)) :
    ∀ (k : ℕ) (j : ℕ+) (s : ℕ),
      ‖twistExpectation θ N xi k j s‖ ≤
        taoSection7PairSourceEnvelope N xi (k / 2) (j : ℕ) s := by
  intro k
  induction k using Nat.twoStepInduction with
  | zero =>
      intro j s
      rw [taoSection7PairSourceEnvelope_zero]
      exact norm_twistExpectation_le_one θ N xi 0 j s
  | one =>
      intro j s
      rw [taoSection7PairSourceEnvelope_zero]
      exact norm_twistExpectation_le_one θ N xi 1 j s
  | more k ih _ihSucc =>
      intro j s
      rw [twistExpectation_add_two_eq_fiber_tsum]
      rw [show (k + 2) / 2 = k / 2 + 1 by omega]
      rw [taoSection7PairSourceEnvelope_succ]
      let G : ℕ → ℂ := fun b =>
        twist θ b * twistExpectation θ N xi k ⟨(j : ℕ) + 1, by omega⟩ (s + b)
      have hG1 : ∀ b, ‖G b‖ ≤ 1 := by
        intro b
        simp only [G]
        rw [norm_mul, norm_twist, one_mul]
        exact norm_twistExpectation_le_one θ N xi k ⟨(j : ℕ) + 1, by omega⟩ (s + b)
      have hGih : ∀ b, ‖G b‖ ≤
          taoSection7PairSourceEnvelope N xi (k / 2) ((j : ℕ) + 1) (s + b) := by
        intro b
        simp only [G]
        rw [norm_mul, norm_twist, one_mul]
        exact ih ⟨(j : ℕ) + 1, by omega⟩ (s + b)
      let T : ℕ → ℂ := fun b =>
        taoSection7PairFiberCharacterMass N xi
            (taoSection7PairX N j (Int.ofNat (s + b))) b * G b
      let R : ℕ → ℝ := fun b =>
        (taoSection7PascalSourcePMF b).toReal *
          taoSection7SourceFThreeFactor N xi (j : ℕ) s b *
          taoSection7PairSourceEnvelope N xi (k / 2)
            ((j : ℕ) + 1) (s + b)
      have hT : Summable T := by
        refine Summable.of_norm_bounded
          (pmf_summable_toReal taoSection7PascalSourcePMF) ?_
        intro b
        simp only [T, norm_mul]
        calc
          ‖taoSection7PairFiberCharacterMass N xi
                (taoSection7PairX N j (Int.ofNat (s + b))) b‖ * ‖G b‖ ≤
              ((taoSection7PascalSourcePMF b).toReal *
                taoSection7SourceFThreeFactor N xi (j : ℕ) s b) * 1 := by
            exact mul_le_mul
              (norm_taoSection7PairFiberCharacterMass_le_sourceFactor
                N xi j s b)
              (hG1 b)
              (norm_nonneg _)
              (mul_nonneg ENNReal.toReal_nonneg
                (taoSection7SourceFThreeFactor_nonneg
                  N xi (j : ℕ) s b))
          _ ≤ (taoSection7PascalSourcePMF b).toReal * 1 := by
            exact mul_le_mul_of_nonneg_right
              (mul_le_of_le_one_right ENNReal.toReal_nonneg
                (taoSection7SourceFThreeFactor_le_one
                  N xi (j : ℕ) s b)) (by norm_num)
          _ = (taoSection7PascalSourcePMF b).toReal := by ring
      have hR : Summable R := by
        refine Summable.of_norm_bounded
          (pmf_summable_toReal taoSection7PascalSourcePMF) ?_
        intro b
        have hF0 := taoSection7SourceFThreeFactor_nonneg N xi (j : ℕ) s b
        have hF1 := taoSection7SourceFThreeFactor_le_one N xi (j : ℕ) s b
        have hE0 := taoSection7PairSourceEnvelope_nonneg
          N xi (k / 2) ((j : ℕ) + 1) (s + b)
        have hE1 := taoSection7PairSourceEnvelope_le_one
          N xi (k / 2) ((j : ℕ) + 1) (s + b)
        simp only [R, Real.norm_eq_abs]
        rw [abs_of_nonneg (by positivity)]
        calc
          (taoSection7PascalSourcePMF b).toReal *
                taoSection7SourceFThreeFactor N xi (j : ℕ) s b *
              taoSection7PairSourceEnvelope N xi (k / 2)
                ((j : ℕ) + 1) (s + b) ≤
              (taoSection7PascalSourcePMF b).toReal * 1 * 1 := by
            gcongr
          _ = (taoSection7PascalSourcePMF b).toReal := by ring
      calc
        ‖∑' b : ℕ, T b‖ ≤ ∑' b : ℕ, ‖T b‖ :=
          norm_tsum_le_tsum_norm hT.norm
        _ ≤ ∑' b : ℕ, R b := by
          exact hT.norm.tsum_le_tsum (fun b => by
            simp only [T, R, norm_mul]
            exact mul_le_mul
              (norm_taoSection7PairFiberCharacterMass_le_sourceFactor
                N xi j s b)
              (hGih b)
              (norm_nonneg _)
              (mul_nonneg ENNReal.toReal_nonneg
                (taoSection7SourceFThreeFactor_nonneg
                  N xi (j : ℕ) s b))) hR
        _ = ∑' b : ℕ,
            (taoSection7PascalSourcePMF b).toReal *
              taoSection7SourceFThreeFactor N xi (j : ℕ) s b *
              taoSection7PairSourceEnvelope N xi (k / 2)
                ((j : ℕ) + 1) (s + b) := by rfl

/-- The characteristic function of the Syracuse offset, twisted by the total valuation:
`E [ exp (i θ · (a₁ + ⋯ + aₙ)) · e (- ξ · Xₙ / 3ⁿ) ]`. -/
noncomputable def twistedSChi (θ : ℝ) (n : ℕ) (xi : ZMod (3 ^ n)) : ℂ :=
  ∑' as : List ℕ+,
    ((geom2PNatListPMF n as).toReal : ℂ) *
      (twist θ (taoTupleWeight as) * taoSection7CharacterTerm n xi as)

/-- Tao's (7.5) for the twisted characteristic function, with the same right-hand side. -/
theorem norm_twistedSChi_le_pascalSource_expectation
    (θ : ℝ) (n : ℕ) (xi : ZMod (3 ^ n)) :
    ‖twistedSChi θ n xi‖ ≤
      ∑' bs : List ℕ,
        (taoSection7PascalSourceListPMF (n / 2) bs).toReal *
          taoSection7FactorProduct
            (taoSection7SourceFThreeFactor n xi) bs := by
  have hschi : twistedSChi θ n xi = twistExpectation θ n xi n 1 0 := by
    unfold twistedSChi twistExpectation
    apply tsum_congr
    intro as
    by_cases hlen : as.length = n
    · rw [taoSection7CharacterTerm_eq_pairExpansionFrom n xi as hlen]
    · rw [geom2PNatListPMF_apply_eq_zero_of_length_ne n as hlen]
      simp
  rw [hschi]
  simpa [taoSection7PairSourceEnvelope, taoSection7FactorProduct] using
    norm_twistExpectation_le_sourceEnvelope θ n xi n 1 0

open private taoSection7PascalExpectation_eq_sourceHistoryExpectation
  taoSection7SourceHistoryExpectation_le_holdListQFinite
  taoSection7HoldListRealizedQFiniteExpectation_eq_terminalApprox
  taoSection7RealizedHoldListQFinite
  from Erdos1135.Tao.Fourier.Section7SChiActualQ

/-- The second step of the development's `norm_taoSection7SChi_le_holdExpectation_sourceActualQ`,
stated on its own: it does not involve the characteristic function. The proof is that step's. -/
theorem sourceEnvelope_le_holdExpectation
    (n : ℕ) (xi : ZMod (3 ^ n))
    {epsilon : ℝ} (hepsilon0 : 0 ≤ epsilon) (hepsilon1 : epsilon ≤ 1) :
    (∑' bs : List ℕ,
        (taoSection7PascalSourceListPMF (n / 2) bs).toReal *
          taoSection7FactorProduct
            (taoSection7SourceFThreeFactor n xi) bs) ≤
      taoSection7HoldExpectationFull
        (taoSection7SourceActualQ n xi epsilon) := by
  by_cases hJ0 : n / 2 = 0
  · have hraw :
        (∑' bs : List ℕ,
          (taoSection7PascalSourceListPMF (n / 2) bs).toReal *
            taoSection7FactorProduct
              (taoSection7SourceFThreeFactor n xi) bs) = 1 := by
      rw [hJ0, tsum_eq_single ([] : List ℕ)]
      · simp [taoSection7PascalSourceListPMF,
          taoSection7FactorProduct, taoSection7FactorProductFrom]
      · intro bs hbs
        cases bs with
        | nil => exact (hbs rfl).elim
        | cons b bs =>
            simp [taoSection7PascalSourceListPMF]
    have hQ :
        taoSection7SourceActualQ n xi epsilon =
          fun _p : TaoSection7RenewalPoint => 1 := by
      funext p
      apply taoSection7SourceActualQ_eq_one_of_cutoff_lt hepsilon0
      rw [hJ0]
      exact p.j.property
    rw [hraw, hQ]
    unfold taoSection7HoldExpectationFull
    simpa using (le_of_eq taoSection7HoldPMF_tsum_toReal.symm)
  · have hJ : 0 < n / 2 := Nat.pos_of_ne_zero hJ0
    obtain ⟨K, hK⟩ := Nat.exists_eq_succ_of_ne_zero hJ0
    calc
      (∑' bs : List ℕ,
          (taoSection7PascalSourceListPMF (n / 2) bs).toReal *
            taoSection7FactorProduct
              (taoSection7SourceFThreeFactor n xi) bs) =
          ∑' xs : List (ℕ × List ℕ),
            (taoSection7HoldSourcePrefixListPMF (n / 2) xs).toReal *
              taoSection7FactorProduct
                (taoSection7SourceFThreeFactor n xi)
                (taoSection7RawPrefixOfHoldBlocks (n / 2) xs) :=
        taoSection7PascalExpectation_eq_sourceHistoryExpectation n xi
      _ ≤ ∑' hs : List TaoSection7RenewalPoint,
            (taoSection7HoldListPMF (n / 2) hs).toReal *
              taoSection7RealizedHoldListQFinite epsilon
                (taoSection7SourceActualW n xi epsilon) hs :=
        taoSection7SourceHistoryExpectation_le_holdListQFinite
          n xi hepsilon0 hepsilon1 hJ
      _ = taoSection7HoldExpectationFull
            (fun p =>
              taoSection7QFiniteTerminalOneApprox K epsilon
                (taoSection7SourceActualW n xi epsilon) p) := by
        rw [hK]
        exact taoSection7HoldListRealizedQFiniteExpectation_eq_terminalApprox
          hepsilon0 K (taoSection7SourceActualW n xi epsilon)
      _ = taoSection7HoldExpectationFull
            (taoSection7SourceActualQ n xi epsilon) := by
        unfold taoSection7HoldExpectationFull
        apply tsum_congr
        intro p
        rw [taoSection7SourceActualQ_eq_terminalOneApprox_of_le
          hepsilon0 p K (by
            calc
              n / 2 = K + 1 := hK
              _ ≤ (p.j : ℕ) + K := by
                simpa [Nat.add_comm] using
                  Nat.add_le_add_right p.j.property K)]

/-- At `θ = 0` the twisted sum is the development's characteristic function. -/
theorem twistedSChi_zero (n : ℕ) (xi : ZMod (3 ^ n)) :
    twistedSChi 0 n xi = taoSection7SChi n xi := by
  unfold twistedSChi taoSection7SChi twist
  apply tsum_congr
  intro as
  simp

end Tao

end Erdos1135

namespace Erdos1135.ND.PositiveDensity

open Tao

noncomputable section

attribute [local irreducible] explicitRenewal_fixed

open private threshold_data coefficient_cast numericalExponentGuard
  from Erdos1135.ND.PositiveDensity.ExplicitNumericalPrimitiveDecay

/-- The development's `explicitRenewal_primitive_of_monotonicity`, for the twisted sum. -/
theorem twisted_primitive_of_monotonicity
    {A C : ℕ} {epsilon : ℝ}
    (he0 : 0 ≤ epsilon) (he1 : epsilon ≤ 1)
    (hC : TaoSection7Prop78Threshold A epsilon C)
    (hmono : ∀ (n : ℕ) (xi : ZMod (3 ^ n)), zmodThreePrimitive n xi →
      ∀ m : ℕ, C ≤ m → m ≤ n / 2 →
        taoSection7SourceActualQmAtCutoff n A m xi epsilon ≤
          taoSection7SourceActualQmAtCutoff n A (m - 1) xi epsilon)
    (θ : ℝ) (n : ℕ) (hn : 1 ≤ n) (xi : ZMod (3 ^ n)) (hxi : zmodThreePrimitive n xi) :
    ‖twistedSChi θ n xi‖ ≤ (32 * (A : ℝ) * C) ^ A / (n : ℝ) ^ A := by
  have hpoint := explicitRenewal_pointwise_of_monotonicity he0 hC (hmono n xi hxi)
  have hH := taoSection7SourceActualQ_outer736_of_pointwise_decay
    (A := A) (D := (C : ℝ) ^ A) (by omega : 0 < n) he0 (by positivity) hpoint
  have hK : (C : ℝ) ^ A * (8 : ℝ) ^ A * taoSection7Geom4PolynomialMoment A ≤
      (32 * (A : ℝ) * C) ^ A := by
    calc
      _ ≤ (C : ℝ) ^ A * (8 : ℝ) ^ A * (4 * (A : ℝ)) ^ A :=
        mul_le_mul_of_nonneg_left (explicitRenewal_geom4_moment_pow A) (by positivity)
      _ = _ := by
        rw [← mul_pow, ← mul_pow]
        congr 1
        ring
  exact ((norm_twistedSChi_le_pascalSource_expectation θ n xi).trans
    (sourceEnvelope_le_holdExpectation n xi he0 he1)).trans
    (hH.trans (div_le_div_of_nonneg_right hK (by positivity)))

theorem twisted_fixedPrimitiveDecay {E : ℕ} (hE : 20 ≤ E)
    (L : ℕ)
    (hmass : ∀ start s,
      (1 / 2 : ℝ) ≤
        ((Tao.TaoSection7Lemma77.lemma77CanonicalFirstPassageEndpointPMF start s).toOuterMeasure
          (Tao.TaoSection7Lemma77.lemma77CanonicalLocalizedEndpointEvent s L)).toReal)
    (hcollar : taoSection7Case2HorizontalCollar L ^ 2 + (L : ℝ) ^ 2 ≤
      taoSection7TriangleSeparation (explicitRenewalEpsilon E) ^ 2)
    (θ : ℝ) (n : ℕ) (hn : 1 ≤ n) (xi : ZMod (3 ^ n)) (hxi : zmodThreePrimitive n xi) :
    ‖twistedSChi θ n xi‖ ≤
      (explicitRenewalPrimitiveCoefficientAt hE L : ℝ) / (n : ℝ) ^ 6409 := by
  let scalar := explicitRenewal_scalar hE
  let fixed := explicitRenewal_fixed hE
  let S0 := 2 ^ 34 * (fixed.Pmax + 1)
  have hC := threshold_data fixed S0 L
  have hmono := explicitRenewal_monotonicity (by norm_num : 1 ≤ (6409 : ℕ))
    fixed S0 (explicitRenewal_canonicalEStar hE) L hmass hcollar
  have h := twisted_primitive_of_monotonicity scalar.epsilon_pos.le
    (scalar.epsilon_le_one_hundredth.trans (by norm_num)) hC hmono θ n hn xi hxi
  delta explicitRenewalPrimitiveCoefficientAt
  exact (congrArg (fun K : ℝ => ‖twistedSChi θ n xi‖ ≤ K / (n : ℝ) ^ 6409)
    (coefficient_cast 6409 (explicitRenewalMonotonicityThreshold fixed S0 L))).mpr h

/-- **Twisted Fourier decay.** For every real `θ`, every `n ≥ 1` and every frequency `ξ` modulo
`3 ^ n` that is not a multiple of 3, the characteristic function of the Syracuse offset twisted by
`exp (i θ · total valuation)` is at most `C / n ^ 6409`, with the development's own constant `C`,
which does not depend on `θ`. -/
theorem twisted_numericalPrimitiveDecay
    (θ : ℝ) (n : ℕ) (hn : 1 ≤ n) (xi : ZMod (3 ^ n)) (hxi : zmodThreePrimitive n xi) :
    ‖twistedSChi θ n xi‖ ≤
      (explicitRenewalPrimitiveCoefficient : ℝ) / (n : ℝ) ^ 6409 := by
  delta explicitRenewalPrimitiveCoefficient
  exact twisted_fixedPrimitiveDecay numericalExponentGuard (2 ^ 80)
    explicitRenewal_numericalLocalizedMass explicitRenewal_numericalCollar θ n hn xi hxi

end

end Erdos1135.ND.PositiveDensity
