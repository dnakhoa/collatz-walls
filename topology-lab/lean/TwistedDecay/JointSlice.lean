import TwistedDecay.JointTail

/-!
# A fixed slice with the total fixed modulo `M`

Written outside the downloaded development (L. Mazur's Lean sources, Apache-2.0), which it imports.

The development's fixed slice (`taoSection6GatedSourceSubmass`) is the law of the offset on the
words whose head (first `k + 1` letters) passes Tao's gate with total `l`. Here the slice is cut
further by `total ≡ c (mod M)`. Because the head total is `l` on the gate, the extra condition is a
condition on the tail alone (`tail total ≡ c - l`), so the slice is still the convolution of the
development's head mass with a tail mass, now `jointTailMass`. The proofs follow the development's
`GatedSourceConvolution.lean` and `OptionHeadTailConvolution.lean`, with the tail law replaced by an
`Option`-valued law.
-/

open scoped BigOperators

namespace Erdos1135

namespace Tao

noncomputable section

/-! ### Convolution with an `Option`-valued tail -/

noncomputable def jointOptKernel {N : ℕ} [NeZero N] (tau : PMF (Option (ZMod N))) :
    Option (ZMod N) → PMF (Option (ZMod N))
  | none => PMF.pure none
  | some y => tau.map (Option.map (fun z => y + z))

noncomputable def jointOptHeadTail {N : ℕ} [NeZero N]
    (h : PMF (Option (ZMod N))) (tau : PMF (Option (ZMod N))) : PMF (Option (ZMod N)) :=
  h.bind (jointOptKernel tau)

theorem jointOptKernel_apply_some {N : ℕ} [NeZero N] (tau : PMF (Option (ZMod N)))
    (x y : ZMod N) :
    jointOptKernel tau (some y) (some x) = tau (some (x - y)) := by
  classical
  show (tau.map (Option.map (fun z => y + z))) (some x) = tau (some (x - y))
  rw [PMF.map_apply]
  rw [tsum_eq_single (some (x - y))]
  · simp
  · intro o ho
    have hne : some x ≠ Option.map (fun z => y + z) o := by
      cases o with
      | none => simp
      | some z =>
          intro h
          apply ho
          have h' : x = y + z := Option.some.inj h
          rw [h']
          simp
    simp [hne]

theorem jointOptHeadTail_apply_some_toReal {N : ℕ} [NeZero N]
    (h : PMF (Option (ZMod N))) (tau : PMF (Option (ZMod N))) (x : ZMod N) :
    (jointOptHeadTail h tau (some x)).toReal =
      taoZModRawConvolution (fun y => (h (some y)).toReal)
        (fun z => (tau (some z)).toReal) x := by
  unfold jointOptHeadTail taoZModRawConvolution
  rw [PMF.bind_apply, tsum_fintype, Fintype.sum_option]
  have hnone : jointOptKernel tau none (some x) = 0 := by
    show (PMF.pure none : PMF (Option (ZMod N))) (some x) = 0
    simp
  rw [hnone, mul_zero, zero_add]
  rw [ENNReal.toReal_sum]
  · apply Finset.sum_congr rfl
    intro y _
    rw [jointOptKernel_apply_some, ENNReal.toReal_mul]
  · intro y _
    exact ENNReal.mul_ne_top (h.apply_ne_top _) (PMF.apply_ne_top _ _)

/-! ### The slice -/

/-- Tao's gate on the head, and the total `≡ c (mod M)`. -/
def jointSliceGate (CA : ℝ) (T k l M : ℕ) (c : ℤ) (full : List ℕ+) : Prop :=
  taoSection6HeadGate CA (T + (k + 1)) k l (full.take (k + 1)) ∧
    (M : ℤ) ∣ (taoTupleWeight full : ℤ) - c

/-- The law of the offset on the slice. -/
noncomputable def jointSliceMass (CA : ℝ) (T k l M : ℕ) (c : ℤ)
    (x : ZMod (3 ^ (T + (k + 1)))) : ℝ :=
  taoGatedSubmass (geom2PNatListPMF (T + (k + 1))) (jointSliceGate CA T k l M c)
    (taoSection7OffsetZMod (T + (k + 1))) x

noncomputable def jointTailOptPMF (k T l M : ℕ) (c : ℤ) :
    PMF (Option (ZMod (3 ^ (T + (k + 1))))) :=
  taoGatedOptionPMF (geom2PNatListPMF T) (jointTailGate M c)
    (fun tail => taoSection6AmbientTailEmbed (k + 1) T l (taoSection7OffsetZMod T tail))

noncomputable def jointPairKey (CA : ℝ) (T k l M : ℕ) (c : ℤ)
    (pair : List ℕ+ × List ℕ+) : Option (ZMod (3 ^ (T + (k + 1)))) := by
  classical
  exact
    if taoSection6HeadGate CA (T + (k + 1)) k l pair.1 ∧
        jointTailGate M (c - l) pair.2 then
      some (taoCor63SourceOffsetZMod (T + (k + 1)) l pair.1 +
        taoSection6AmbientTailEmbed (k + 1) T l (taoSection7OffsetZMod T pair.2))
    else none

theorem jointSliceKey_eq_pairKey (CA : ℝ) (T k l M : ℕ) (c : ℤ) (full : List ℕ+) :
    taoGatedOptionKey (jointSliceGate CA T k l M c) (taoSection7OffsetZMod (T + (k + 1))) full =
      jointPairKey CA T k l M c (full.take (k + 1), full.drop (k + 1)) := by
  classical
  unfold taoGatedOptionKey jointPairKey
  by_cases hgate : taoSection6HeadGate CA (T + (k + 1)) k l (full.take (k + 1))
  · have hheadLength := taoSection6HeadGate_length hgate
    have hweight := taoSection6HeadGate_weight hgate
    have htot : taoTupleWeight full = l + taoTupleWeight (full.drop (k + 1)) := by
      conv_lhs => rw [← List.take_append_drop (k + 1) full]
      rw [taoTupleWeight_append, hweight]
    have hiff : ((M : ℤ) ∣ (taoTupleWeight full : ℤ) - c) ↔
        jointTailGate M (c - l) (full.drop (k + 1)) := by
      unfold jointTailGate
      rw [htot]
      push_cast
      constructor <;> intro h <;> convert h using 1 <;> ring
    by_cases hd : (M : ℤ) ∣ (taoTupleWeight full : ℤ) - c
    · have hg : jointSliceGate CA T k l M c full := ⟨hgate, hd⟩
      have hg' : taoSection6HeadGate CA (T + (k + 1)) k l (full.take (k + 1)) ∧
          jointTailGate M (c - l) (full.drop (k + 1)) := ⟨hgate, hiff.mp hd⟩
      rw [if_pos hg, if_pos hg']
      congr 1
      calc
        taoSection7OffsetZMod (T + (k + 1)) full =
            taoSection7OffsetZMod (T + (k + 1)) (full.take (k + 1) ++ full.drop (k + 1)) := by
              rw [List.take_append_drop]
        _ = taoSection7OffsetPrefix (T + (k + 1)) (k + 1) (full.take (k + 1)) +
            taoSection6AmbientTailEmbed (k + 1) T l
              (taoSection7OffsetZMod T (full.drop (k + 1))) :=
          taoSection6OffsetZMod_append_eq_head_add_ambientTail
            (k + 1) T l (full.take (k + 1)) (full.drop (k + 1)) hheadLength hweight
        _ = _ := by
          rw [taoSection7OffsetPrefix_eq_taoCor63SourceOffsetZMod
            (T + (k + 1)) (k + 1) l (full.take (k + 1)) hheadLength hweight]
    · have hg : ¬ jointSliceGate CA T k l M c full := fun h => hd h.2
      have hg' : ¬ (taoSection6HeadGate CA (T + (k + 1)) k l (full.take (k + 1)) ∧
          jointTailGate M (c - l) (full.drop (k + 1))) := fun h => hd (hiff.mpr h.2)
      rw [if_neg hg, if_neg hg']
  · have hg : ¬ jointSliceGate CA T k l M c full := fun h => hgate h.1
    have hg' : ¬ (taoSection6HeadGate CA (T + (k + 1)) k l (full.take (k + 1)) ∧
        jointTailGate M (c - l) (full.drop (k + 1))) := fun h => hgate h.1
    rw [if_neg hg, if_neg hg']

theorem jointSlicePMF_eq_splitPairMap (CA : ℝ) (T k l M : ℕ) (c : ℤ) :
    taoGatedOptionPMF (geom2PNatListPMF (T + (k + 1))) (jointSliceGate CA T k l M c)
        (taoSection7OffsetZMod (T + (k + 1))) =
      ((geom2PNatListPMF (k + 1)).bind fun head =>
        (geom2PNatListPMF T).map fun tail => (head, tail)).map
          (jointPairKey CA T k l M c) := by
  unfold taoGatedOptionPMF
  have hkey : taoGatedOptionKey (jointSliceGate CA T k l M c)
      (taoSection7OffsetZMod (T + (k + 1))) =
        jointPairKey CA T k l M c ∘ fun full => (full.take (k + 1), full.drop (k + 1)) := by
    funext full
    exact jointSliceKey_eq_pairKey CA T k l M c full
  rw [hkey, ← PMF.map_comp]
  have hsplit :
      (geom2PNatListPMF (T + (k + 1))).map (fun full => (full.take (k + 1), full.drop (k + 1))) =
        (geom2PNatListPMF (k + 1)).bind fun head =>
          (geom2PNatListPMF T).map fun tail => (head, tail) := by
    simpa [Nat.add_comm] using geom2PNatListPMF_map_take_drop_eq (k + 1) T
  rw [hsplit]

theorem jointPairKey_map_eq_kernel (CA : ℝ) (T k l M : ℕ) (c : ℤ) (head : List ℕ+) :
    (geom2PNatListPMF T).map (fun tail => jointPairKey CA T k l M c (head, tail)) =
      jointOptKernel (jointTailOptPMF k T l M (c - l))
        (taoGatedOptionKey (taoSection6HeadGate CA (T + (k + 1)) k l)
          (taoCor63SourceOffsetZMod (T + (k + 1)) l) head) := by
  classical
  by_cases hgate : taoSection6HeadGate CA (T + (k + 1)) k l head
  · have hk : taoGatedOptionKey (taoSection6HeadGate CA (T + (k + 1)) k l)
        (taoCor63SourceOffsetZMod (T + (k + 1)) l) head =
          some (taoCor63SourceOffsetZMod (T + (k + 1)) l head) := by
      simp [taoGatedOptionKey, hgate]
    rw [hk]
    show _ = (jointTailOptPMF k T l M (c - l)).map _
    unfold jointTailOptPMF taoGatedOptionPMF
    rw [PMF.map_comp]
    congr 1
    funext tail
    unfold jointPairKey taoGatedOptionKey
    by_cases ht : jointTailGate M (c - l) tail
    · simp [hgate, ht]
    · simp [hgate, ht]
  · have hk : taoGatedOptionKey (taoSection6HeadGate CA (T + (k + 1)) k l)
        (taoCor63SourceOffsetZMod (T + (k + 1)) l) head = none := by
      simp [taoGatedOptionKey, hgate]
    rw [hk]
    have hconst : (fun tail => jointPairKey CA T k l M c (head, tail)) = fun _ => none := by
      funext tail
      unfold jointPairKey
      simp [hgate]
    rw [hconst]
    exact PMF.map_const (geom2PNatListPMF T) none

theorem jointSlicePMF_eq_headTail (CA : ℝ) (T k l M : ℕ) (c : ℤ) :
    taoGatedOptionPMF (geom2PNatListPMF (T + (k + 1))) (jointSliceGate CA T k l M c)
        (taoSection7OffsetZMod (T + (k + 1))) =
      jointOptHeadTail (taoSection6HeadOptionPMF CA (T + (k + 1)) k l)
        (jointTailOptPMF k T l M (c - l)) := by
  rw [jointSlicePMF_eq_splitPairMap, PMF.map_bind]
  unfold jointOptHeadTail taoSection6HeadOptionPMF taoGatedOptionPMF
  rw [PMF.bind_map]
  apply congrArg (PMF.bind (geom2PNatListPMF (k + 1)))
  funext head
  rw [PMF.map_comp]
  exact jointPairKey_map_eq_kernel CA T k l M c head

/-- **The slice is a convolution**: the development's head mass with the restricted tail mass. -/
theorem jointSliceMass_eq_rawConvolution (CA : ℝ) (T k l M : ℕ) (c : ℤ)
    (x : ZMod (3 ^ (T + (k + 1)))) :
    jointSliceMass CA T k l M c x =
      taoZModRawConvolution (taoSection6HeadSubmass CA (T + (k + 1)) k l)
        (jointTailMass k T l M (c - l)) x := by
  unfold jointSliceMass taoGatedSubmass
  rw [jointSlicePMF_eq_headTail, jointOptHeadTail_apply_some_toReal]
  rfl

end

end Tao

end Erdos1135
