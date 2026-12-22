# Twisted Fourier decay for the Syracuse offset (ledger Section 36, item 21)

`Twisted.lean` is not part of `CollatzCore` and does not build on its own. It imports the Lean
development of L. Mazur's fixed-target paper (two source archives from proofatlas.ai, Apache-2.0;
see Section 36, item 18 of `OPEN_BARRIER.md` for hashes and how it was built here), on Lean
4.30.0-rc2 with that development's pinned Mathlib.

To check it: build that development (`lake build CollatzPredecessorDensity`), then from its root run

    lake env lean /path/to/Twisted.lean

Peak memory here was 0.62 GB. Do not run a whole-project kernel replay on a 16 GB machine.

What it proves, for every real `θ`, every `n ≥ 1` and every frequency `ξ` modulo `3 ^ n` that is not
a multiple of 3:

- `norm_twistedSChi_le_pascalSource_expectation`: the characteristic function of the Syracuse
  offset, multiplied by `exp (i θ · total valuation)`, has the same bound as in Tao's (7.5)
  (ledger Lemma 36.2).
- `twisted_numericalPrimitiveDecay`: it is at most `C / n ^ 6409`, with the development's constant,
  independent of `θ`.
- `twistedSChi_zero`: at `θ = 0` it is the development's `taoSection7SChi`.

Three proofs follow the development's untwisted proofs line by line, and one (62 lines, the step
from the envelope to the renewal expectation) is that development's text restated as a separate
lemma. Private lemmas of the development are used through `open private`.

# Joint fine-scale mixing at exponent 6 (ledger Section 36, Proposition 36.3)

Seven more files, checked on 2026-12-11 against the same development: `JointTail.lean`,
`JointSlice.lean`, `JointCore.lean`, `JointAdjacent.lean`, `JointTelescope.lean`,
`JointConvolution.lean`, `JointMixing.lean` (1,642 lines; each imports the one before, and
`JointTail.lean` imports `Twisted.lean`). Each is a module `TwistedDecay.<Name>` rooted at this
folder's parent. To check them, compile them in that order from the development's root with that
folder on the path, for example

    lake env zsh -c 'LEAN_PATH="$LEAN_PATH:<olean dir>" lean --root=<topology-lab/lean> \
      -o <olean dir>/TwistedDecay/<Name>.olean <topology-lab/lean>/TwistedDecay/<Name>.lean'

Peak memory per file was 0.62 GB; every file exited 0, with no `sorry`, no new axiom and no
`open private`.

**What is proved** (`JointMixing.lean`). `jointLaw n` is the law of (Syracuse offset mod `3 ^ n`,
total valuation `a₁ + ⋯ + aₙ`), a PMF on `ZMod (3 ^ n) × ℕ`, pushed forward from the development's
`geom2PNatListPMF n` (independent letters, `P (aᵢ = j) = 2 ^ (-j)`) by
`(taoSection7OffsetZMod n, taoTupleWeight)`. `jointSlice n a` is its slice at total `a`, and
`taoZModPowOscillation m n` is the development's oscillation at scale `3 ^ m`. Then

- `joint_fineScaleMixing_six`: for `1 ≤ m ≤ n` and every finite set `s` of totals,
  `∑_{a ∈ s} Osc_{m,n} (jointSlice n a) ≤ jointMixingCoefficient / m ^ 6`;
- `joint_summable`, `joint_fineScaleMixing_six_tsum`: the sum over all totals converges, with the
  same bound;
- `jointMixingCoefficient = 2 · C · 20 ^ 6409 + 4 + 2 ^ 481`, where `C` is the development's
  `explicitRenewalPrimitiveCoefficient` (`jointMixingCoefficient_eq`).

`#print axioms` on both main theorems gives `propext`, `Classical.choice`, `Quot.sound`. The only
Fourier input is `twisted_numericalPrimitiveDecay`.

**How the proof runs.** The proof follows the development's Section 6. Where it differs:

- `JointTail.lean`: the tail law is restricted to `tail total ≡ c (mod M)`. Its DFT is the average
  over `s < M` of `exp (-2πi s c / M)` times `twistedSChi (2π s / M)`, so it has the twisted bound,
  uniformly in `M` and `c`. This is a finite character sum; no integral in `θ` is needed.
- `JointSlice.lean`: a slice of Tao's `(k, l)` cut by `total ≡ c (mod M)` is the development's head
  mass convolved with that tail mass. The head total is `l` on the gate, so the cut falls on the tail.
- `JointCore.lean`: one slice is at most `C · 20 ^ 6409 / n ^ 12`. It uses the development's
  collision lemma and head bounds unchanged. The development's own bound, written as `/ n ^ 9`, is
  really `/ n ^ 3209`.
- `JointAdjacent.lean`: the case `n = m + 1 ≥ 2 ^ 80`. Here every relevant frequency is primitive,
  so no conductor reduction is needed. Each total `a < n ^ 2` is cut into Tao's slices and the
  residue `a mod n ^ 2`. On Tao's global typical event the total is below `n ^ 2`, so there the
  residue and the exact total agree; the rest has at most twice the development's failure mass.
  There are at most `2 n ^ 4` slices, which gives `(2 C 20 ^ 6409 + 4) / n ^ 7`.
- `JointTelescope.lean`, `JointConvolution.lean`: Step 0 of ledger item 15. First, telescoping over
  levels. Second, the level-`j` law inside longer words is a mixture over the suffix of the
  length-`j` slices shifted in the total. The oscillation of a mixture is at most the mixture of the
  oscillations.

The development's statements of Tao's Lemma 2.2 (the failure mass), Corollary 6.3 (the head L²
bound) and the Fourier decay are used as that development proves them; nothing here re-derives them.
This is a statement about the Syracuse random variable; it does not prove the Collatz conjecture.

# From the joint law to the linear count (ledger Section 36, item 24)

`AtomsBridge.lean` joins the files above with the lab's own `CollatzCore` files.

- `SliceLower c d0` is one inequality about `jointSlice`: for `d ≥ d0`, `(A - 2 d) ^ 2 ≤ d` and a
  unit `y` modulo `3 ^ d`, `jointSlice d A y ≥ c / (3 ^ d * (√d + 1))`. It is the statement of
  Theorem 36.6. **It is not proved.**
- `two_pow_mul_offsetPrefix_reverse`: the development's offset of a reversed word, times
  `2 ^ total`, is the integer offset `Bv` of `CollatzCore/Atoms.lean`, in every modulus `3 ^ N`.
- `exists_words_of_jointSlice`: `jointSlice d A y` is `2 ^ (-A)` times a number of words.
- `atomCount_of_sliceLower : SliceLower c d0 → AtomCount (c / 2) d0`.
- `linearCount_of_sliceLower : 0 < c → SliceLower c d0 → LinearCount (c / 2 / 88) (22 * 2 ^ d0)`,
  the statement of Theorem 36.7.

`CentralBinom.lean` needs only Mathlib. It has the binomial bounds that the missing link uses:
`C(2n, n) ^ 2 * (3 n + 1) ≤ 16 ^ n ≤ 4 n * C(2n, n) ^ 2`, `C(n, k) ^ 2 * (n + 1) ≤ 4 ^ n`,
`4 ^ n ≤ C(n, n / 2) ^ 2 * (2 n + 2)`, and `C(n, k) ≥ e ^ (-2 J) * C(n, n / 2)` when
`(n - 2 k) ^ 2 ≤ J n`, `k ≤ n / 2`, `n ≥ 16 J`.

**How to compile.** `AtomsBridge.lean` imports `CollatzCore.FromAtoms`, so the `CollatzCore`
files must first be compiled under the development's toolchain. From the root of the built
development, with `O1` an output folder for `CollatzCore` and `O2` the output folder of the files
above, compile in this order `Basic`, `Basins`, `Siblings`, `Reciprocals`, `Atoms`,
`Predecessors`, `Counting`, `FromAtoms`, `Assumptions`:

```
lake env zsh -c 'LEAN_PATH="$LEAN_PATH:O1" lean --root=<topology-lab>/lean/CollatzCore \
  -o O1/CollatzCore/<Name>.olean <topology-lab>/lean/CollatzCore/CollatzCore/<Name>.lean'
```

and then

```
lake env zsh -c 'LEAN_PATH="$LEAN_PATH:O2:O1" lean --root=<topology-lab>/lean \
  -o O2/TwistedDecay/AtomsBridge.olean <topology-lab>/lean/TwistedDecay/AtomsBridge.lean'
```

Each job stayed near 1 GB here. `#print axioms` on `atomCount_of_sliceLower`,
`linearCount_of_sliceLower` and the binomial lemmas gives `propext`, `Classical.choice`,
`Quot.sound`.

**Not done.** `∃ c > 0, ∃ d0, SliceLower c d0` is not derived from `joint_fineScaleMixing_six`:
Lemma 36.4, Proposition 36.5 and Theorem 36.6 of the ledger are not formalised. Until they are,
Theorems 36.6 and 36.7 are not machine-checked. Nothing here proves the Collatz conjecture.

`TwoGenerates.lean` (Mathlib only): `2` generates the units of `ZMod (3 ^ k)`
(`orderOf_two`, `exists_two_pow_eq_pos`, `exists_inv_two_pow_eq`). Compile it like
`CentralBinom.lean`. Not used by another file yet.

`SliceConsequences.lean` (imports `AtomsBridge.lean` and `CollatzCore/CycleReciprocals.lean`, the latter compiled under this toolchain like the other `CollatzCore` files): with `SliceLower c d0` as the only hypothesis, every finite set of odd periodic points of `T` has reciprocal sum at most `17 / (2 * (c / 2 / 88))` (`recip_sum_periodic_of_sliceLower`), and the sum of `A log 2 - L log 3` over a finite family of disjoint cycles is at most `(17 / (2 * (c / 2 / 88)) - 1) / 3` (`cycles_log_sum_of_sliceLower`). Compile it like `AtomsBridge.lean`; standard axioms only. `SliceLower` is not proved in it.

## The slice lower bound and the linear count (`Slice*.lean`)

Eight modules on top of `JointMixing.lean` (ledger Section 36). There is no `sorry`, `axiom` or
`native_decide` in them. Each was compiled on its own under `capped_run.py 5`, with exit 0 and a
peak of at most 1.03 GB.

- `SliceCore`: gated masses, the head/tail decomposition, the transport `hit`, and the mixture over
  a free suffix.
- `SliceCount`: the counting lemma (36.4).
- `SliceBlocks`: blocks, typical heads, offset bounds and the union bound.
- `SliceTotal`: the exact law of the total, its smoothing, and the binomial lower bound (uses
  `CentralBinom`).
- `SliceStage`: the one-stage inequalities.
- `SliceTele`: the stage errors, `eN ≤ KJ/N²`, and the telescoping.
- `SliceMain`: Proposition 36.5 (d), as `main_lower`.
- `SliceLower`: the final results:
  - `sliceLower_exists : ∃ c : ℚ, 0 < c ∧ ∃ d0 : ℕ, SliceLower (c : ℝ) d0`;
  - `linearCount_exists : ∃ (c : ℚ) (C : ℕ), 0 < c ∧ Collatz.LinearCount c C`, through
    `linearCount_of_sliceLower`.

  `#print axioms` on both gives `[propext, Classical.choice, Quot.sound]`.

Parameters (simpler than the ledger's):

- Block `j` has length `J + j`, and block `N` starts at `dpos J N`.
- Window: `|wt − 2·len| ≤ len/5`, so a block fails with probability at most `2·exp(−b/800)`.
- `J` comes from `exists_J_good`, so typical heads have probability at least 1/2.
- Stage `N ≥ 44` uses:
  - coarse level `k = J+N`;
  - fine level `q = (J+N) + (J+N+1)`;
  - `B0 = 44·3^{dpos J 44} + 2`;
  - `aMin = ⌈9·dpos/5⌉`.
- Error constant: `KJ = 5(B0+1)(jointMixingCoefficient + 1440·800⁶)`.
- `N0 > 4KJ/c0` with `c0 = e^{−16}/20`, and `Q = dpos J (N0+1)`.
- Heavy-total cut: `R = 66Q`.
- The last letter uses `TwoGenerates.exists_inv_two_pow_eq`. The letter is `v ≤ 2·3^Q`, so the
  constant is `c < 3·(c0/2)/2^{2·3^Q}`.

The constants are not made explicit. Nothing here concerns the Collatz conjecture itself; the
result is the linear lower count of `Collatz.LinearCount`.

`SliceCore`, `SliceCount`, `SliceBlocks`, `SliceTotal`, `SliceStage`, `SliceTele`, `SliceMain`, `SliceLower` (written by a separate session; compiled from source in this order and axiom-checked independently): `sliceLower_exists` and `linearCount_exists`, the statement of ledger Theorem 36.7 with no hypothesis, relative to the development. `Unconditional.lean`: the reciprocal and cycle bounds of `CollatzCore` without hypothesis. `ThinTails.lean`: Hypothesis O (an assumption, not proved) gives one bound `M0`, not explicit, below which every orbit merges (`finitely_many_classes_of_thinTails`); with `collatz_of_merges_and_check` (no hypothesis) the conjecture is then the check up to `M0`. Compile them after `AtomsBridge.lean`, `TwoGenerates.lean` and the `CollatzCore` files `CycleLength`, `CycleReciprocals`, `Assumptions`, with the same command; each needs about 1 GB.
