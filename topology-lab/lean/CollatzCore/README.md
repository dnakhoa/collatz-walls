# CollatzCore

Machine-checked lemmas for the topology-lab ledger (Lean 4 with Mathlib). Nothing here bears on
whether the Collatz conjecture is true.

- `CollatzCore/Basic.lean`: the address identity, Terras periodicity and bijection, the forced
  bit, "ballot implies no return", Collatz implies the Global Carry, and `-1` as a ballot point
  over the integers.
- `CollatzCore/Ballot.lean`: the cycle lemma and the counting recursion
  `K * |S_K| = sum_{k=1..K} N_k * |S_{K-k}|` for ballot words, proved by a bijection, with its
  form for the integers below `2 ^ K`.
- `CollatzCore/Labels.lean`: uniqueness of labels, the two gap lemmas of the chain argument, and
  "an abc-type bound implies an extent bound" (the abc-type bound is a hypothesis, stated for the one triple in hand: `AbcAt`; a bound with one error factor for all triples would be false).

Build with `lake exe cache get` and then `lake build`.

## `CollatzCore/Chain.lean`

The induction behind the Claim in Step 3 of the proof of Theorem B. On a finite weighted sample space, if the weight of "step `ν` is the `r`-th exit, it is bad, and the exits numbered in `R` are bad" is at most `q` times the weight of the same event without "it is bad", then the exits numbered in any finite set `R` are all bad with weight at most `q ^ |R|` (`allBad_le`). The one-step inequality is a hypothesis; its derivation from the prefix lemma is not formalised.

## `CollatzCore/Prefix.lean`

Deterministic steps of the monotonicity lemma of the ledger's Section 29. `Ballot.delete_false_take`: deleting one even letter from a word keeps every ballot prefix ballot (the weight of the even letter is non-positive and minimal). `tail_ratio`: for non-negative `p` and a non-negative non-increasing `ψ`, the `p`-weighted mean of `ψ` over `[b, N)` is at most its mean over `[a, N)` when `a ≤ b`, in cross-multiplied form. The coupling and the conditional-law step of the lemma are not formalised.

## `CollatzCore/Block.lean`

The block equation `3^k (x + 1) = 2^(k + r) x' + 2^k` from the two defining relations of a block (`block_eq`), its telescoped forms for two and three blocks (`two_blocks`, `three_blocks`), and the size bounds `block_size`, `block_lt`, `two_blocks_lt`. These are the identities behind the two- and three-block cycle lemmas; the enumeration that those lemmas rest on is not formalised.

## `CollatzCore/Basins.lean`

`Reaches a b`: `b` is on the forward orbit of `a`. `basins_disjoint`: if `a` does not reach `1`, nothing that reaches `a` reaches `1`. `count_le`: the integers below `x` reaching `a` and those reaching `1` number at most `x + 1` together. `collatz_of_counts`: if for every positive `a` the two counts exceed `x + 1` for some `x`, every positive integer reaches `1`. `exists_iterate_not_three_dvd`: every positive orbit contains an integer not divisible by 3. `collatz_of_counts_units`: the same conclusion from the counting hypothesis for `a` not divisible by 3 only, which is what the two density statements of the ledger supply. The hypothesis is not known to hold.

`antichain_count_le`, `antichain_recip_le` (ledger Section 36, item 14): for a finite set none of whose elements reaches another, the counts of integers up to `x` reaching its elements add up to at most `x + 1`; so lower bounds `c * x / a` for the counts bound the sum of `c * x / a`. The lower bounds themselves are not in Lean.

## `CollatzCore/Lock.lean`

Class locks in the backward tree (ledger Section 33). `child_rel`, `child_classes`, `not_both_thin`: the two principal children of a class-5 node are `c` and `2c + 1`, with classes `(2,5)`, `(5,2)` or `(8,8)` modulo 9, never both 5. `chain_class`: the classes cycle `5, 2, 8` along `m → 4m`. `digit_shift`: the congruence `x + t * (3 * 2 ^ J) ≡ x ± 3t` modulo 9, by the parity of `J`. `node_shift`, `node_class_shift`: for a node `3 ^ d * x = 2 ^ J * a - C`, changing the root `a` by `t * 3 ^ (d + 1)` along the same path moves the node by `3 * 2 ^ J * t`, hence its class modulo 9 by `±3t`. That the path to depth `d` depends only on the root modulo `3 ^ (d + 1)` is not formalised. Arithmetic for the ledger's Section 34: `child_hits` (the residue whose child lands in a prescribed class), `diag_coeff` (the diagonal term of the second moment has coefficient 1), `cross_const` (the constant `2/7`), `mean_coeff` (the transfer operator preserves the mean). For the ledger's Section 34, Proposition 34.E and item 9: `sibling_step`, `sibling_iterate` (`3 S^k(x) + 1 = 4^k (3x + 1)` for `S x = 4x + 1`), `sibling_compose` (undoing a step with `a = b + 2k` halvings after one with `b` is `S^k`), `sibling_coeff` (the coefficient sum), `pole_fixed`, `lift_values`, `lift_mean`, `lift_sq`, `heavy_lift`. These are arithmetic only; no measure theory is formalised.

## `CollatzCore/Interp.lean`

The two abstract steps of the ledger's Section 32. `le_iterate_of_le`: if `c ≤ G c` for a monotone `G`, then `c ≤ G^[D] c` for every `D`. `sum_rpow_interp`: for non-negative weights and `0 < t < 1`, `0 ≤ s`, `∑ w^(t + (1-t)s) ≤ (∑ w)^t * (∑ w^s)^(1-t)` (Mathlib's Hölder inequality with exponents `1/t` and `1/(1-t)`). `plain_sum_lower`: the form used, a lower bound for `∑ w` from a lower bound for the middle sum and an upper bound for `∑ w^s`. The backward tree, its sums and the bound for `∑ w^s` are not formalised. `chain_sub_le` and `cert_sound`: the soundness step of the integer certificate for `rho_k` (ledger Section 32, item 9). On a finite set with any self-map `σ`, `4 H ≤ S4 + H ∘ σ` and `p C ≤ 2^20 H` give `(p / 2^20) C ≤ g` for the solution of `g = S4 / 4 + g ∘ σ / 4`. The operator, its growth factor and the link to Tao's constant are not formalised.

## `CollatzCore/Atoms.lean`

Three steps used in the ledger's Section 35. `Collatz.Atoms.Bv_injective`: for words of positive integers of a fixed length and a fixed total, the integer offset `B` (given from the last letter by `Bv (a :: l) = 2^a * Bv l + 3^(length l)`) determines the word. `Collatz.Atoms.card_class_le`: a set of integers in one residue class modulo `M` inside an interval of length `len` has at most `len / M + 1` elements. `Collatz.Tree.feasible_of_tree`: for a superadditive, positivity-preserving `G` on vectors with `G^[D] 1 ≥ 1` (`D ≥ 1`) and `G x = L (G x) + s x` with `s` monotone, the vector `c = G (∑_{i<D} G^[i] 1)` satisfies `c ≥ 1` and `c ≤ L c + s c` (the lattice step of the tree criterion). Not formalised: the transport identities, the residue-counting lemma as a whole, the block construction, Tao's mixing proposition, and the passage from tree paths to Syracuse words.

## CollatzCore/Predecessors.lean

Ledger Section 36, Lemma 36.1: valuation words and predecessors. `Chain n vs a` says that odd steps with
valuations `vs` (in the order of the orbit) lead from `n` to `a` through odd numbers, an odd step being
`3 * n + 1 = 2 ^ v * m` with `m` odd.

- `chain_eq`: a chain satisfies `3 ^ vs.length * n + Bv vs = 2 ^ vs.sum * a`.
- `chain_of_eq`: for positive valuations and odd `a`, that equation gives the chain (every division is exact
  and every intermediate value is odd).
- `chain_iff`: the two together.

- `Siblings.lean` (ledger Section 36, item 20): `Sib`, `Sib.iterate`, `Sib.iterate_last`, `sib_injective`, `sib_not_reaches`, `sib_count_le`. The siblings (`3 * z + 1 = 4 ^ e * (3 * x + 1)`) of the odd points of an orbit without repetition are pairwise different and none reaches another, so the sets of integers reaching them are disjoint. General form for a set closed under `T`: `sib_injective_of_invariant`, `sib_not_reaches_of_invariant`, `sib_count_le_of_invariant`; for the set `Per` of all periodic points, `three_mul_add_one_not_per` and `sib_count_le_periodic`. The lower bound for those sets (Theorem 36.7) is not in Lean.
- `CycleLength.lean` (ledger Section 36, item 19): `Cycle.length_ge` and `Cycle.length_ge_of_min`. A cycle of the odd-step map whose elements are all at least `2 ^ 71` has at least 1,020,791,364 odd elements; two inequalities between integers of up to 988 million bits are evaluated by the kernel. Run heavy checks through `../../capped_run.py`.
- `periodic_run_eq`, `periodic_run_dvd`, `periodic_run_congr`, `periodic_run_le`, `periodic_valuations_fixed` (ledger Section 36, item 17): if the valuations along an orbit of `3x + k` repeat one word for `J` periods, a power `2 ^ (A * J)` divides the defect of the starting point; an orbit that repeats a word for ever is a cycle.
- `eq_of_mod_eq_of_lt` (ledger Section 36, item 15, Step 5): words of the same length and total with offsets below `M` and equal modulo `M` are equal.
- `ChainZ`, `chainZ_eq`, `chainZ_of_eq`, `chainZ_iff`: the same over the integers for the maps `3x + k`, any odd `k`
  (ledger Lemma 36.8): `3 ^ d * n + k * Bv vs = 2 ^ A * a`. No sign condition is used.

No `sorry`; axioms `propext`, `Classical.choice`, `Quot.sound`. The counting of Section 36 and its probability
estimates are not formalised.
- `Reciprocals.lean`: given the statement of ledger Theorem 36.7 as a hypothesis (`LinearCount`), the reciprocal-sum bounds of Corollary 36.10 and Theorem 36.12. Builds with the project; three standard axioms.
- `CycleReciprocals.lean` (ledger Section 36, item 20): for a cycle of the odd-step map with `L` odd elements and total valuation `A`, `A log 2 - L log 3 ≤ ∑ 1 / (3 x i)` (`Cycle.log_le`); the elements of a cycle with odd elements are periodic points of `T` (`Cycle.mem_per`); and, with `LinearCount c C` as a hypothesis, the sum of `A log 2 - L log 3` over any finite family of disjoint cycles with elements at least 2 is at most `(17 / (2 c) - 1) / 3` (`cycles_log_sum_le`). Also `gapLB L = ⌈L log₂ 3⌉ log 2 - L log 3`, positive for `L ≥ 1` (`gapLB_pos`), a lower bound for `A log 2 - L log 3` on any cycle with `L` odd elements (`Cycle.gapLB_le`), so that the number of disjoint cycles with exactly `L` odd elements times `gapLB L` is at most the same constant (`card_mul_gapLB_le`). Builds with the project; standard axioms only. It excludes no cycle. (`CycleLength.lean` and this file try both names of one Mathlib product lemma, so they also compile unchanged under Lean 4.30.0-rc2.)
- `Counting.lean`: words count predecessors (`word_count_le`, the arithmetic step of ledger Theorem 36.7). Builds with the project; three standard axioms.
- `FromAtoms.lean` (ledger Section 37, item 2): `AtomCount` is the statement of ledger Theorem 36.6 in counting form, taken as a hypothesis; `linearCount_of_atomCount` derives the statement of Theorem 36.7 from it without real logarithms, and `recip_sum_le_of_atomCount` the reciprocal bound `748 / c`. Builds with the project; three standard axioms.
- `Assumptions.lean` (ledger Section 37): implications from named hypotheses to `CollatzConjecture`. `collatz_of_assumptions` (linear count, vanishing density of large targets, no other cycle), `collatz_of_sparse_exceptions`, `merges_of_rate`, `collatz_of_rate`. **None of the hypotheses is proved; nothing here proves the conjecture.** Builds with the project; three standard axioms.
