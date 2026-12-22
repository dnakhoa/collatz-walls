# Stage 245: The uniformizer fibration. Collatz as one fibre of a two-dimensional family, and the conserved charge behind wall W3

CORE_AXES: on `R_P = Z[t]/(P)`, `P` monic with `P(0) = ±2`, the map `S_P^c` is `x -> x/t` for even `x` and `x -> ((1+t)x + c)/t` for odd `x`; Collatz is `P = t - 2`, `c = 1`. Positivity is `D(2) > 0` for `D = t^b - (1+t)^a` (the point `t = 2` lies outside the curve `|t|^b = |1+t|^a`). All-prime integrality is `D | c N_w` in `R_P` with `c = 1`.
KILL_GATE_1_STAGE: (a) the transport lemma must reproduce, word by word, the integer cycles of `3x+1`, `3x-1` and `3x+5` and no others; (b) as a way round W3 the route is dead if no hyperbolic fibre of degree at most 4 carries a shape with `D | (t - 2)` and `|Norm D| > 1` beyond small `b`.

**The Collatz conjecture is not proved here.** Verdict: `W3_IS_A_CONSERVED_CHARGE`. Gate (a) passed with 0 mismatches in 12,156 cases. Gate (b) failed: the largest shape any hyperbolic fibre carries is `b = 4`. The construction does not get round W3; it shows why no construction of its kind can.

Lab: [`stage245_uniformizer_fibration_lab.py`](stage245_uniformizer_fibration_lab.py), 12,519 checks, `total_errors = 0`, exit `0`, 7 s.

---

## 1. The object

Collatz divides by 2 and multiplies by `3 = 1 + 2`. Read 2 as a uniformizer and let it vary.

- **Ring.** `R_P = Z[t]/(P)`, `P` monic, `P(0) = ±2`. Then `P = t g(t) + P(0)`, so `t` divides 2 in `R_P` and `R_P/(t) = Z/2`. Call `x` even when its constant coefficient is even.
- **Map.** `S_P^c(x) = x/t` if `x` is even, `((1+t)x + c)/t` if `x` is odd, for an odd integer `c`. It is well defined: for odd `x` the element `(1+t)x + c` is even.
- **Fibres.** `P = t - 2` gives `3x + c`. `P = t + 2` gives `x -> (x - c)/2`. `P = t^2 + 2t + 2` gives a map on `Z[i]` with `t = -1 + i`, where `1 + t = i` is a unit. `P = t^2 + t + 2` gives a map on the integers of `Q(sqrt(-7))`, where `1 + t` is the other prime above 2. `P = t^2 - 2` gives a map on `Z[sqrt 2]` whose multiplier `1 + sqrt 2` is the fundamental unit.
- **Words.** A word `w` of length `b` with `a` odd steps at positions `s_0 < ... < s_{a-1}` acts by `x -> ((1+t)^a x + c N_w(t))/t^b`, with `N_w = sum_i (1+t)^{a-1-i} t^{s_i}`. Its fixed point is `c N_w / D`, `D = t^b - (1+t)^a`. At `t = 2` these are the usual `N` and `2^b - 3^a`.
- **Places.** The archimedean places of `R_P` are the roots `rho` of `P`. At a place put `mu(rho) = (1+rho)^a / rho^b`, the multiplier of the word. The curve `Gamma_{a,b} = {|t|^b = |1+t|^a}` is where `|mu| = 1`. The point `t = 2` lies within `|1 - 3^a/2^b|` of it in the sense that `mu(2) = 3^a/2^b`. W3 is the statement that `mu(2)` can be very close to 1.

Prior work checked on 17 Dec 2026: Kionke (arXiv 1511.05893) extends the Collatz map to rings of integers with multiplier 3 and shows the conjecture fails there; Siegel (arXiv 2601.17030) defines maps over uniformizers of global fields. Stage 217 here is the single ring `Z[t]/(D)`. I did not find the multiplier `1 + t`, the family over `P`, or the statements of Sections 3 and 4.

## 2. Fibres where the analogue is a theorem

**Theorem A (by hand).** For `P = t^2 + t + 2` and every odd integer `c`, every orbit of `S_P^c` is eventually periodic, and there are finitely many cycles.

*Proof.* Here `1 + t = -t'` with `t'` the conjugate, and `|t| = |t'| = sqrt 2`. For odd `x`: `S(x) + c = ((1+t)x + c + ct)/t = (1+t)(x + c)/t`, so `|S(x) + c| = |x + c|`. A run of odd steps keeps `|x + c|` fixed, and each even step divides `|x|` by `sqrt 2`. So from the start of one odd run to the start of the next, `|x'| <= (|x| + 2|c|)/sqrt 2`, and `limsup |x| <= 2|c|/(sqrt 2 - 1)`. A bounded set of a lattice is finite. ∎

The same proof works for `P = t^2 + 2t + 2`, where `|1+t|/|t| = 1/sqrt 2` and every step contracts.

**Computed (2,601 starts per case, all closed).**

| Fibre | `c = +1` | `c = -1` | `c = +5` |
|---|---|---|---|
| `t^2 + 2t + 2` | 2 cycles, largest modulus 1.000 | 2 cycles, 1.000 | 6 cycles, 7.071 |
| `t^2 + t + 2` | 2 cycles, 1.000 | 2 cycles, 1.000 | 3 cycles, 11.576 |

For `c = 1` the two cycles are the fixed points `0` and `-1`. In these two fibres the analogue of the conjecture is true and short.

**Contrast.** For `P = t^2 - 2` the real place has odd multiplier `(1 + sqrt 2)/sqrt 2 = 1.707` and even multiplier `0.707`. With fair parities the predicted drift is `+0.0941` per step; measured `+0.0941` over 300 steps from a large start, and none of 3,000 random starts closed within 20,000 steps. The conjugate place contracts, so this fibre is of the kind Kionke describes.

**Use.** `t^2 + t + 2` has a root in `Z_2` congruent to 10 mod 16, so this fibre is a map on a dense subring of `Z_2` with the same parity dynamics as Collatz (the shift), in which the analogue is proved. It is a third kind of control, next to `3x-1` (extra cycles) and `5x+1` (divergence): a sibling where everything converges and one can see why.

## 3. Transport: a Collatz cycle is a cycle in every deformed fibre

**Lemma B (by hand).** Fix a shape `(a, b)` and any `k` in `Z[t]`. Let `P = (t - 2) + t k D`. Then for every word `w` of that shape and every `c`: `D | c N_w` in `R_P` if and only if `D(2) | c N_w(2)`.

*Proof.* `D ≡ D(2)` modulo `t - 2`, and `P ≡ t - 2` modulo `D`, so `(P, D) = (t - 2, D) = (t - 2, D(2))` as ideals of `Z[t]`. Hence `R_P/(D) = Z/D(2)`, with `t -> 2`. ∎

The lifted cycle point is `x_0 - t k q_w`, with `q_w = (N_w - x_0 D)/(t - 2)`.

**Checked.** Every word of length at most 10, `c` in `{+1, -1, +5}`, `k` in `{1, 1 + t}`: 12,156 cases, 0 mismatches, and every lifted point closes under `S_P^c` with parity word `w`. Cycle points recovered at `t = 2`: `c = +1`: `1, 2, -5, -7, -10`; `c = -1`: `5, 7, 10, -1, -2`; `c = +5`: `1, 2, 4`, then `19, 23, 29, 31, 37, 38, 46, 49, 58, 76`, and five times the `c = 1` points. The lemma is not blind to the siblings: it is an equivalence, so it tracks each of them exactly.

## 4. The charge

**Theorem C (by hand).** Let `P` be monic with `|P(0)| = 2`, with roots `rho`. Then `prod_rho |1 - mu(rho)| = |Norm D| / 2^b`. If `D | (t - 2)` in `R_P`, then `Norm D` divides `gcd(D(2), P(2))`, so
`prod_rho |1 - mu(rho)| <= |1 - 3^a / 2^b|`, with equality for the fibres of Lemma B.

*Proof.* `D(rho) = rho^b (1 - mu(rho))` and `prod |rho| = 2`. If `D | (t - 2)` then `R_P/(D)` is a quotient of `Z[t]/(t - 2, D, P) = Z/gcd(D(2), P(2))`. ∎

**Checked.** `|Norm D| = |D(2)|` and `|Norm t| = 2` exactly at every fibre of Part B; the logarithm of the product against `log|1 - 3^a/2^b|` agrees to six decimals at seven shapes up to `(10, 16)`.

**Reading.** The small number `1 - 3^a/2^b` is the size of the residue ring `Z/D(2)` divided by `2^b`. Changing the fibre moves it from one place to many places and cannot change the total. A cardinality has no deformation.

## 5. Why hyperbolic fibres cannot carry large shapes

Call a place uniformly contracting if `|rho| > 1` and `|1 + rho| < |rho|` (set `T`), uniformly expanding if `|rho| < 1` and `|1 + rho| > |rho|` (set `E`). If every place is in `T` or `E`, periodic points are bounded at every place, so `S_P^c` has finitely many cycles and they can be listed. Such a fibre with `D | (t - 2)` would settle a shape by a finite search.

- **Proved.** On `T`, `|mu| < |rho|^{-(b-a)} < 1`. On `E`, `|mu| > 1`. So a factor `|1 - mu(rho)|` below 1 needs `mu(rho)` near 1, and for large `a` that happens only within `O(1/a)` of the two points with `|rho| = |1 + rho| = 1`, the primitive cube roots of unity (the point Stage 220 singled out).
- **Proved, constant not computed.** If every place is in `T`, the numbers `1/rho` lie in the lens `{|w| < 1, |w + 1| < 1}`, which sits in a disc of radius `sqrt(3)/2`. Since `|disc P| = 4^{d-1} prod_{i<j} |1/rho_i - 1/rho_j|^2 >= 1`, the degree `d` is bounded (Fekete). So only finitely many fibres are uniformly contracting.
- **Not proved.** That no hyperbolic fibre carries a shape with large `b`. The charge needs many places near the cube roots of unity, the discriminant forbids crowding them, and places elsewhere only raise the product; I did not close the trade-off between far places and small ones.
- **Computed.** All monic `P` of degree 2 to 4 with coefficients in `[-8, 8]` and `P(0) = ±2`: 1,985 hyperbolic fibres, exactly 1 uniformly contracting (`t^2 + 2t + 2`). Shapes with `b <= 40`: three pairs with `D | (t - 2)`, namely `(1, 3)`, `(1, 4)`, `(3, 4)`. **Largest `b`: 4.**

## 6. What this says about the walls

1. **W3 is not a limit of today's logic.** It is a conserved quantity: the cycle condition for a shape lives in `Z/D(2)`, and every ring in which the condition can be posed with `D` dividing `t - 2` maps onto a quotient of that ring. Its size is what Baker-type bounds estimate from below and what makes `D` small.
2. **What a wall-breaker must violate.** It cannot be a ring with a uniformizer `t | 2` in which the cycle condition is divisibility by `D`. That excludes every "change the number system" move, including this one. What is left is information about `N_w` inside `Z/D(2)` that is not a size, which is wall W4.
3. **What the family does separate.** Tame fibres exist and are finite in number. Collatz is not one of them: its place `rho = 2` has `|1 + rho| > |rho| > 1`, contracting only on average. The conjecture is about a fibre of the non-uniform kind, and this stage found no way to move it.

## 7. Rigour boundary

- By hand: Theorem A, Lemma B, Theorem C, and the first two items of Section 5. Not formalised in Lean. No second reader.
- Computed in exact integers: Part B, the norm identities, the divisibility tests of Part D. Floating point: the places of Part C and the classification of places in Part D (margin `1e-9`), so a fibre with a place exactly on a boundary is left out.
- The prior-work check was four web searches; I read abstracts, not the papers.
- Nothing here bears on divergent orbits.

## 8. Files

- [`stage245_uniformizer_fibration_lab.py`](stage245_uniformizer_fibration_lab.py): Part A (tame fibres and the contrast), Part B (transport), Part C (charge), Part D (hyperbolic search).
