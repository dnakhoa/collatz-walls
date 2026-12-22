# Stage 243 — The sum-conditioned Syracuse offset: the twist factors out, and no fixed depth contracts

CORE_AXES: neither cut is in this object. It is the law of the affine offset `F_n` modulo `3^n` jointly with the exponent `|a|`. Negation sends `F` to `-F` and leaves every modulus below unchanged (test F5), and the law does not see integrality of a starting value. The object answers a density question, not a cycle question.
KILL_GATE_1_STAGE: Tao's Remark 1.16 asks for fine-scale mixing of the whole random affine map, that is of `F_n mod 3^n` jointly with `|a|`. Do the exact sum-conditioned (twisted) characteristic functions show an obstruction, and is there a fixed-depth inductive contraction? **Result: killed as a near-term target.** No obstruction through `n = 14` (F2), no fixed-depth contraction (F4), same behaviour for `3x-1` and `5x+1` (F5), and two 2026 preprints already claim the natural-density result.

Lab: `stage243_affine_twist_lab.py` — 127 checks, `total_errors = 0`, exit 0, 65 s. Verdict `TWIST_FACTORS_OUT_NO_FIXED_DEPTH_CONTRACTION`.

This closes Open Ground #4 for this repository. No theorem about density is claimed.

## 1. The object

`a_1, a_2, …` independent with `P(a = j) = 2^-j`. `X_0 = 0`, `X_(n+1) = 2^(-a)(3X_n + 1) mod 3^(n+1)`; then `X_n` has the law of Tao's `Syrac(Z/3^n)`. With `z = e(θ)`:

```
Φ_n(θ, ξ) = E[ z^|a| · e(-ξ X_n / 3^n) ]
Φ_(n+1)(ξ) = Σ_a (z/2)^a · e(-ξ 2^-a / 3^(n+1)) · Φ_n(ξ 2^-a mod 3^n).            (R)
```

`θ = 0` is the characteristic function of Tao's Proposition 1.17. The coefficient of `z^s` is `P(|a| = s)` times the characteristic function of `X_n` conditioned on `|a| = s`. Remark 1.16 of Tao's paper says that natural density "seems" to need fine-scale mixing of the entire random affine map, as opposed to the offset alone; a bound on `Φ_n(θ, ξ)` uniform in `θ` is the natural form of that.

Write `U_n = max |Φ_n(0, ξ)|` and `W_n = sup_θ max |Φ_n(θ, ξ)|`, both over `ξ` prime to 3.

## 2. Two exact statements

**E-1 (the twist factors out of every block).** Iterating (R) `m` times and grouping by `s = a_1 + … + a_m`:

```
Φ_N(θ, ξ) = Σ_s (z/2)^s · K_m(s, ξ) · e(-3^(m-1) ξ 2^-s / 3^N) · Φ_(N-m)(θ, ξ 2^-s),

K_m(s, ξ) = Σ_{0 < t_1 < … < t_(m-1) < s} e( -ξ Σ_i 3^(i-1) 2^(-t_i) / 3^N ).
```

`K_m` does not depend on `θ`. So with `ρ_m(N) = max_ξ Σ_s 2^-s |K_m(s, ξ)|`,

```
W_N ≤ ρ_m(N) · W_(N-m)        and        U_N ≤ ρ_m(N) · U_(N-m).
```

Any bound obtained by taking absolute values of block kernels holds for the sum-conditioned problem with the same constant. This is the precise sense in which the upgrade "looks plausibly attainable from the methods" of the paper.

**E-2 (no fixed-depth contraction).** For fixed `m`, `ρ_m(N) → 1` as `N` grows. At `ξ = 2^K` with `2^K` well below `3^N`, the phases `ξ 2^-t / 3^N = 2^(K-t) / 3^N` are near 0 for every `t ≤ K`, so the kernel sums are nearly aligned. A proof has to follow the frequency down many levels; that is the renewal argument of Tao's Section 7, not a short induction.

## 3. What was measured

**F1, validation.** The recursion reproduces Tao's published law of `Syrac(Z/9)`, `(0, 8, 16, 0, 11, 4, 0, 2, 22)/63`. A direct sum over `a ∈ [1, 44]^3` agrees at three values of `θ` to `10^-9`. The fast evaluation agrees with the direct recursion to `3·10^-16`.

**Fast evaluation.** 2 is a primitive root modulo `3^m`, so on `ξ = 3^v 2^j` the recursion (R) is a cyclic convolution in `j`. One level costs `O(3^n log 3^n)` by FFT.

**F2, decay.** `θ` on a grid of step `1/120`, refined twice at each level.

| `n` | `U_n` | `W_n` | `θ` at the sup | `W/U` | ratio `U` | ratio `W` |
|---|---|---|---|---|---|---|
| 4 | 0.176999 | 0.216350 | 0.1453 | 1.222 | 0.702 | 0.648 |
| 6 | 0.096106 | 0.098260 | 0.0573 | 1.022 | 0.743 | 0.678 |
| 8 | 0.060891 | 0.066194 | 0.0603 | 1.087 | 0.803 | 0.837 |
| 10 | 0.038278 | 0.047648 | 0.0655 | 1.245 | 0.797 | 0.853 |
| 12 | 0.026458 | 0.035184 | 0.0613 | 1.330 | 0.828 | 0.844 |
| 13 | 0.022052 | 0.031184 | 0.0680 | 1.414 | 0.833 | 0.886 |
| 14 | 0.019128 | 0.026612 | 0.0660 | 1.391 | 0.867 | 0.853 |

Both suprema decrease at every level. For `n ≥ 7` the per-level ratios lie between 0.79 and 0.89.

**Two readings failed on the wider sweep, and are recorded as such.** From `n ≤ 6` the ratio `W/U` looked as if it tends to 1; it turns at `n = 7`. From `n ≤ 13` it looked increasing; it drops at `n = 14`. The data support only a band: `1 ≤ W/U < 1.6`. The untwisted per-level ratio is itself still drifting upward (0.655 at `n = 2`, 0.867 at `n = 14`), so no decay rate can be read off at these sizes.

**F3.** Identity E-1 holds to `3·10^-16` for five `(N, m)` pairs at four values of `θ`.

**F4, the constants of E-2.**

| `m` | `N = 5` | 6 | 7 | 8 | worst `ξ` at `N = 8` |
|---|---|---|---|---|---|
| 2 | 0.9544 | 0.9779 | 0.9894 | 0.9953 | 512 |
| 3 | 0.7674 | 0.8731 | 0.9312 | 0.9623 | 512 |
| 4 | 0.4839 | 0.6218 | 0.7675 | 0.8579 | 6049 |

At `ξ = 512`, `N = 8`, the kernel `K_2(8)` has modulus 6.977 out of 7 terms.

**F5, siblings.** For `3x-1` the unit maxima are identical at all 60 values of `θ`, `n ≤ 6`. For `5x+1` (modulus `5^n`), `U_n` falls from 0.609 to 0.118 and `W_n` from 0.849 to 0.198 over `n = 1..8`.

## 4. Consequences

1. **No obstruction was found.** The sum-conditioned characteristic function decays at every level through `n = 14`.
2. **It is not a quick win.** The only cheap inductive handle, a fixed-depth kernel bound, has constant tending to 1.
3. **Prior work.** A web check on 15 Dec 2026 found two unrefereed 2026 preprints claiming the natural-density statement (arXiv 2611.39424; a "polylogarithmic descent" preprint). I did not read or verify them.
4. **It is blind to the core cuts,** as F5 shows. It was a density target, never a cycle target.

## 5. Rigour boundary

E-1 is an exact rearrangement of (R). E-2 is stated from the mechanism and the computed table; the limit is not proved here. All numbers are floating point, with the cross-checks of F1.

## 6. Files

- `stage243_affine_twist_lab.py` — direct recursion, FFT evaluation, block kernels, siblings.
