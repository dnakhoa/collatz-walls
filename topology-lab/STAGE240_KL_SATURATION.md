# Stage 240 — The Krasikov–Lagarias inequalities are saturated at every level

CORE_AXES: the level-`k` functions are infima over every integer `a ≡ m (mod 3^k)`, so neither cut is in the object. Positivity is absent (the class of `-1` is a class like any other) and all-prime integrality is absent (the classes of `1/5` and `187/5` are ordinary classes modulo `3^k`). Theorem S-5 states this blindness as an exact conjugacy.
KILL_GATE_1_STAGE: at fixed `k ∈ {5,6,7,8}`, does any quadratic, min-of-sums or 2-adic-coupled constraint give an exponent strictly above the linear programme, and does the level-`k` system separate `3x+1` from `3x-1` and `3x+5`? **Result: killed.** The linear optimum is an exact solution of the inequalities (S-2), the 2-adic product system has the same optimum (S-3), the one constraint family that does beat level `k` is level `k+1` rewritten (S-4), and `3x-1`, `3x+5` give the same optimum (S-5).

Lab: `stage240_kl_saturation_lab.py` — 395 checks, `total_errors = 0`, exit 0, 15 s. Verdict `KL_LEVEL_K_SATURATED`.

This closes Open Ground #2 as the master table states it. No new exponent is claimed.

## 1. The object

`T(n) = (3n+1)/2` for odd `n`, `n/2` for even `n`. For `a ≢ 0 (mod 3)`,

- `π*_a(x)` counts `n ≤ x` that reach `a` without exceeding `x`;
- `φ_k^m(y) = inf { π*_a(2^y a) : a ≡ m (mod 3^k), a not in a cycle }`, for `m ≡ 2 (mod 3)`.

Krasikov's inequalities `I_k` (Krasikov–Lagarias 2003, Prop. 2.1), with `α = log_2 3` and `y ≥ 2`:

| `m mod 9` | inequality |
|---|---|
| 2 | `φ_k^m(y) ≥ φ_k^{4m}(y-2) + φ_{k-1}^{(4m-2)/3}(y+α-2)` |
| 5 | `φ_k^m(y) ≥ φ_k^{4m}(y-2)` |
| 8 | `φ_k^m(y) ≥ φ_k^{4m}(y-2) + φ_{k-1}^{(2m-1)/3}(y+α-1)` |

where `φ_{k-1}^t = min` of `φ_k` over the three lifts of `t`. The linear programme `L_k(λ)` asks for `c ≥ 1` with `c ≤ F_λ(c)`,

```
F_λ(c)_m = λ^-2 c_{4m} + w_m(λ) · min_{d=0,1,2} c_{t(m) + d·3^(k-1)}
w_m = λ^(α-2), 0, λ^(α-1)   for m ≡ 2, 5, 8 (mod 9).
```

A feasible point gives `π_a(x) ≥ x^γ` with `γ = log_2 λ` (their Theorem 2.2). `λ_k` is the supremum of feasible `λ`.

## 2. Theorems

`F_λ` is monotone and homogeneous of degree one on the positive cone.

**S-1 (eigenvector).** For every `k ≥ 2` and `λ ∈ [1,2]`, `F_λ` has a positive eigenvector `c(λ)` with a unique eigenvalue `r(λ)`.

*Proof.* `4 = 1+3` has order `3^(k-1)` modulo `3^k`, so `m → 4m` is a single cycle through all `3^(k-1)` classes. Each `F_λ(c)_m ≥ λ^-2 c_{4m}`, so the dependency graph of `F_λ` contains that cycle and is strongly connected. The Perron–Frobenius theorem for monotone homogeneous maps (Gaubert–Gunawardena, Trans. AMS 356, 2004, Theorem 2) gives the eigenvector. ∎

**S-2 (saturation).** For every `k ≥ 2` the supremum `λ_k` is attained, and there is `c ≥ 1` with `c = F_{λ_k}(c)`. Hence

```
φ_k^m(y) := c_m · λ_k^y
```

satisfies every inequality of `I_k` with equality for all `y`, is positive, and is nondecreasing.

*Proof.* `L_k(λ)` is feasible iff `r(λ) ≥ 1`. If `r ≥ 1`, the eigenvector satisfies `c = F(c)/r ≤ F(c)`. Conversely let `c ≤ F(c)`, let `u` be the eigenvector and `t = min u_i/c_i`, attained at `i`. Then `r u_i = F(u)_i ≥ t F(c)_i ≥ t c_i = u_i`, so `r ≥ 1`. The coefficients of `F_λ` are continuous in `λ` and each is either positive or identically zero, so `F_{λ'} ≤ (1+ε) F_λ` for `λ'` near `λ`, and `r` is continuous. Summing the eigen-equation and bounding each minimum by the mean of the three lifts gives `r(λ) ≤ g(λ) := λ^-2 + (λ^(α-2) + λ^(α-1))/3`, and `g(2) = 1`. So `r(λ_k) = 1`. ∎

**Corollary.** Any inequality that follows from `I_k` together with positivity and monotonicity holds for the exact solution `c_m λ_k^y`. So it cannot prove a growth rate above `λ_k`, whether it is linear, quadratic, a Cauchy–Schwarz combination or an iterate of `I_k`. Krasikov and Lagarias state this as a belief "although we have no proof", and list attainment and equality as conditions (1) and (2), verified by them experimentally for `k ≤ 11`. S-2 gives both for every `k`.

**S-3 (2-adic coupling is inert).** Refine the classes by `a mod 2^j`: `φ_{k,j}^{m,r}` is the infimum over `a ≡ m (mod 3^k)`, `a ≡ r (mod 2^j)`. The refined system has the same optimum, `λ_{k,j} = λ_k`.

*Proof.* `c_{m,r} := c_m` is feasible, so `λ_{k,j} ≥ λ_k`. Conversely let `c_{m,r}` be feasible and put `c''_m = max_r c_{m,r}`, attained at `r°`. Then

```
c''_m ≤ λ^-2 c_{4m, 4r°} + w_m min_d c_{t_d, r'} ≤ λ^-2 c''_{4m} + w_m min_d c''_{t_d},
```

so `c''` is feasible for `L_k(λ)`. ∎

The reason is structural. Which predecessors exist is decided by `a` modulo powers of 3 only, and the 2-adic class is carried along without ever entering a coefficient.

**S-4 (lift consistency is the next level).** `I_k` lets the lost digit be chosen afresh at every node of the chain `m, 4m, 16m, …`. In truth one unknown digit `d` serves the whole chain, because `4^j (m + d·3^k) ≡ 4^j m + d·3^k (mod 3^(k+1))`. Taking the minimum over `d` *after* summing along the chain gives a min-of-sums system in level-`k` variables:

```
c̄(t) = min_d C(t + d·3^k),      C(m) = (1 - λ^(-2L))^-1 Σ_{j<L} λ^(-2j) w_{4^j m} c̄(child(4^j m)),   L = 3^k.
```

This system is feasible for `λ` iff `L_{k+1}(λ)` is.

*Proof.* If `C` is feasible at level `k+1`, iterating once round the cycle gives `C ≤ Ĉ(c̄_C)`, the closed form above, so `c̄_C ≤ min_d Ĉ`. Conversely, if `c̄ ≤ min_d Ĉ(c̄)` then `C := Ĉ(c̄)` satisfies the level-`(k+1)` recursion with equality in `c̄`, and `c̄ ≤ c̄_C`. ∎

So the min-of-sums constraints do beat `L_k` with the same number of variables, and they are exactly `L_{k+1}` with a third of the memory. They carry no information beyond the known hierarchy.

**S-5 (blindness).** For `c` prime to 3, the level-`k` system of `T_c(n) = (3n+c)/2` is conjugate to that of `3x+1` under `m → c·m (mod 3^k)`. The optimum `λ_k` is the same for `3x+1`, `3x-1` and `3x+5`.

## 3. What was measured

**T1, against the published table.** Krasikov–Lagarias Table 2 lists the exponent of a feasible point, so it is a lower bound for the optimum. All ten levels agree within `5·10^-6`.

| `k` | `γ_k` (this lab) | published | `C_max` | published |
|---|---|---|---|---|
| 5 | 0.7335799 | 0.7335790 | 9.07562 | 9.07562 |
| 6 | 0.7608188 | 0.7608180 | 12.87694 | 12.87694 |
| 7 | 0.7825687 | 0.7825670 | 20.19638 | 20.19638 |
| 8 | 0.8031969 | 0.8031960 | 29.13156 | 29.13152 |
| 11 | 0.8417566 | 0.8417560 | 98.40097 | 98.40096 |

**T2, saturation.** For `k = 2..11`: `m → 4m` is one cycle; the eigen-equation `c = F(c)` holds to `10^-10`; `r(λ) ≤ g(λ)`. For `k = 5..8`, `r` is strictly decreasing on a 50-point grid of `[1.02, 2]`, so the feasible set is an interval. The value `r(2)` measures how far a level is from exponent 1:

| `k` | 5 | 6 | 7 | 8 |
|---|---|---|---|---|
| `r_k(2)` | 0.8610 | 0.8797 | 0.8950 | 0.9103 |

**T3, independent solver.** HiGHS finds `L_k(λ)` feasible at `λ_k - 10^-6` and infeasible at `λ_k + 10^-6`, for `k = 5..8`.

**T4, 2-adic product system.** Same two-sided result for `(k, j)` with `k = 5` (`j ≤ 4`), `k = 6` (`j ≤ 3`), `k = 7, 8` (`j ≤ 2`). The max-projection of each feasible point is feasible for `L_k`.

**T5, min-of-sums system.**

| variables | `γ` | level `K-1` | level `K` |
|---|---|---|---|
| 27 | 0.7335799 | 0.6891089 | 0.7335799 |
| 81 | 0.7608188 | 0.7335799 | 0.7608188 |
| 243 | 0.7825687 | 0.7608188 | 0.7825687 |
| 729 | 0.8031969 | 0.7825687 | 0.8031969 |
| 2187 | 0.8168311 | 0.8031969 | 0.8168311 |

**T6, conjugacy.** For `k = 5..8` and `c ∈ {-1, 5}` the permutation, the three kinds and the child classes are conjugate entry by entry, and the optima agree to `10^-11`.

## 4. Consequences

1. **Open Ground #2 is closed as stated.** At a fixed level nothing derived from the inequalities beats the linear programme, and 2-adic coupling changes nothing.
2. **The only gain inside this object is a higher level.** That race is already run by others. A web check on 15 Dec 2026 found secondary reports of certified exponents up to level 22 (`γ = 0.9251`, GitHub `dpalmqvist/kollatz`) and of the eigenvalue formulation (Nikpour–Rabbani, SSRN). I did not verify those figures. This stage adds no exponent.
3. **Where a real gain would have to come from.** `φ_k^m` is a worst case over every lift of `m`, including lifts that approximate negative and non-integral 3-adic numbers. A bound for `a = 1` alone needs none of them. Any improvement must therefore use something the worst case does not have, which is where the two core cuts would enter. No construction is proposed here.
4. **Method note.** S-4 gives level `k+1` in the memory of level `k`. It is a memory saving only; the time is still that of level `k+1`.

## 5. Rigour boundary

- S-2 to S-5 are proved above; S-1 rests on the cited theorem. None is Lean-checked.
- Numerical agreement is floating point (`10^-10` residuals); the published table is matched to its own precision.
- S-2 may well be known to the authors of the 2026 preprints. No priority is claimed.

## 6. Files

- `stage240_kl_saturation_lab.py` — builder for `3x+c`, eigenvalue solver, HiGHS cross-check, 2-adic product programme, min-of-sums system, conjugacy tests.
