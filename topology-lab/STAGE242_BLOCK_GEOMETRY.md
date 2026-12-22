# Stage 242 — The `m`-block cycle system has one linear form, not `m`

CORE_AXES: positivity is automatic in this object: the rational solution of a shape is positive exactly when `D = 2^(K+L) - 3^K > 0` (test E3). All-prime integrality is the whole content: a shape has one rational solution `N/D`, and `3x+c` has a cycle of that shape iff `D` divides `c·N` (test E1). No archimedean reduction sees that divisibility.
KILL_GATE_1_STAGE: does a simultaneous reduction over the `m` local excursions give a constraint beyond the single form `Λ = (K+L) log 2 - K log 3`, and does it separate `3x+1` from `3x+29` at `(41, 65)`, `3x-1` and `3x+5` (`187, 347`)? **Result: killed.** Every cycle of `3x+c` is `c` times the rational `3x+1` point of its shape (D-1), and every shape with `D > 0` satisfies all `m` local constraints identically (D-2), leaving only `0 < Λ < Σ 1/x_i` (D-3). That is Wall W3.

Lab: `stage242_block_geometry_lab.py` — 39,197 checks, `total_errors = 0`, exit 0, 0.7 s. Verdict `BLOCK_SYSTEM_ONE_LINEAR_FORM`.

This closes Open Ground #6.

## 1. The block system

`T_c(n) = (3n+c)/2` for odd `n`, `n/2` for even `n`. A block is `k` odd steps followed by `l` even steps. With `y = x + c` an odd step is `y → 3y/2`, so a block start is `x_i = 2^(k_i) u_i - c` with `u_i` odd, and consecutive block starts satisfy

```
3^(k_i) u_i - 2^(l_i + k_(i+1)) u_(i+1) = c (1 - 2^(l_i)),     i mod m.          (B)
```

Write `K = Σ k_i`, `L = Σ l_i`, `D = 2^(K+L) - 3^K`.

## 2. Theorems

**D-1 (one point per shape; scaling).** The matrix of (B) is cyclic bidiagonal with determinant `3^K - 2^(K+L) = -D`. For `D ≠ 0` the system has exactly one real solution. It is rational, and it is linear in `c`:

```
u^(c) = c · u^(1),        x^(c) = c · x^(1).
```

So a cycle of `3x+c` with a given shape exists iff `c · x^(1)` is integral with the right parities. For a primitive cycle the `3x+1` point has denominator exactly `|c|`.

*Proof.* (B) is homogeneous of degree one in `(u_1, …, u_m, c)`. ∎

**D-2 (the local constraints are identities).** For `c = 1` put `t_i = (1 - 2^(-l_i)) / (x_(i+1) + 1)`. Then (B) is

```
3^(k_i) u_i / (2^(l_i + k_(i+1)) u_(i+1)) = 1 - t_i,
```

and the product over `i` is `3^K / 2^(K+L)`. With `Λ_i = -log(1 - t_i)`:

```
Σ Λ_i = Λ,          t_i ≤ Λ_i < 1 / x_(i+1).
```

Each `Λ_i` contains `log(u_i / u_(i+1))`, the logarithm of an unknown rational. It is not a linear form in fixed logarithms, and its value is whatever (B) makes it. For every shape with `D > 0` the solution is positive and all `m` local inequalities hold. They exclude nothing.

**D-3 (one form).** The only fixed logarithms in the system are `log 2` and `log 3`. They span a rank-two group, so there is one independent linear form, `Λ`, and the whole archimedean content of an `m`-cycle is

```
½ Σ 1/(x_i + 1)  <  Λ  <  Σ 1/x_i  ≤  m / x_min.
```

A simultaneous reduction needs at least two independent small forms. There is only one, so any bound built this way is the one-dimensional bound on `Λ` with a lower bound on `x_min`: Wall W3.

**D-4 (sign).** The solution is positive iff `D > 0` and negative iff `D < 0`. Negative solutions are the cycles of `3x-1`.

## 3. What was measured

**E1.** 39 primitive cycles of `3x+c` for `c ∈ {-17, -11, -1, 1, 5, 7, 11, 13, 17, 23, 29, 47}`: each equals `c` times the `3x+1` point of its shape, exactly, with denominator `|c|`.

| map | min | `m` | `(K, K+L)` | `3x+1` point of the shape |
|---|---|---|---|---|
| `3x+1` | 1 | 1 | (1, 2) | 1 |
| `3x-1` | 5 | 1 | (2, 3) | -5 |
| `3x-1` | 17 | 2 | (7, 11) | -41, -17 |
| `3x+5` | 187 | 6 | (17, 27) | 187/5 |
| `3x+5` | 347 | 7 | (17, 27) | 347/5 |
| `3x+29` | 3811 | 13 | (41, 65) | 3811/29 |
| `3x+29` | 7055 | 16 | (41, 65) | 7055/29 |

These are the cycles of `(3y+1)/2^k` on the odd-denominator rationals listed in the core thesis.

**E2.** The product identity holds exactly for all 39 cycles; `Σ Λ_i = Λ` to `2·10^-13`. For the two `3x+29` cycles at `(41, 65)`: `Λ = 0.011463`, `m/Λ = 1134` and `1396`, and the block ratios `x_(i+1)/x_i` are identical to those of the non-integral `3x+1` point. The only difference between the cycle and the non-cycle is `29 | D`.

**E3.** All 8,558 shapes with `K, L ≤ 8`, `m ≤ 4` and `D > 0` have a positive solution satisfying every local constraint. All 326 shapes with `D < 0` have a negative solution.

## 4. Consequences

1. **Open Ground #6 is closed.** The simultaneous multi-excursion reduction has nothing to reduce. Scale-free block data are the same for `3x+1` and `3x+29`.
2. **Size is the only archimedean lever.** For `3x+1` the `(41, 65)` shapes are excluded because `3811/29 ≈ 131` is below the verified range (and is not an integer). That is `Λ` and `x_min`, nothing more.
3. **What block structure can still do.** Stages 213, 215 and 238 use blocks to sharpen the constant in `Λ < Σ 1/x_i` by exact extremal problems on `x_0 < 2^B` (`G_2`, `G_3`). That is a better constant on the same form, and it is where the certified `L ≤ 118` comes from.
4. **The separating condition is `D | c·N`.** It is a statement at the primes of `D`, which is the all-prime-integrality cut.

## 5. Rigour boundary

D-1 to D-4 are elementary and proved above. E1 to E3 are exact rational arithmetic; only the comparison `Σ Λ_i = Λ` uses floating point.

## 6. Files

- `stage242_block_geometry_lab.py` — cycle finder for `3x+c`, shape solver, local-form identities, exhaustive small shapes.
