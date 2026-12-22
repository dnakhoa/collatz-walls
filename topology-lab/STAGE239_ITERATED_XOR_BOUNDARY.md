# Stage 239: Iterated m-Step Bit-Boundary XOR Coupling (Open Ground #5) — Killed in One Stage

CORE_AXES: positivity enters as "x is a finite bit word" (a polynomial `phi(x)` in `GF(2)[X]`, not a 2-adic series); integrality enters as `c = 1` inside the carry word `kappa(x) = phi(3x + c) + (1 + X) phi(x)`. The probe asks whether the m-step law built from these two objects sees either cut.
KILL_GATE_1_STAGE: registered before the run. Kill if (a) the m-step law is the composition of one-step laws (exact, including `3x-1` and `3x+5` at `187, 347`), (b) on the low 16 bits the 100 open 40-bit `3x+1` orbits match the 50 synthetic 40-bit adjacent-coprime walks within 3 standard errors for `m = 2, 3, 4`, and (c) cycle vertices (`3x+29` at `(41, 65)`, the 65-cycle census, 50 exact 58-bit cycles) match random vertices of the same bit length and the same valuation word within 3 standard errors.

**Verdict: `ITERATED_XOR_STATIONARY_COLLAPSE`. The Collatz conjecture is not proved here, and this track gives no cycle or glide obstruction.** All three kill conditions hold. Condition (b) is in fact a theorem (C-3 below), so it holds for every `m` and every bit-local statistic, not only the ones measured.

Command: `python3 topology-lab/stage239_iterated_xor_boundary_lab.py` — `checks = 229336`, `total_errors = 0`, exit `0`, 4.5 s.

---

## 1. What was derived before any run

Write `phi(n)` for the bit polynomial of a positive integer, so `phi(2n) = X phi(n)` and `phi(a) + phi(b) = phi(a xor b)`. For odd `x` and a map `x -> (q x + c) / 2^k`, put `sigma = phi(q)` (`sigma = 1 + X` for `q = 3`, `1 + X^2` for `q = 5`) and define the carry word

    kappa(x) := phi(q x + c) + sigma * phi(x).

For `q = 3, c = 1` this is Stage 237's `K-hat(x)`, and `sigma * phi(x)` is its boundary `partial(x) = x xor 2x`.

### Theorem C-1 (m-step boundary-XOR law)

With `x_{i+1} = (q x_i + c) / 2^{k_i}` and `S_i = k_0 + ... + k_{i-1}`:

    X^{S_m} phi(x_m) = sigma^m phi(x_0) + sum_{i < m} sigma^{m-1-i} X^{S_i} kappa(x_i).

For `q = 3`, `sigma^m = sum of X^j over the j whose binary digits lie inside those of m` (Lucas), so `sigma^2 = 1 + X^2` (`x xor 4x`), `sigma^4 = 1 + X^4` (`x xor 16x`).

*Proof.* One step is the definition of `kappa`: `X^k phi(x') = sigma phi(x) + kappa(x)`. Multiply the step at time `i` by `sigma^{m-1-i} X^{S_i}` and add. ∎

The law has the same shape as the integer identity `2^{S_m} x_m = 3^m x_0 + sum 3^{m-1-i} 2^{S_i} c`, with `(3, 2, c)` replaced by `(sigma, X, kappa(x_i))`. The one difference is the whole story: `c` is a constant, `kappa(x_i)` is not.

### Theorem C-2 (the carry word is a re-encoding of x)

For `q = 3, c = 1`, column `j` of `x + 2x + 1` adds `x_j`, `x_{j-1}` and a carry `c_j`, with `c_0 = 1`. Then `kappa(x) = sum c_j 2^j` and

    c_{j+1} = x_j   if x_j = x_{j-1},        c_{j+1} = c_j   otherwise        (sample-and-hold).

So the carry word changes only where `x` does not, which is Stage 237's orthogonality `partial(x) & (partial(kappa) >> 1) = 0`. Conversely `phi(x) = sigma^{-1} (X^k phi(T x) + kappa(x))`, and `sigma^{-1} = 1 + X + X^2 + ...` is a prefix XOR: the triple `(kappa(x), k, T(x))` determines `x`.

Reducing C-1 modulo `sigma^m` (where `X` is a unit, since `X = 1 mod sigma`) gives `phi(x_m) = X^{-S_m} sum sigma^{m-1-i} X^{S_i} kappa(x_i) mod sigma^m`: the first `m` binomial bit-moment parities of `x_m` are functions of the last `m` carry words. This is a fixed-modulus statement (Wall W4 in the master table's terms), and its right-hand side is the orbit itself in other coordinates.

### Theorem C-3 (uniform transport, and why the synthetic baseline must match)

Let `q, c` be odd. For every valuation word `(k_0, ..., k_{m-1})` with sum `S` and every odd residue `r mod 2^j`, exactly one residue `x mod 2^{S+j}` has that valuation word and `T^m(x) = r mod 2^j`.

*Proof.* For `m = 1`: `q x + c = 2^k r (mod 2^{k+j})` has the single solution `x = q^{-1}(2^k r - c)`, which is odd because `c` is odd and `k >= 1`, and has valuation exactly `k` because `r` is odd. Induct on `m`. ∎

So for `x` uniform on the odd residues mod `2^n` the valuations are independent geometric variables and `T^m(x) mod 2^j` is uniform and independent of them (Terras, Everett; Lagarias 1985). Any statistic that reads the low `J` bits of a window `(x_i, ..., x_{i+m})` therefore has the same distribution at every time `i` along the orbit of a random start. **Its mean along open orbits equals its mean on independent random vertices, exactly.** The comparison "open 40-bit orbits against synthetic 40-bit walks" can never separate, for any `m` and any bit-local vertex statistic. Stage 237's Theorem B-4 is the case `m = 1`.

### Closure adds nothing

On a cycle (`x_a = x_0`, `S_a = b`) C-1 reads `(X^b + sigma^a) phi(x_0) = sum sigma^{a-1-i} X^{S_i} kappa(x_i)`. Unlike `2^b - 3^a` in the integer identity, the right-hand side is built from the cycle's own vertices, so the identity holds for every closed orbit of every map and constrains none. At `(41, 65)` it holds verbatim for `3x+29` (`3811`, `7055`).

---

## 2. What the run measured

**Exact laws (all `total_errors = 0`).**

| Law | Range | Result |
|---|---|---|
| C-1, `m = 1..6` | `3x+1` (odd `x < 4000`, 1500 random 40-bit), `3x-1`, `3x+5` (incl. `187, 347`), `3x+29` (incl. `3811, 7055`), `5x+1` | 40,218 windows exact |
| Lucas mask of `sigma^m` | `m < 200` | exact |
| C-2 sample-and-hold, orthogonality, prefix-XOR recovery | 5,000 odd `x` (3,000 below 6000, 2,000 random 40-bit) | exact |
| Binomial bit-moment parities `j < m` | odd `x < 3000`, `m = 2, 3, 4` | exact |
| C-3 uniform transport, every count | all odd `x < 2^14`, `m = 1, 2, 3`, `j = 4`, maps `3x+1`, `3x+29`, `5x+1` | exact |

**Statistics.** Three cross-term statistics of C-1 per window: `rho` (cancellation among the `m` carry terms), `dens` (weight of their XOR), `omega` (overlap of `sigma^m x_0` with the shifted boundary of the aggregated carries; identically `0` at `m = 1`).

A. Open orbits against synthetic walks (the same 100 orbits and 50 walks as Stage 237, low 16 bits, unit = orbit or walk):

| `m` | `rho` open / synthetic (z) | `dens` open / synthetic (z) | `omega` open / synthetic (z) |
|---|---|---|---|
| 2 | 0.18704 / 0.18567 (+0.48) | 0.57431 / 0.57710 (−0.71) | 0.21140 / 0.21101 (+0.14) |
| 3 | 0.49369 / 0.49543 (−0.29) | 0.57518 / 0.57149 (+1.10) | 0.24329 / 0.24921 (−2.27) |
| 4 | 0.70838 / 0.71433 (−0.91) | 0.55895 / 0.55765 (+0.29) | 0.24008 / 0.24000 (+0.03) |

B. Cycle vertices against 8 random vertices of the same bit length and the same m-step valuation word (paired differences, all bits). Largest `|z|` per family:

| Family | Units | Largest `|z|` |
|---|---|---|
| `3x+29` at `(41, 65)`: `3811`, `7055` | 82 vertices | 1.21 |
| 65-cycle census `3x+c`, `|c| <= 49` | 23 / 14 / 10 cycles with long enough vertices at `m = 2 / 3 / 4` | 2.48 |
| `3x-1` and `3x+5` cycles of the census | 25 / 10 vertices at `m = 2 / 3` (none at `m = 4`) | 0.85 |
| 50 exact 58-bit `(41, 65)` `3x+c` cycles | 50 cycles, standard errors 0.001 to 0.002 | 1.77 |

Over the 42 gated comparisons the largest `|z|` is **2.48**; the largest of 42 independent standard normals has median 2.40. There is no signal.

Limits of the measurement: the `5x+1` cycles `13` and `17` have at most 9 bits, and most census vertices are too short for a valuation-matched control (1,023 of the census's vertex-windows were skipped); they are covered by the exact laws only. The valuation-matched control is the right one for cycles because a cycle forces `sum k = b`, which biases every statistic that correlates with `k`; an unmatched control would report that size bias as a "separation".

---

## 3. Consequences for the relay

- **Open Ground #5 is closed for every `m`**, by C-1 (composition), C-2 (re-encoding) and C-3 (stationarity), not only for `m in {2, 3, 4}`.
- **A note on the gate itself.** By C-3 the "open orbits against synthetic vertices" comparison always collapses for bit-local vertex statistics. It measures stationarity under the 2-adic shift, so passing it was never possible and failing it carries no information about cycles. A pointwise probe can only show something in a closure-sensitive comparison (cycle against valuation-matched non-cycle, table B). That comparison is the one to gate on from here on.
- Prior art: the product form in C-3 is classical (Terras 1976, Everett 1977, Lagarias 1985). The GF(2)[X] bookkeeping of carries is Stage 237's; C-1 and C-2 are its m-step completion.
