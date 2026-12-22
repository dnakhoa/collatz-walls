# Stage 237 (Option 3): The Carry-Absorption & Boundary-XOR Semiring ($\iota' : \mathbb{N}_{>0} \hookrightarrow \mathcal{W}'$) & 1-Stage Kill-Gate Verdict

CORE_AXES: Carry-Absorption & Boundary-XOR Semiring W' = Gamma_{>0} x B with exact Z_{>=0}[X] polynomial 2-cocycle laws (E_+, E_x), positive-even boundary parity s_2(d(n)) in 2*N_{>0} (killing W2 and 1/D), and Binomial Bit-Moment Conservation Tower (Q0, Q1) separating 3x+29 from 3x+1 at (41, 65).
KILL_GATE_1_STAGE: Option 3 (Stage 237) — verify W' semiring cocycle/distributivity laws and Bit-Boundary Orthogonality, test (Q0, Q1) separation across the full 65-cycle census (including 3x+29 at (41, 65) vs 596 3x+1 seeds), 50 58-bit rational cycles, and 3 5x+1 cycles, and run the 1-stage scale-invariance kill gate against 50 synthetic 40-bit adjacent-coprime cyclic walks (a=41).

> **Honest Mathematical Disclaimer & 1-Stage Kill-Gate Verdict (`SYNTHETIC_40BIT_BASELINE_COLLAPSE`):**
> **The Collatz conjecture is not proved here.** Addressing the referee audit of Stage 235 (where `(max, +)` tuples lacked an algebraic coupling to multiplication and `+1` carries) and incorporating Fable's `e0ff0fe` `65`-cycle census correction + retirement of `Axiom Kt-W3` / `dWPHP` / `tau`, we built a genuine non-ring algebraic embedding $\iota' : \mathbb{N}_{>0} \hookrightarrow \mathcal{W}'$ (`Theorems B-1, B-2, B-3`) and subjected its intrinsic `(3, +1)` Wall-W3 observables to the Gate 3 1-stage kill gate in [`stage237_boundary_carry_semiring_lab.py`](stage237_boundary_carry_semiring_lab.py) (`1.424s`, `exit 0`, `total_errors=0`).
> **Algebraic & Benchmark Wins:** $\mathcal{W}'$ obeys exact $\mathbb{Z}_{\ge 0}[X]$ polynomial 2-cocycle distributivity across both $+$ and $\times$ (`2,000/2,000`), kills `W2` (`-1`) and rational `1/D` loops via positive-even boundary parity $s_2(\partial(n)) \in 2\mathbb{N}_{>0}$, proves exact Bit-Boundary Orthogonality $\partial(x) \mathbin{\&} (\partial(\widehat{K}(x)) \gg 1) \equiv 0$ (`12,000/12,000`), and separates **`3x+29` at the critical convergent shape `(41, 65)` (`x_min = 3811, 7055`)** from `3x+1` cleanly via the Binomial Bit-Moment Conservation Tower $(\mathcal{Q}_0, \mathcal{Q}_1) = (4, 13) \neq (1, 1)$ without size bounds or checking $v_{29}(1/29) < 0$.
> **Gate 3 Kill Verdict on Wall W3 (`Theorem B-4`):** Once `(q, c)` is fixed to `(3, +1)`, intrinsic `c`-blind `(3, +1)` step observables (`F0_drift`, `F_isl`, `R_isl`) collapse algebraically onto vertex coboundaries (`Theorem B-4`) and match `50` synthetic 40-bit adjacent-coprime cyclic walks (`F0_drift = +1.214` open vs `+1.412` synth; `R_isl = 0.394` open vs `0.386` synth). The intrinsic vertex-coboundary Wall-W3 route is **killed cleanly in 1 stage**.

> **Prior Art Credited:** Rational cycle integrality $x(\mathbf{v}) = W(\mathbf{v})/D$ is Böhm & Sontacchi (1978) / Lagarias (1990); seed bounds $x_{\min} \le c/(q(\rho^{1/a}-1))$ are Crandall (1978) / Eliahou (1993); the `65`-cycle census (`x_min < 8000`, uncapped) and retirement of `Axiom Kt-W3` / `dWPHP` / `tau` follow Fable's Stages 235–236 (`e0ff0fe`). Neither `Levin-Kt`, `dWPHP`, nor `tau` is used here.

---

## Gate 1 — Literature Novelty Search & Pre-Build Abort (Before Coding)

1. **Aborted Candidate (`Scalar Kummer Carry 2-Cocycle`):** Pre-build search of `"carry cocycle" "Collatz" vixra OR arxiv` and `"mnemonic arithmetic" "Collatz"` surfaced an exploratory viXra preprint defining a scalar additive carry 2-cocycle central extension (`palimpsest monoid`) and Pal Choudhury's `CVT-XOR` dynamical trees. Per Gate 1, we **aborted** the scalar additive central extension immediately.
2. **Cleared Novelty (`0` Prior Collatz Hits):** Web and arXiv searches (`"Collatz" "bit-torque" OR "binomial bit moments" "carry polynomial"`, `site:arxiv.org "Collatz" "carry" "2-cocycle" OR "Schreier" semiring`, `"Boundary-Carry" OR "Bit-Wall Orthogonality" "Collatz"`, `"Collatz" "partial(x)" "runs_1" OR "carry-absorption semiring"`) confirmed **0 prior Collatz literature hits** for:
   - the coupled additive-multiplicative polynomial 2-cocycle semiring $(\mathcal{W}', \boxplus, \boxtimes)$ projecting $(E_+, E_\times) \in \mathbb{Z}_{\ge 0}[X]^2$ onto a non-cancellative Boolean carry-irreversibility fiber,
   - the Bit-Boundary Orthogonality & Second-Boundary Island Law ($\partial(x) \mathbin{\&} (\partial(\widehat{K}(x)) \gg 1) \equiv 0$), and
   - the Binomial Bit-Moment Conservation Tower $(\mathcal{Q}_0, \mathcal{Q}_1)$ separating `3x+29` from `3x+1` at `(41, 65)`.

---

## Gate 2 — Algebraic Theorems & Paper-and-Pencil Falsification

### Theorem B-1 (True Non-Ring Coupling in $(\mathcal{W}', \boxplus, \boxtimes)$ — Fixes Stage 235)
For $n \in \mathbb{N}_{>0}$, let $P_n(X) = \sum_{j=0}^{B(n)} b_j(n) X^j \in \{0, 1\}[X] \setminus \{0\}$. Confluent binary carry reduction $2 X^j \to X^{j+1}$ defines unique carry-defect polynomials $E_+(a, b)(X) \in \{0, 1\}[X]$ and $E_\times(a, b)(X) \in \mathbb{Z}_{\ge 0}[X]$ via $P_a + P_b - P_{a+b} = (2 - X)E_+(a, b)$ and $P_a P_b - P_{ab} = (2 - X)E_\times(a, b)$, obeying three exact $\mathbb{Z}_{\ge 0}[X]$ 2-cocycle identities:
1. $E_+(a, b) + E_+(a+b, c) = E_+(a, b+c) + E_+(b, c)$,
2. $E_\times(a, b) P_c + E_\times(ab, c) = P_a E_\times(b, c) + E_\times(a, bc)$,
3. $P_a E_+(b, c) + E_\times(a, b+c) = E_\times(a, b) + E_\times(a, c) + E_+(ab, ac)$, with $E_\times(2^k, x) \equiv 0$.

Define $\chi_+(a, b) := \mathbf{1}_{E_+(a,b) \neq 0}$ (`(a & b) != 0`), $\chi_\times(a, b) := \mathbf{1}_{E_\times(a,b) \neq 0}$ (`s_2(a) s_2(b) > s_2(ab)`), base set $\Gamma_{>0} := \{(\mathbf{v}(n), P_n(X)) : n \in \mathbb{N}_{>0},\ s_2(\partial(n)) \in 2\mathbb{N}_{>0}\}$, and semiring $\mathcal{W}' := \Gamma_{>0} \times \{0, 1\}$ with $\iota'(n) := ((\mathbf{v}(n), P_n), 0)$:
$$(u_1, d_1) \boxplus (u_2, d_2) := \bigl(u_{n_1 + n_2},\ d_1 \vee d_2 \vee \chi_+(n_1, n_2)\bigr), \qquad (u_1, d_1) \boxtimes (u_2, d_2) := \bigl(u_{n_1 n_2},\ d_1 \vee d_2 \vee \chi_\times(n_1, n_2)\bigr).$$
Because $\mathbb{Z}_{\ge 0}[X]$ has zero-sum-free addition, non-zeroness of the LHS and RHS of identities (1)–(3) match identically, proving $(\mathcal{W}', \boxplus, \boxtimes)$ is associative, commutative, and **strictly distributive** (`not` a set-theoretic `(max, +)` tuple!). Moreover $\iota'(2^k) \boxtimes \iota'(x) = \iota'(2^k x)$ is exact, and $(a, 0) \boxplus (a, 1) = (2a, 1) = (a, 1) \boxplus (a, 1)$ collapses the carry fiber in any ring.

### Theorem B-2 (Bit-Boundary Parity Exclusion & Boundary-Carry Orthogonality)
With $\partial(n) := n \oplus (2n)$ and binary bit-sum $s_2$:
- **Two-Cut Boundary Exclusion (`W2` + `1/D`):** Every $n \in \mathbb{N}_{>0}$ has **positive even** weight $s_2(\partial(n)) = 2\,\mathrm{runs}_1(n) \in 2\mathbb{N}_{>0}$. In $\mathbb{Z}_2$, negative integers have **odd** boundary weight ($s_2(\partial(-1)) = 1$, killing `W2`), and odd-denominator rationals $x_0/D \in \mathbb{Z}_{(2)} \setminus \mathbb{Z}$ have infinite periodic tail $s_2(\partial(x_0/D)) = +\infty$ (killing rational `1/D` loops).
- **Orthogonality & Second-Boundary Island Law:** For every odd $x > 0$ with $\widehat{K}(x) = 1 + 2K(x)$:
  $$2^k T(x) = \partial(x) \oplus \widehat{K}(x), \qquad \partial(x) \mathbin{\&} \bigl(\partial(\widehat{K}(x)) \gg 1\bigr) \equiv 0, \qquad 2^k \partial(T(x)) = (x \oplus 4x) \oplus \partial(\widehat{K}(x)),$$
  forcing $1 \le \mathrm{runs}_1(\widehat{K}(x)) \le \mathrm{runs}_1(x)$ and $\mathrm{runs}_1(T(x)) = \frac{1}{2} s_2(x \oplus 4x) + \mathrm{runs}_1(\widehat{K}(x)) - s_2((x \oplus 4x) \mathbin{\&} \partial(\widehat{K}(x)))$.

### Theorem B-3 (Binomial Bit-Moment Conservation Tower & `(41, 65)` `3x+29` vs `3x+1` Separation)
Evaluating $(1 + X)P_{x_i}(X) + P_c(X) - X^{k_i} P_{x_{i+1}}(X) = (2 - X)K_i^{(c)}(X)$ at $X = 1 + Y$ with binomial bit-moments $M_0(A) = \sum_j a_j$ and $M_1(A) = \sum_j j\, a_j$ gives exact loop charges on every positive `3x+c` cycle $\gamma$:
$$\mathcal{Q}_0(\gamma) := \frac{1}{a}\sum_{i=0}^{a-1}\bigl(M_0(K_i^{(c)}) - M_0(x_i)\bigr) = M_0(c) = s_2(c), \qquad \mathcal{Q}_1(\gamma) := \frac{1}{a}\sum_{i=0}^{a-1}\bigl(M_1(K_i^{(c)}) - M_1(x_i) + k_i M_0(x_{i+1}) - 2 M_0(x_i)\bigr) = M_0(c) + M_1(c).$$
For odd $c > 0$, $(\mathcal{Q}_0, \mathcal{Q}_1) = (1, 1) \iff c = 1$ (no size bound, no finite modulus `W4`, and no $v_{29}(1/29) < 0$ check). Under the `(3, 1)`-gauge, `5x+1` cycles satisfy $\mathcal{Q}_1 = 1 + \frac{1}{a}\sum M_0(x_i) \neq 1$.

### Theorem B-4 (Carry-Coboundary No-Go Theorem for Wall W3)
Once `(q, c) = (3, +1)` is fixed, any single-step conservation defect built from $M_0$, $M_1$, or $\mathrm{runs}_1$ reduces to a vertex coboundary $\Phi(T(z)) - \Phi(z)$ (`= 0` identically on any closed `(3, +1)` cycle) and matches the 40-bit drift expectation on random odd tuples (`Wall W3`).

---

## Gate 3 — Computational Verification & 1-Stage Kill Gate (`stage237_boundary_carry_semiring_lab.py`)

Verified command: `python3 topology-lab/stage237_boundary_carry_semiring_lab.py` — **`total_errors=0`**, **`elapsed=1.424s`**, exit `0`.

### Experiment 1 — Semiring $\mathcal{W}'$ & Bit-Boundary Orthogonality
- `2,000 / 2,000` triples: all three $\mathbb{Z}_{\ge 0}[X]$ polynomial 2-cocycle laws, `chi_plus`/`chi_mul` identities, strict distributivity of $(\mathcal{W}', \boxplus, \boxtimes)$, dyadic homomorphism $\iota'(2^k) \boxtimes \iota'(a) = \iota'(2^k a)$, and ring-collapse `(a, 0) + (a, 1) == (a, 1) + (a, 1)` (`0` errors).
- `12,000 / 12,000` odd integers (`10,000` in `[1, 19999]` + `2,000` 40-bit): `0` violations of $\partial(x) \mathbin{\&} (\partial(\widehat{K}(x)) \gg 1) = 0$, $2^k \partial(T(x)) = (x \oplus 4x) \oplus \partial(\widehat{K}(x))$, $1 \le \mathrm{runs}_1(\widehat{K}(x)) \le \mathrm{runs}_1(x)$, and the second-boundary island law; `neg1_2adic_parity = 1` (odd, `W2` excluded).

### Experiment 2 — Full `65`-Cycle Census & Critical Shape `(41, 65)` (`3x+29` vs `3x+1`)
- Uncapped census (`x_min < 8000`): **`65`** primitive `3x + c` cycles (`1` `c = 1`, `19` `c < 0` including `x_min = 4819` for `3x - 23`, and `45/45` `c > 1` with exact $\mathcal{Q}_0 = s_2(c) \ge 2$) + `50/50` exact 58-bit `(41, 65)` `3x+c` cycles with $\mathcal{Q}_0 \ge 2$ (`50/50` bosonic) + `3/3` `5x+1` cycles (`1, 13, 17`) breaking `(3, 1)`-gauge $\mathcal{Q}_1 \in \{2.5, 4.0, 4.333\}$ and boundary-carry orthogonality (`3/3`).

| Map at `(a, b) = (41, 65)` | Seed / Search | `peak` | $(\mathcal{Q}_0, \mathcal{Q}_1)$ | Bosonic Steps ($\kappa \ge 2$) |
|---|---|---|---|---|
| `3x + 29` primitive cycle #1 | `x_min = 3811` | `2,277,097` | `(4.0, 13.0)` ($\neq (1, 1)$) | `15 / 41` (`max_kappa = 2`) |
| `3x + 29` primitive cycle #2 | `x_min = 7055` | `1,051,393` | `(4.0, 13.0)` ($\neq (1, 1)$) | `16 / 41` (`max_kappa = 2`) |
| `3x + 1` exhaustive Crandall–Eliahou | `596` odd seeds (`x_0 <= 1191`) | `0` closures | Trivial `x_0=1`: `(1.0, 1.0)` | `0` (Pauli-clean) |

### Experiment 3 — Mandatory 1-Stage Kill Gate on Intrinsic `(3, +1)` Coboundaries

| Trajectory Family | `F0_drift` | `F1_norm` | `F_isl` | `R_isl` | `H_isl` |
|---|---|---|---|---|---|
| `65` primitive `3x+c` cycles | `+1.204` | `+0.394` | `-0.066` | `0.581` | `0.098` |
| `2` critical `(41, 65)` `3x+29` cycles | `+1.073` | `+0.128` | `+0.000` | `0.435` | `0.077` |
| `3` primitive `5x+1` cycles (`1, 13, 17`) | `+1.000` | `+0.243` | `+0.056` | `0.630` | `0.085` |
| `50` exact 58-bit `(41, 65)` `3x+c` cycles | `+1.333` | `+0.256` | `-0.295` | `0.354` | `0.034` |
| `100` open 40-bit `3x+1` orbits (`a = 41`) | `+1.214` | `+0.240` | `-0.099` | `0.394` | `0.060` |
| **`50` synth 40-bit adjacent-coprime walks (`a = 41`)** | **`+1.412`** | **`+0.410`** | **`+0.050`** | **`0.386`** | **`0.042`** |

**1-Stage Kill-Gate Verdict:** `SYNTHETIC_40BIT_BASELINE_COLLAPSE`. Even though $(\mathcal{W}', \boxplus, \boxtimes)$ solves the Stage 235 homomorphism gap (`Theorem B-1`), kills `W2` and `1/D` (`Theorem B-2`), and separates `3x+29` at `(41, 65)` via $(\mathcal{Q}_0, \mathcal{Q}_1)$ (`Theorem B-3`), intrinsic `c`-blind `(3, +1)` step observables collapse onto the `50` synthetic 40-bit baseline (`Theorem B-4`). **We kill the intrinsic vertex-coboundary Wall-W3 route cleanly in 1 stage.**
