# Stage 203 — Swing A: Non-Commutative Inverse Semigroup, Twisted-Cuntz $C^*$-Algebra $\mathcal{A}_{q,c}$, & Sign-Flip Positivity Dichotomy

**Verification script:** [`noncommutative_semigroup_lab.py`](noncommutative_semigroup_lab.py) (`0.129s`, `exit 0`, zero discrepancies)

> **Executive Verdict:**  
> Moving to the non-commutative inverse semigroup / twisted-Cuntz operator picture cleanly isolates **why Wall W2 breaks between `3x+1` and `3x-1`**: over $\mathbb{Z}$ they are unitarily conjugate ($J S_{+1} J = S_{-1}$), so *every* 2-adic, 3-adic, modular, or two-sided algebraic invariant is identical for $+1$ and $-1$. The **only** symmetry-breaker is the Toeplitz positivity cutoff $P_+ = \mathbf{1}_{\mathbb{O}_{>0}}$, which flips every inverse Syracuse word's fixed-point sign and yields the exact **Sign-Flip Contraction Dichotomy (Theorem NC1)**: every positive-integer fixed point of `3x+1` lies in the *expanding* inverse regime ($\lambda_w = 2^S/3^r > 1$), whereas every cycle of `3x-1` lives in the *contracting* inverse regime ($\lambda_w < 1$). However, testing against **`3x+5` and `5x+1` kills any pure sign/order-theoretic axiom** — both siblings share the exact expanding positivity dichotomy (`Contr(x*>0) = 0`) yet admit small positive integer cycles (`3x+5`: `1, 5, 19, 23`; `5x+1`: `1, 13, 17`), proving that separating `3x+1` requires arithmetic divisibility $2^S - q^r \mid c W_r(\mathbf{k})$ (connecting directly back to Stage 200's surplus identity) and that finite-box $K_0 / K_1$ analysis still hits Walls W4/W5.

---

## 1. Prior-Work Audit (`collatz-switch-approach-when-stuck`)

Before building Stage 203, web and ledger searches confirmed what is already in print:

1. **Takehiko Mori**, *"Application of Operator Theory for the Collatz Conjecture"*, arXiv:2411.08084 (published in *Advances in Operator Theory*), and follow-up work on $qx+r$ maps and Cuntz algebra representations:
   - Constructs single-operator, two-operator, and Cuntz-algebra representations on Hilbert space $\ell^2(\mathbb{N}_{\ge 1})$ and proves that the Collatz conjecture is equivalent (in the two-operator and Cuntz-algebra settings) to the **absence of non-trivial reducing subspaces** (irreducibility).
   - *Gap relative to solving Collatz:* Mori's equivalence is reformulative—establishing irreducibility of the infinite-dimensional algebra $\mathcal{A}_{q,c}$ is as hard as ruling out cycles and divergent orbits, and Mori does not resolve the sibling separation mechanism ($3x+1$ vs $3x-1$, $3x+5$, $5x+1$).
2. **Baumslag–Solitar / Inverse-Semigroup $C^*$-Algebras & Leavitt Path Algebras:**
   - $BS^+(m, n)$ and affine $ax+b$ monoid $C^*$-algebras capture irreversible scaling + translation dynamics via $0$-$E$-unitary inverse semigroups and Toeplitz projections, with $K$-theory studied via Baum–Connes.
   - *What Stage 203 adds:* An explicit bounded twisted-Cuntz operator check $U_{q,c} = A^* + B_c$ on $\ell^2(\{1,\dots,N\})$, the exact $\mathbb{Z}$-sign-flip unitary equivalence $J S_{+1} J = S_{-1}$ isolating $P_+$ as the unique W2-breaking seam, the exact affine commutator translation law, the Sign-Flip Contraction Dichotomy (**Theorem NC1**), and a full 4-map sibling stress-test (`3x+1`, `3x-1`, `3x+5`, `5x+1`).

---

## 2. Twisted-Cuntz Presentation $U_{q,c} = A^* + B_c$ (Experiment 1)

On $\mathcal{H} = \ell^2(\mathbb{N}_{\ge 1})$ for odd $q \ge 3$ and odd $c \in \mathbb{Z}$ with $q + c \ge 2$, define two partial-isometric / isometry generators:
$$A e_n = e_{2n}, \qquad B_c e_n = \begin{cases} e_{qn+c}, & n \text{ odd}, \\ 0, & n \text{ even}. \end{cases}$$
Then $U_{q,c} := A^* + B_c$ acts as the exact forward Collatz transfer operator $U_{q,c} e_n = e_{T_{q,c}(n)}$, satisfying on $\mathcal{H}$:
1. $A^* A = I$ and $I - A A^* = P_{\text{odd}}$ (projection onto odd integers);
2. $B_c^* B_c = I - A A^* = P_{\text{odd}}$;
3. $B_c A = 0$ identically everywhere (so $A^* B_c^* = 0$);
4. $B_c B_c^* = P_{q\mathbb{O}+c} \le A A^*$ (range supported on $n \equiv q+c \pmod{2q}$, $n \ge q+c$);
5. $(U_{q,c} U_{q,c}^*)_{n,n} = d_{\text{in}}(n) = 1 + \mathbf{1}_{\{n \ge q+c,\; n \equiv q+c \pmod{2q}\}} \in \{1, 2\}$.

### Experiment 1 Verification on Compressed Box $\ell^2(\{1,\dots,1000\})$

| Sibling | IdErr | `EscFull` (`(q-1)/(2q)`) | `EscShort` (`(q-2)/(2q)`) | Interior $K_1$ Cycles (`N=1000`) | Minimal Odd Cycle Sets Inside $\{1,\dots,1000\}$ |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `3x+1` | `0` | `0.3330` (`0.3333`) | `0.1670` (`0.1667`) | `1` | `{1}` |
| `3x-1` | `0` | `0.3330` (`0.3333`) | `0.1660` (`0.1667`) | `3` | `{1}`, `{5, 7}`, `{17, 25, 37, 41, 55, 61, 91}` |
| `3x+5` | `0` | `0.3340` (`0.3333`) | `0.1670` (`0.1667`) | `4` | `{1}`, `{5}`, `{19, 31, 49}`, `{23, 29, 37}` |
| `5x+1` | `0` | `0.4000` (`0.4000`) | `0.3000` (`0.3000`) | `3` | `{1, 3}`, `{13, 33, 83}`, `{17, 27, 43}` |

All `5` twisted-Cuntz operator identities passed with `0` discrepancies across all `4` siblings.

---

## 3. Exact $\mathbb{Z}$-Unitary Sign-Flip Equivalence $J S_{+1} J = S_{-1}$ (Experiment 2)

Let $J : \ell^2(\mathbb{O}_{\mathbb{Z}}) \to \ell^2(\mathbb{O}_{\mathbb{Z}})$ be the unitary involution $(J e_m) = e_{-m}$. Because
$$3(-m) + 1 = -(3m - 1),$$
and $v_2(-y) = v_2(y)$, the Syracuse map satisfies $S_{+1}(-m) = -S_{-1}(m)$ identically on all odd integers $\mathbb{O}_{\mathbb{Z}}$. Furthermore, for both $c \in \{+1, -1\}$, every inverse branch $g_{c,k}(m) = (2^k m - c)/3$ ($k \ge 1$) satisfies:
$$m \ge 1 \implies 2^k m - c \ge 2 - 1 = 1 > 0, \qquad m \le -1 \implies 2^k m - c \le -2 + 1 = -1 < 0.$$
Hence $\ell^2(\mathbb{O}_{\mathbb{Z}}) = \ell^2(\mathbb{O}_{>0}) \oplus \ell^2(\mathbb{O}_{<0})$ is an **exact orthogonal direct-sum decomposition** for every $g_{c,k}$ and $S_c$.

- **Verified (`0` errors):** `5,002` consecutive odd integers $m \in [-5001, 5001]$ satisfy $S_{+1}(-m) = -S_{-1}(m)$ with identical $v_2$; `6,680` valid inverse branches ($k=1..10$, $|m| \le 1001$) exhibit `0` zero crossings.
- **Structural consequence (Wall W2):** Every property preserved under $J$ — all congruence classes mod $M$, all 2-adic Mahler series / parity-word complexity bounds, all 3-adic norms, and all two-sided abstract algebraic relations on $\mathbb{Z}$ — cannot distinguish `3x+1` from `3x-1`. The **sole** W2-breaking seam is the Toeplitz positivity projection $P_+ = \mathbf{1}_{\mathbb{O}_{>0}}$.

---

## 4. Affine Commutator Law & Theorem NC1: Sign-Flip Contraction Dichotomy (Experiment 3)

In the affine group $\Gamma_q = \mathbb{Z}[1/(2q)] \rtimes \langle 2, q \rangle$, any Syracuse inverse word $w = g_{c, k_1} \circ \dots \circ g_{c, k_r}$ of length $r$ and sum $S = \sum_{i=1}^r k_i$ acts as
$$w(x) = \lambda_w x - \frac{c W_r(\mathbf{k})}{q^r}, \qquad \lambda_w = \frac{2^S}{q^r}, \qquad x^*(w) = \frac{c W_r(\mathbf{k})}{2^S - q^r},$$
where $W_r(\mathbf{k}) = \sum_{j=0}^{r-1} q^{r-1-j} 2^{s_j} > 0$.

1. **Exact Commutator Translation Law:** Writing $u(x) = \lambda_u x + (1 - \lambda_u)x^*(u)$, the group commutator $[u, v] = u v u^{-1} v^{-1}$ is a pure translation:
   $$[u, v](x) = x + (1 - \lambda_u)(1 - \lambda_v)\bigl(x^*(u) - x^*(v)\bigr).$$
   In particular, $[u, v] = \mathrm{id}$ (assuming $\lambda_u, \lambda_v \ne 1$) iff $u$ and $v$ share the same fixed-point axis $x^*(u) = x^*(v)$. Verified across `4,800` rational evaluations (`112` same-axis cases) with `0` errors.

2. **Theorem NC1 (Sign-Flip Contraction Dichotomy):** Since $W_r(\mathbf{k}) > 0$ for every word:
   - **If $c > 0$ (`3x+1`, `3x+5`, `5x+1`):** $x^*(w) > 0 \iff 2^S > q^r \iff \lambda_w > 1$. Thus **every** inverse word with a positive fixed point is strictly **expanding** ($\lambda_w > 1$), and **zero** contracting inverse words ($\lambda_w < 1$) have positive fixed points.
   - **If $c < 0$ (`3x-1`):** $x^*(w) > 0 \iff 2^S < q^r \iff \lambda_w < 1$. Every positive fixed point — including all cycle basins `{1}`, `{5, 7}`, `{17, 25, 37, 41, 55, 61, 91}` — lives in the **contracting** inverse regime ($\lambda_w < 1$).

### Experiment 3 Sweep (`10,195` words: $r=1..5$ over $\{1..5\}$, $r=6$ over $\{1..4\}$, $r=7$ over $\{1..3\}$, plus `3x-1` cycle-17 rotations)

| Sibling | Contracting (`x*>0 / x*<0`) | Expanding (`x*>0 / x*<0`) | Positive Odd Integer Fixed Points Found ($r \le 7$) |
| :--- | :---: | :---: | :--- |
| `3x+1` | `0 / 409` | `9,786 / 0` | `1 (EXP, r=1, S=2)` |
| `3x-1` | `409 / 0` | `0 / 9,786` | `1 (CON r=1 S=1)`, `{5,7} (CON r=2 S=3)`, `{17,25,37,41,55,61,91} (CON r=7 S=11)` |
| `3x+5` | `0 / 409` | `9,786 / 0` | `1 (EXP r=1 S=3)`, `5 (EXP r=1 S=2)`, `{19,31,49,23,29,37} (EXP r=3 S=5)` |
| `5x+1` | `0 / 3,714` | `6,481 / 0` | `{1,3} (EXP r=2 S=5)`, `{13,33,83,17,27,43} (EXP r=3 S=7)` |

(`Sign-Flip Contraction Dichotomy errors = 0`; `3x-1` cycle-17 exact Syracuse word dynamically verified as `k = (1, 1, 1, 2, 1, 1, 4)`, `r = 7`, `S = 11`.)

---

## 5. Wild Axiom NC-1 & Sibling Stress-Test (Experiment 4)

**Wild Axiom NC-1 (Expanding-Only Integer Rigidity in $\mathcal{S}_{3,+1}^+$ — Hypothesis):**
> Suppose $c > 0$ and the Toeplitz-compressed semigroup $\mathcal{S}_{q,c}^+$ on $\mathbb{O}_{>0}$ has no non-trivial contracting positive-axis elements ($\lambda_w < 1 \implies x^*(w) < 0$), and furthermore no expanding word $w$ satisfies $(2^S - q^r) \mid c W_r(\mathbf{k})$ outside the trivial cycle.

- **Depth-2 Constructible Right-Ideal Partition (`0` errors):** With backward generators $a(n) = 2n$ ($A$) and $b_c^*(2n) = (2n - c)/3$ ($B_c^*$, odd codomain),
  - For `3x+1`: $\operatorname{ran}(B_{+1}^* A^2) = 4\mathbb{Z}_{\ge 0} + 1$ (fixes `1`) and $\operatorname{ran}(B_{+1}^* A B_{+1}^*) = 4\mathbb{Z}_{\ge 0} + 3$, disjointly partitioning $\mathbb{O}_{>0}$ (`50` + `50` elements in `[1..199]`).
  - For `3x-1`: the partition **swaps** parity ($\operatorname{ran}(B_{-1}^* A^2) = 4\mathbb{Z}_{\ge 0} + 3$ with no fixed point; $\operatorname{ran}(B_{-1}^* A B_{-1}^*) = 4\mathbb{Z}_{\ge 0} + 1$), while depth-1 $B_{-1}^* A$ already fixes `1`.
- **Finite-Box $K_1$ / Escape Scaling (`N = 100, 500, 2000`):**
  - `3x+1` stays at `1` closed cycle across $N \in \{100, 500, 2000\}$ (`Esc = 0.3300, 0.3340, 0.3335`), while `3x-1` saturates at `3`, `3x+5` at `4`, and `5x+1` at `3` (`Esc = 0.4000`).
- **Sibling Test Verdict & Honest Wall Audit:**
  1. **Theorem NC1 cleanly separates `3x+1` from `3x-1`** via positivity + contraction direction (`W2` mechanism exposed).
  2. **Axiom NC-1 fails to separate `3x+1` from `3x+5` or `5x+1` by semigroup structure alone:** `3x+5` and `5x+1` satisfy the exact same expanding-only positivity sign law (`Contr(x*>0) = 0`), yet admit non-trivial cycles because $(2^S - q^r) \mid c W_r(\mathbf{k})$ holds at tiny $(r, S) \in \{(3, 5), (3, 7)\}$.
  3. **Walls W4 & W5 remain open:** Finite-box $K_0 / K_1$ invariants cannot exclude cycles whose minimum exceeds box size $N$ (Wall W5) and cannot distinguish convergent orbits from sparse divergent rays that cross $N$ at asymptotic density `1/3` (Wall W4).

---

## 6. Takeaway

Swing A finishes cleanly: **the non-commutative semigroup lens explains *precisely* why W2 breaks `3x+1` vs `3x-1` (Toeplitz positivity $P_+$ flips contracting fixed points into expanding ones), while confirming that eliminating `3x+5` and `5x+1` still reduces to arithmetic divisibility of $c W_r(\mathbf{k})$ by $2^S - q^r$** — unifying back with Stage 200's surplus equation.
