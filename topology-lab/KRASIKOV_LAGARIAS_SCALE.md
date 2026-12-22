# Stage 20 — Krasikov–Lagarias Density Exponent at Levels 12–19, and an Audit of Stage 19

Files: [`kl_scale.c`](kl_scale.c), [`kl_scale_lab.py`](kl_scale_lab.py).

## 0. What this stage is, and is not

- **Is:** a certified lower bound on how many integers reach 1. With $\pi_a(x) = \#\{n \le x : \text{the } 3x+1 \text{ orbit of } n \text{ hits } a\}$, the published refereed record is $\pi_a(x) \ge x^{0.84}$ (Krasikov–Lagarias 2003, level $k = 11$). This stage solves the same linear program at levels $k = 12, \dots, 19$ and obtains $\pi_a(x) \ge x^{0.9094}$.
- **Is not:** progress on the two open halves of the conjecture (Beast A cycles, Beast B divergence). A counting exponent below 1 says nothing about any individual orbit, and even $x^{1-\varepsilon}$ for every $\varepsilon$ would be weaker than the conjecture.
- **Novelty is unresolved.** One web-search summary mentioned an unrefereed 2026 preprint claiming $x^{0.90}$ from the level-18 program; a follow-up search could not locate it. If it exists, the level-18 value here is an independent confirmation of it, and only level 19 would go beyond it. Check before citing any of this as new.

## 1. The system

Krasikov–Lagarias, *Bounds for the 3x+1 problem using difference inequalities*, Acta Arith. 109 (2003), [arXiv:math/0205002](https://arxiv.org/abs/math/0205002). For residues $m \equiv 2 \pmod 3$ modulo $3^k$, with $\alpha = \log_2 3$ and $\bar c_{k-1}^{u} = \min_{j=0,1,2} c_k^{u + j 3^{k-1}}$, the program $L_k^{NT}(\lambda)$ asks for $c > 0$ with

| class of $m$ | inequality (their eqs. 2.9–2.11) |
|---|---|
| $m \equiv 2 \pmod 9$ | $c_k^m \le c_k^{4m}\lambda^{-2} + \bar c_{k-1}^{(4m-2)/3}\lambda^{\alpha-2}$ |
| $m \equiv 5 \pmod 9$ | $c_k^m \le c_k^{4m}\lambda^{-2}$ |
| $m \equiv 8 \pmod 9$ | $c_k^m \le c_k^{4m}\lambda^{-2} + \bar c_{k-1}^{(2m-1)/3}\lambda^{\alpha-1}$ |

**Their Theorem 2.2:** if $1 \le \lambda \le 2$ and $L_k^{NT}(\lambda)$ has a positive feasible solution, then $\pi_a(x) \ge x^{\gamma}$ with $\gamma = \log_2\lambda$ for every $a \not\equiv 0 \pmod 3$ and all sufficiently large $x$.

Everything below is conditional on that published theorem. The contribution here is only the feasible vectors at larger $k$.

The earlier labs ([`siegel_numen_lab.py`](siegel_numen_lab.py) Exp 4, [`beast_b_frontier_lab.py`](beast_b_frontier_lab.py) Exp 1) solve the one-step form of the same system on all units mod $3^k$ in pure Python up to $k = 7$. Their `alpha_cert` values agree with the published table to six digits, which confirms those labs were computing the genuine Krasikov–Lagarias exponent.

## 2. Method

The right-hand side $F_\lambda(c)$ is monotone, concave (a minimum of linear maps) and homogeneous of degree 1. Such a map has a nonlinear Perron eigenvalue $r(\lambda)$, and $L_k^{NT}(\lambda)$ is feasible exactly when $r(\lambda) \ge 1$. So the largest feasible $\lambda$ solves $r(\lambda) = 1$.

`kl_scale.c` never builds a matrix or an LP:

1. **Indexing.** Write $m = 3i + 2$, $i \in [0, N)$, $N = 3^{k-1}$, $M = N/3$. Then $4m \mapsto (4i+2) \bmod N$; for $i = 3t$ the three lifts are $(4t \bmod M) + jM$; for $i = 3t+2$ they are $((2t+1) \bmod M) + jM$. All indices advance by fixed strides, so a sweep is three near-sequential streams with no division.
2. **Phase 1.** Damped value iteration $c \leftarrow \tfrac12 c + \tfrac12 F_\lambda(c)/r$, with $\lambda \leftarrow \lambda\, r^{0.8}$ each sweep, until $\max_m F/c \,/\, \min_m F/c - 1 < 10^{-11}$.
3. **Phase 2 (certificate).** At the critical $\lambda$ the eigenvector has every ratio equal to 1, and changing $\lambda$ with $c$ fixed moves the advanced rows ($m \equiv 8$) and the retarded rows in opposite directions, so no slack can be bought that way. Instead freeze $\lambda_{\text{cert}} = \lambda(1 - 10^{-8})$ and continue iterating until every row satisfies $F_{\lambda_{\text{cert}}}(c)_m \ge (1 + 10^{-9})\,c_m$. A final read-only pass reports the minimum ratio.

Memory is $\tfrac{7}{3} N$ doubles (or $\tfrac43 N$ with the in-place option), against the $\sim 3^{k}$-row LP that stopped the 2003 computation at $k = 11$.

## 3. Results

| $k$ | inequalities $3^{k-1}$ | $\gamma_k$ (certified) | published | $C_k^{\max}$ | sweeps | time | certificate |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 2 | 3 | 0.436588 | 0.4365880 | 1.83169 | 47 | <1 s | float + margin |
| 3 | 9 | 0.611262 | 0.6112620 | 3.48819 | 135 | <1 s | float + margin |
| 4 | 27 | 0.689108 | 0.6891080 | 5.49520 | 106 | <1 s | float + margin |
| 5 | 81 | 0.733579 | 0.7335790 | 9.07562 | 166 | <1 s | float + margin |
| 6 | 243 | 0.760818 | 0.7608180 | 12.87694 | 265 | <1 s | float + margin |
| 7 | 729 | 0.782568 | 0.7825670 | 20.19638 | 266 | <1 s | float + margin |
| 8 | 2,187 | 0.803196 | 0.8031960 | 29.13156 | 303 | <1 s | float + margin |
| 9 | 6,561 | 0.816831 | 0.8168300 | 43.33932 | 358 | <1 s | float + margin |
| 10 | 19,683 | 0.829546 | 0.8295450 | 64.97996 | 324 | <1 s | float + margin |
| 11 | 59,049 | 0.841756 | 0.8417560 | 98.40096 | 361 | <1 s | **exact integer** |
| 12 | 177,147 | **0.853136** | — | 146.96765 | 457 | 0.1 s | **exact integer** |
| 13 | 531,441 | **0.863005** | — | 223.52815 | 497 | 0.4 s | **exact integer** |
| 14 | 1,594,323 | **0.872452** | — | 339.25732 | 533 | 1.9 s | **exact integer** |
| 15 | 4,782,969 | **0.881248** | — | 516.32218 | 570 | 6 s | float + margin |
| 16 | 14,348,907 | **0.889266** | — | 793.05983 | 611 | 18 s | float + margin |
| 17 | 43,046,721 | **0.896611** | — | 1207.44451 | 644 | 40 s | float + margin |
| 18 | 129,140,163 | **0.903288** | — | 1834.78609 | 670 | 141 s | float + margin |
| 19 | 387,420,489 | **0.909437** | — | 2782.62905 | 1497 | 698 s | float + margin (in-place mode) |

$\gamma_k$ is truncated, not rounded. Published columns are from Table 2 of the 2003 paper.

**Validation.** All ten published rows are reproduced: $|\gamma_k - \gamma_k^{\text{pub}}| < 2\times10^{-6}$ (the published values are themselves lower bounds rounded to seven digits), and $C_k^{\max}$ agrees to five significant digits. The two solver modes (two-buffer and in-place) agree to $10^{-11}$ at $k = 2, 7, 11, 13, 15$; level 19 was run in-place only, since the two-buffer mode would need 7.2 GB.

**Two grades of certificate — do not conflate them.**
- *Exact integer* ($k = 11$–$14$, `kl_scale_lab.py` Exp 2): the vector is converted to integers $\lfloor c_m 2^{62}\rfloor$, the three irrational weights are replaced by rational **lower** bounds from 70-digit decimals, and every inequality is checked in exact integer arithmetic with an independent implementation of the residue maps ($4m \bmod 3^k$, $(4m-2)/3$, $(2m-1)/3$ computed directly). `0` violations.
- *Float + margin* (all $k$, in `kl_scale.c`): every inequality holds in double precision with relative slack $\ge 10^{-9}$, about six orders above the worst-case rounding error of a three-term expression. Sound, but not machine-checked in exact arithmetic for $k \ge 15$. Extending Exp 2 to $k = 19$ is a matter of patience (387 M big-integer checks), not of method.

**Stated result (conditional on Theorem 2.2 of Krasikov–Lagarias):** for every $a \not\equiv 0 \pmod 3$ and all sufficiently large $x$,
$$\pi_a(x) \ge x^{0.8724} \ \text{(exact certificate, } k = 14\text{)}, \qquad \pi_a(x) \ge x^{0.9094} \ \text{(float certificate, } k = 19\text{)}.$$

## 4. How fast the deficit closes

| $k$ | $1 - \gamma_k$ | ratio to $k-1$ | $k(1-\gamma_k)$ |
|---:|---:|---:|---:|
| 9 | 0.183169 | 0.9307 | 1.6485 |
| 10 | 0.170454 | 0.9306 | 1.7045 |
| 11 | 0.158243 | 0.9284 | 1.7407 |
| 12 | 0.146864 | 0.9281 | 1.7624 |
| 13 | 0.136994 | 0.9328 | 1.7809 |
| 14 | 0.127548 | 0.9310 | 1.7857 |
| 15 | 0.118752 | 0.9310 | 1.7813 |
| 16 | 0.110733 | 0.9325 | 1.7717 |
| 17 | 0.103388 | 0.9337 | 1.7576 |
| 18 | 0.096711 | 0.9354 | 1.7408 |
| 19 | 0.090562 | 0.9364 | 1.7207 |

- Stage 14 reported $k(1-\gamma_k)$ growing through $k = 7$. It **peaks at $k = 14$ and then falls**, so the deficit shrinks faster than $1/k$.
- A geometric fit on $k \ge 9$ gives $1 - \gamma_k \approx 0.344 \cdot 0.9318^{k}$ (max residual 0.74%), but the level-to-level ratio is creeping upward at the top (0.9337, 0.9354, 0.9364), so the true law is somewhat slower than geometric.
- $C_k^{\max}$ grows by a factor $\approx 1.52$ per level (slightly above $3/2$): the feasible vector becomes steadily more unbalanced.
- **Reach of the method.** Taking the geometric fit at face value (optimistic), $\gamma \ge 0.95$ needs $k \approx 28$ ($7.6 \times 10^{12}$ inequalities) and $\gamma \ge 0.99$ needs $k \approx 51$ ($7 \times 10^{23}$). Each level costs $3\times$ the memory and removes under 7% of the remaining deficit. Brute-force scaling cannot reach $\gamma \to 1$; that would need an explicit self-similar family of feasible vectors valid for all $k$, which is the open Applegate–Lagarias conjecture $\pi_a(x) \ge x^{1-\varepsilon}$.

## 5. Audit of Stage 19 ([`SOLITON_TOPOLOGY_THEORY.md`](SOLITON_TOPOLOGY_THEORY.md))

`soliton_topology_lab.py` re-runs cleanly (`exit 0`, 4.2 s), so the numbers are reproducible; the $\beta_1$ row below was also re-derived independently. The question is what they mean. Each headline is a true statement that follows from something already in the ledger; none is a new constraint on $3x+1$.

| Stage 19 headline | What it actually is |
|---|---|
| "$\chi_{-2}$ chirality theorem": $c \in \{+1,-5,-7\}$ bursts, $c \in \{-1,+5,+7\}$ "spin-locks" | $8 \mid 3^k - c$ for some $k$ iff $c \bmod 8 \in \{1, 3\}$, the subgroup generated by 3 in $(\mathbb{Z}/8)^\times$. The Jacobi symbol $(-2/c)$ is $+1$ on exactly those classes, so the "character" is a relabelling. The "trapped" $3x-1$ cycles from $2^k + 1$ at $k = 2, 4$ are the two known 1-circuits of $3x-1$ (Steiner-type), already covered by `beast_a_circuits.py`. It does not explain why $3x+1$ has none beyond $\{1\}$. |
| "Relativistic light cone" $\lvert x_t' - x_t\rvert = 3^t 2^{64 - S_t}$ | Each branch of the map is affine, so two inputs sharing a parity prefix differ by exactly this factor (Terras). The cone ends where the parities first differ. The coalescence counts (35, 70, 0 per 1000) are single-sample empirical rates with no error bars. |
| "Forman–Morse / Betti" $\beta_1 = 0, 1, 4$ for $c = +1, -1, +5$ | A functional graph has one cycle per component, so $\beta_1$ of the undirected truncated orbit graph equals the number of odd-step cycles of length $\ge 3$ inside the window: none for $c=+1$ (only the fixed point 1); one for $c=-1$ (lengths 1, 2, 7); four for $c=+5$ (lengths 1, 1, 3, 3 and two long ones). It is the known cycle list recounted, not an independent invariant. |
| "$\Lambda_{+1}^{\text{odd}} \cong \Lambda_{-1}^{\text{odd}}$ strict isometry with flipped orthant" | Immediate from $T_{-1}(x) = -T_{+1}(-x)$, the conjugacy recorded in row 1 of the ledger. |

Net effect on the open barrier: none. Stage 19 is a re-description, and its physics vocabulary ("soliton", "spin-lock", "relativistic") should not be read as mechanism.

## 6. The $L \le 102$ circuit claim

Flagged here as unaudited when this stage was written. It has since been audited in Stage 21: see [`THEOREM_M_AUDIT.md`](THEOREM_M_AUDIT.md). The result held up.

## 7. Reproduce

```bash
python3 topology-lab/kl_scale_lab.py
```

```bash
KL_KMAX=18 python3 topology-lab/kl_scale_lab.py
```

The first takes about 7 seconds (levels 2–14, exact certificates for 11–14). The second re-runs levels 15–18 (about 4 minutes, 2.5 GB). `KL_KMAX=19` adds level 19 in in-place mode (about 12 more minutes, 4.1 GB).
