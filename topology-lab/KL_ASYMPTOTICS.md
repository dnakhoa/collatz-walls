# Stage 25 — The Density-Exponent Line: Exact Certificates to Level 20 and the Asymptotics of $\gamma_k$

Files: [`kl_asymptotics_lab.py`](kl_asymptotics_lab.py), [`kl_exact_cert.c`](kl_exact_cert.c), [`kl_scale32.c`](kl_scale32.c); builds on [`kl_scale.c`](kl_scale.c) and [`KRASIKOV_LAGARIAS_SCALE.md`](KRASIKOV_LAGARIAS_SCALE.md) (Stage 20).

Grades used below: **proved** (argument written out here and checked by one independent reviewer), **computed twice** (two implementations agree), **computed once**, **read at source** (a reading agent fetched the document and reported the passage; the author of this note did not re-read it), **not read**.

## 0. Outcome

- **Not proved at this stage:** $\gamma_k \to 1$, and no bound $\gamma_k \ge 1 - C r^k$. Section 6 says exactly what is missing. *[Changed 2026-12-11: the ledger's Section 35 derives $\gamma_k \ge 1 - C/k$ for large $k$, given Tao's Proposition 1.14 and the argument of an unrefereed 2026 preprint; reviewed once, not refereed. The geometric rate is still not proved.]* Nothing here bears on the Collatz conjecture or on the Global Carry.
- **Certificates (Part A).** $\gamma_{15}, \dots, \gamma_{19}$ are now exact in the same sense as $\gamma_{12}, \dots, \gamma_{14}$: zero violated inequalities in integer arithmetic, weights bounded below by interval arithmetic on rationals, residue maps recomputed independently. Level 20 was added with a single-precision solver and the same exact check. Certified: $\gamma_{19} \ge 0.909437$ (387,420,489 inequalities) and $\gamma_{20} \ge 0.915100$ (1,162,261,467 inequalities), each with zero violations.
- **The condition.** Theorem 2.2 of Krasikov–Lagarias is stated for every level $k \ge 2$, and its proof as read contains no computation specific to a level (read by a reading agent, not re-derived here); the computer enters their paper only to produce the feasible vector at $k = 11$. The solver's program is theirs. Section 2 lists the two places where their proof is brief.
- **Novelty.** The "level 18, $x^{0.90}$" claim exists: L. Mazur, July 2026, unrefereed, machine-checked, certifying the feasible value $\gamma = 0.901$ at $k = 18$ (and $0.88$ at $k = 15$). Later 2026 preprints by the same author and by K. Lau claim positive lower density of predecessor sets, which would supersede every exponent below 1. The refereed record is still $0.84$. What remains unclaimed elsewhere, as far as the search went, is the table of optima $\gamma_{12}, \dots, \gamma_{20}$ and level 19 and 20 as certified values. **Corrected 2026-12-11:** a level-20 certificate, $x^{0.914947}$, is in a preprint of Nikpour and Rabbani (SSRN 7239062) that predates this note; see the ledger ([`OPEN_BARRIER.md`](OPEN_BARRIER.md)), Section 35, item 1.
- **The deficit law (Part B).** The program at $\lambda = 2$ with "minimum over the three lifts" replaced by "mean over the three lifts" is solved exactly by the distribution of Tao's Syracuse random variable (Theorem M). By Lemma A, and assuming the optimum is attained by a vector tight in every row (observed to $10^{-8}$, not proved), the deficit $1 - \gamma_k$ is a function of one number: the mean amount by which the minimum over the top 3-adic digit of that vector falls below the mean. For the Syracuse density that top-digit oscillation decays by a factor near $0.93$ per digit, and its $\theta$-th moments decay like $M(\theta)^D$ with $M(\theta) = 3^{\theta - 1}/(2^\theta - 1)$, matching a branching-random-walk model to three digits for $\theta \ge 1.8$. The model's limit for the $L^1$ rate is $0.9614$; the fitted $0.9318$ is a pre-asymptotic value.
- **New small theorem.** $\gamma_k < 1$ for every $k$ (Theorem S): no finite level of the program can certify exponent 1.

## 1. Exact certificates for levels 15–20

### 1.1 What is checked

For a level $k$ and a real $\lambda$, the program $L_k^{NT}(\lambda)$ asks for $c > 0$ on the residues $m \equiv 2 \pmod 3$ modulo $3^k$ with

$$c_m \le \lambda^{-2} c_{4m} + \begin{cases} \lambda^{\alpha-2}\,\bar c_{(4m-2)/3} & m \equiv 2 \pmod 9 \\ 0 & m \equiv 5 \pmod 9 \\ \lambda^{\alpha-1}\,\bar c_{(2m-1)/3} & m \equiv 8 \pmod 9 \end{cases} \qquad \bar c_u = \min_{j=0,1,2} c_{u + j 3^{k-1}}, \quad \alpha = \log_2 3 .$$

[`kl_exact_cert.c`](kl_exact_cert.c) reads the vector dumped by the solver, multiplies every entry by one power of two (exact in binary floating point) and truncates to an integer $C_m \in (0, 2^{62})$. It is given integers $W_1, W_2, W_3$ with $W_i / 2^{62}$ a **lower** bound for $\lambda^{-2}, \lambda^{\alpha-2}, \lambda^{\alpha-1}$, where $\lambda$ is the stored double read as an exact rational. It then tests $C_m 2^{62} \le W_1 C_{4m} + W_{2,3}\,\bar C$ for every $m$ in unsigned 128-bit arithmetic (products below $2^{125}$). The program is homogeneous and the weights are lower bounds, so zero violations means the integer vector $C$ is a positive feasible point of $L_k^{NT}(\lambda)$ for the real number $\lambda$. No rounding argument is involved.

- **Independent residue arithmetic.** The solver walks indices by fixed strides. The checker recomputes $4m \bmod 3^k$, $(4m-2)/3 \bmod 3^{k-1}$ and $(2m-1)/3 \bmod 3^{k-1}$ from the residue with `%`, and asserts every divisibility and congruence it relies on.
- **Weights.** `weight_enclosures` in the lab encloses $\ln 2$, $\ln 3$, $\ln \lambda$ by the $\operatorname{artanh}$ series with an explicit tail, and the two exponentials by Taylor series with an explicit tail, all in `Fraction` arithmetic with outward rounding at 320 bits. The resulting integer intervals have width 1 and contain the value from 70-digit decimal arithmetic at every level.
- **Cross-checks.** At $k = 11, \dots, 14$ the C checker and the pure-Python checker of Stage 20 both find zero violations and report the same smallest slack to $10^{-12}$. Two negative controls fail as they should: weights computed for $\lambda(1 + 10^{-6})$ give `129,062` violations at $k = 12$, and raising one entry by 1% gives exactly `1`.

### 1.2 Results

| $k$ | inequalities | $\lambda$ (stored double, the certified value) | certified $\gamma = \log_2\lambda$ | violations | smallest slack $- 1$ | vector |
|---|---|---|---|---|---|---|
| 11 | 59,049 | 1.7922309944780919 | 0.841756 | 0 | $1.47 \cdot 10^{-9}$ | double |
| 12 | 177,147 | 1.8064236108105354 | 0.853136 | 0 | $1.17 \cdot 10^{-9}$ | double |
| 13 | 531,441 | 1.8188237779448473 | 0.863005 | 0 | $1.42 \cdot 10^{-9}$ | double |
| 14 | 1,594,323 | 1.8307723385048977 | 0.872452 | 0 | $1.13 \cdot 10^{-9}$ | double |
| 15 | 4,782,969 | 1.8419684305380866 | 0.881248 | 0 | $1.29 \cdot 10^{-9}$ | double |
| 16 | 14,348,907 | 1.8522347839618438 | 0.889266 | 0 | $1.34 \cdot 10^{-9}$ | double |
| 17 | 43,046,721 | 1.8616887376495252 | 0.896611 | 0 | $1.53 \cdot 10^{-9}$ | double |
| 18 | 129,140,163 | 1.8703249496157914 | 0.903288 | 0 | $1.22 \cdot 10^{-9}$ | double |
| 19 | 387,420,489 | 1.878313162306257 | 0.909437 | 0 | $1.15 \cdot 10^{-9}$ | double, solved in place |
| 20 | 1,162,261,467 | 1.8857004416567442 | 0.915100 | 0 | $1.11 \cdot 10^{-6}$ | single precision |

Each row is a **lower** bound $\gamma_k \ge \gamma$. That the listed value is within about $10^{-9}$ of the optimum $\gamma_k$ (within $6 \cdot 10^{-6}$ at level 20) rests on the convergence of the solver's iteration, in floating point; it is not certified, and nothing below needs it except the ratios of Section 5. The hexadecimal bit patterns of the certified $\lambda$ and a hash of each integer vector are in `RECORDED` in the lab. Level 19: 757 s to solve, 8 s to check, 3.1 GB. Level 18: 6 s to check.

$\gamma$ is $\log_2$ of the certified $\lambda$, truncated. "Smallest slack" is $\min_m \mathrm{RHS}/\mathrm{LHS} - 1$ from the exact check; it agrees with the solver's own double-precision figure to all printed digits, so the Stage 20 float certificates were sound.

**Grades.** Levels 11–14: computed twice (C and Python checkers). Levels 15–19: computed once by the exact checker, on a vector produced by a different program; the checker itself is validated at 11–14 and by the negative controls. Level 20: computed once; see 1.3.

**Statement (conditional on Theorem 2.2 of Krasikov–Lagarias, see Section 2).** For every positive integer $a \not\equiv 0 \pmod 3$ there is $C_a > 0$ with

$$\pi_a(x) \ge C_a\, x^{\gamma} \quad (x \ge a), \qquad \gamma = 0.881248\ (k{=}15),\ 0.889266\ (16),\ 0.896611\ (17),\ 0.903288\ (18),\ 0.909437\ (19),\ 0.915100\ (20).$$

In particular $\pi_a(x) \ge x^{0.915}$ for all sufficiently large $x$. The condition is the theorem of a refereed paper whose proof this lab has read through a reading agent and not re-derived; the computation adds only the feasible vectors.

### 1.3 Level 20

A double-precision vector at level 20 needs $8 \cdot 3^{19}$ bytes $= 9.3$ GB, which does not fit beside the system on a 16 GB machine. A single-precision vector needs 4.65 GB, and free memory was measured at 60–67% (about 10 GB) before the run.

[`kl_scale32.c`](kl_scale32.c) is the Stage 20 iteration in single precision, updated in place, with the minimum over the three lifts computed on the fly (no second array) and the sweep split over four threads. Threads read each other's entries while they are being rewritten (chaotic relaxation); this is harmless because the solver is only a search. It starts from the level-19 vector lifted by $c^{(20)}_i = c^{(19)}_{i \bmod 3^{18}}$, which is feasible for the certified level-19 $\lambda$ by the lifting argument of Krasikov–Lagarias (the lifted vector is top-flat, so each minimum over lifts at level 20 is at least the corresponding one at level 19), and it finishes by freezing $\lambda$ at $(1 - 4 \cdot 10^{-6})$ times its estimate and relaxing until every row holds with margin $10^{-6}$ in float arithmetic.

Result of the certified run: 209 sweeps and 14 closing rounds, 190 s; iteration value $\gamma \approx 0.915106$; frozen $\lambda = 1.8857004416567442$, $\gamma = 0.915100510$. The exact checker converts each float to an integer exactly (a float times a power of two) and tests all 1,162,261,467 inequalities in 128-bit integers: **zero violations**, smallest slack $1.11 \cdot 10^{-6}$, $C^{\max}/C^{\min} = 4231.05$, 25 s, 4.65 GB resident.

**Grade: computed once**, in the sense of one exact checker; two separate solver runs gave two different vectors and both passed it (Section 9). The solver is new and its output is not bit-reproducible, but its correctness is not needed: the exact check is the same code path validated at levels 11–14 (double vectors) and at levels 13 and 15 on single-precision vectors (zero violations, exponent $5.8 \cdot 10^{-6}$ below the double-precision value at both). The price of single precision is that $6 \cdot 10^{-6}$ of exponent.

Level 21 would need 13.9 GB in single precision and was not attempted. Half-precision or a 16-bit logarithmic encoding (7 GB) would fit, at a cost in exponent near $10^{-3}$ unless the encoding is chosen with care; that is a possible later stage, not done here.

## 2. What "conditional on Theorem 2.2" means

Source: Krasikov–Lagarias, *Bounds for the 3x+1 problem using difference inequalities*, Acta Arith. 109 (2003), arXiv:math/0205002 v1 (the only arXiv version). **Read at source** by a reading agent: full PDF text and the TeX file.

**Objects.** $T(n) = n/2$ or $(3n+1)/2$. $\pi_a(x)$ counts $n \le x$ with some $T^{(j)}(n) = a$; $\pi_a^*(x)$ counts those whose orbit stays $\le x$ until it reaches $a$. For $y \ge 0$,

$$\phi_k^m(y) = \inf\{\pi_a^*(2^y a) : a \equiv m \pmod{3^k},\ a \text{ not in a cycle}\}.$$

**Their Proposition 2.1 (system $I_k$), for each $k \ge 2$ and all $y \ge 2$:** the three inequalities of Section 1.1 with $c_m$ replaced by $\phi_k^m(y)$, $\lambda^{-2} c_{4m}$ by $\phi_k^{4m}(y-2)$, and the two side terms by $\phi_{k-1}^{(4m-2)/3}(y + \alpha - 2)$ and $\phi_{k-1}^{(2m-1)/3}(y + \alpha - 1)$, where $\phi_{k-1}$ is the minimum over the three lifts. The last one is "advanced": its argument exceeds $y$.

**Their Theorem 2.2.** If $1 \le \lambda \le 2$ and $L_k^{NT}(\lambda)$ has a feasible solution, then for all $m$ and all $y \ge 0$,
$$\phi_k^m(y) \ge \Delta_1\, c_k^m\, \lambda^y, \qquad \Delta_1 = \frac{1}{4 \max_m c_k^m}.$$

**Is the solver's program the one the theorem covers?** Yes. Their (L1)–(L3) are the three rows above with the same classes and weights. Their (L0), $1 \le c_k^m \le C_k^{\max}$, is a normalisation. Their (L4) introduces auxiliary variables $c_{k-1}^m \le$ each lift; the text after it shows these can be set to the minimum over lifts without loss, which is the solver's $\bar c$. "NT" is not expanded in the paper; the table caption reads "No truncation of advanced terms".

**Is anything specific to $k \le 11$?** No. The statement of Theorem 2.2 carries no range of $k$; the range $k \ge 2$ comes from Proposition 2.1 and Theorem 3.1. The proof has three parts, none of which uses a computation:

1. *Back-substitution (their Theorems 3.1, 3.2).* Each advanced term is expanded by substituting $I_k$ into itself, with a deletion rule justified by monotonicity and positivity of $\phi$. The process halts at a system $I_k(EL)$ with retarded terms only. $I_k(EL)$ was computed only for $k \le 5$, but the theorem needs its existence, not its form.
2. *Transfer (Theorem 4.1).* A feasible point of $L_k^{NT}(\lambda)$ gives a feasible point of the program attached to $I_k(EL)$.
3. *Induction on $y$ (Theorem 5.1)* for systems with retarded terms only.

The computer is used once, in their Theorem 6.1, to exhibit a feasible vector at $k = 11$, $\lambda = 1.7922310$.

**Where their proof is brief** (the reading agent's assessment, not a defect found): the self-similarity step that makes the back-substitution halt in Theorem 3.1, and the case $m \equiv 8 \pmod 9$ of Theorem 4.1, which is left as "similar". This lab has not re-proved either.

**From $\phi$ to $\pi_a$.** The paper's Theorem 6.1 says only that the bound "follows from Theorem 2.2". The step, written out: let $a > 0$, $3 \nmid a$. If $a \equiv 1 \pmod 3$ pass to $2a$, since $\pi_a \ge \pi_{2a}$. If $a \equiv 2 \pmod 3$ lies in a cycle, some $4^j a$ does not: $T^{(2)}(4n) = n$, so if $4^j a$ lies in a cycle then so does $a = T^{(2j)}(4^j a)$, and all the $4^j a$ would lie in the one finite cycle through $a$. Also $4^j a \equiv a \equiv 2 \pmod 3$. So there is $a' \equiv 2 \pmod 3$ outside every cycle with $\pi_a(x) \ge \pi_{a'}(x) \ge \pi^*_{a'}(x) \ge \phi_k^{a'}(\log_2(x/a')) \ge \Delta_1 (x/a')^{\gamma}$ for $x \ge a'$, with $\gamma = \log_2 \lambda$; the third inequality holds because $a'$ belongs to the set over which the infimum defining $\phi$ is taken, and the last uses the normalisation $c \ge 1$ of (L0). For $a \le x < a'$, $\pi_a(x) \ge 1 \ge \Delta_1 (x/a')^{\gamma}$. Hence $\pi_a(x) \ge C_a x^{\gamma}$ for all $x \ge a$ with $C_a = \Delta_1 a'^{-\gamma}$, and $\pi_a(x) \ge x^{\gamma'}$ for every $\gamma' < \gamma$ and all large $x$. (**Proved**; included in the review.)

**What the paper does not prove**, and says so: that $\lambda_k = \sup\{\lambda\}$ is attained; that $\gamma_k$ is the best exponent derivable from $I_k$; that $\gamma_k < 1$; strict monotonicity in $k$ (called an open problem there; the reading agent for Applegate–Lagarias 1995 reports that paper as proving it, and the two reports were not reconciled). It does prove $\lambda_k \le \lambda_{k+1}$ by lifting a level-$k$ vector.

**Source typos noted by the reading agent:** (L4) is printed with $3^k$ where $3^{k-1}$ is meant; the definition of $\phi$ has "mod $3^j$"; "(D4)" for (L4).

## 3. Novelty

All items below were fetched and read by a search agent unless marked otherwise; one independent search by the author confirmed that the Mazur preprints are cited by third parties but did not open them.

| Claim | Source | Status | Relation to this lab |
|---|---|---|---|
| $x^{0.84}$, level 11 | Krasikov–Lagarias 2003 | refereed | reproduced (Stage 20) |
| $x^{0.3227}$ by a different method | C. Liu, arXiv:2512.13760 (Dec 2025) | preprint, read | irrelevant to the record; its abstract calls 0.84 the record. Section 13 of the ledger cites it beside Krasikov–Lagarias as if it were a difference-inequality paper; it is not. |
| $x^{0.88}$, level 15 | L. Mazur, cited in the next item | not located | consistent with $\gamma_{15} = 0.88124$ |
| $x^{0.90}$ ($\gamma = 901/1000$ at level 18, exact integer certificate, Lean `native_decide`, Python and C++ replays) | L. Mazur, *Certified $x^{0.90}$ Lower Bounds for Collatz Predecessor Sets*, v2, 17 July 2026, proofatlas.ai | unrefereed, read | consistent with $\gamma_{18} = 0.90328$; a certified feasible value, "not a claimed optimum" |
| positive lower density of predecessor sets, $\pi_a(X) \ge c_a X$ | L. Mazur, two preprints of 6 Sep 2026; K. Lau, *Explicit Positive Lower Density for the Collatz Conjecture* | unrefereed, read (abstract-level claims; proofs not examined) | if correct, supersedes every exponent $< 1$ as a statement about $\pi_a$ |
| values $\gamma_k$ for $k \ge 12$ as optima | searched: theses, OEIS, MathOverflow, repositories | not found | the table in 1.2 |

Wikipedia, Lagarias's annotated bibliography (2000–2009, entry 51) and Tao (2019) all still give $0.84$. No refereed improvement between 2003 and 2026 was found.

**Verdict.** Levels 15 and 18 as *records* are not new: Mazur's certificates precede this stage. The optimum values $\gamma_{12}$–$\gamma_{20}$, and certified exponents at levels 19 and 20 ($0.9094$, $0.9151$), were not found anywhere at the time (a level-20 certificate was found later in a preprint that predates this note: ledger, Section 35, item 1). If the positive-density preprints hold, the interest of these numbers is no longer the record but the behaviour of the program itself, which is the subject of the rest of this note. Those preprints were not examined here and are not relied on.

## 4. Structure of the program

Notation: $[3^k]$ is the set of residues $m \equiv 2 \pmod 3$ modulo $3^k$, $N = 3^{k-1}$ of them. For $c \ge 0$ on $[3^k]$,

$$(F_\lambda c)_m = \lambda^{-2} c_{4m} + s_m(c), \qquad s_m(c) = \lambda^{\alpha-2}\bar c_{(4m-2)/3}\,[m \equiv 2 \ (9)] + \lambda^{\alpha-1}\bar c_{(2m-1)/3}\,[m \equiv 8 \ (9)],$$

so $L_k^{NT}(\lambda)$ is feasible iff some $c > 0$ has $c \le F_\lambda c$. $F_\lambda$ is monotone, homogeneous of degree 1, continuous, and superadditive. $|c| = \sum_m c_m$. A vector is *top-flat* if $c_{u + j3^{k-1}}$ does not depend on $j$, and *$j$-flat* if $c_m$ depends only on $m \bmod 3^{k-j}$.

**Three bijections.** (B1) $m \mapsto 4m$ permutes $[3^k]$. (B2) $m \mapsto (4m-2)/3 \bmod 3^{k-1}$ maps $\{m \equiv 2 \ (9)\}$ bijectively onto $[3^{k-1}]$: with $m = 9s + 2$ the image is $3(4s) + 2$ and $s \mapsto 4s$ permutes $\mathbb{Z}/3^{k-2}$. (B3) $m \mapsto (2m-1)/3 \bmod 3^{k-1}$ maps $\{m \equiv 8 \ (9)\}$ bijectively onto $[3^{k-1}]$: with $m = 9s + 8$ the image is $3(2s+1) + 2$.

### 4.1 Lemma A (the averaged identity) — proved

For every $c \ge 0$,
$$|F_\lambda c| = \lambda^{-2}|c| + (\lambda^{\alpha-2} + \lambda^{\alpha-1}) \sum_{u \in [3^{k-1}]} \bar c_u .$$
Consequently, if $c > 0$ is feasible then, with $\mathrm{avg}_u = \tfrac13\sum_j c_{u+j3^{k-1}}$,
$$\frac{\sum_u \bar c_u}{\sum_u \mathrm{avg}_u} \ \ge\ R(\lambda) := \frac{3(1-\lambda^{-2})}{\lambda^{\alpha-2}+\lambda^{\alpha-1}} = \frac{3(\lambda-1)}{\lambda^{\alpha}},$$
with equality iff every row is tight. $R$ is increasing on $[1, 2]$ and $R(2) = 1$.

*Proof.* Sum the definition of $F_\lambda$ over $m$ and use (B1)–(B3): each $c_{4m}$ occurs once, each $\bar c_u$ once with each of the two weights. For feasible $c$, $|c| \le |F_\lambda c|$ and $|c| = 3\sum_u \mathrm{avg}_u$. $R'(\lambda) = 3\lambda^{-\alpha-1}(\alpha - (\alpha-1)\lambda) > 0$ for $\lambda < \alpha/(\alpha-1) = 2.7095$. $\square$

This is the criterion (4.6) of Applegate–Lagarias (1995) — $\lambda_k \to 2$ iff $\bar c_{k-1,k}/\bar c_{k,k} \to 1$ — with the constant written out; Krasikov–Lagarias print the summed inequality. Near $\gamma = 1$, $1 - R(2^\gamma) = 2\ln 2\,(1 - \alpha/2)(1-\gamma) + \dots = 0.2877\,(1 - \gamma) + \dots$. Checked on every solved vector to $10^{-8}$, the size of the solver's offset from the critical $\lambda$ (Exp 2). **If the supremum $\lambda_k$ is attained by a vector tight in every row (observed to $10^{-8}$ at every level solved; not proved, and attainment is open in Krasikov–Lagarias), then $1 - \gamma_k$ is an explicit function of one number: that vector's mean relative gap between the minimum and the mean over the top digit.** Without that assumption the lemma is an inequality, valid for every feasible vector.

### 4.2 Theorem S ($\gamma_k < 1$) — proved

**Theorem S.** For every $k \ge 2$ there is $\varepsilon_k > 0$ such that $L_k^{NT}(\lambda)$ is infeasible for every $\lambda \in (2 - \varepsilon_k, 2]$. In particular $\gamma_k < 1$.

*Proof.* Write $F = F_2$. By Lemma A at $\lambda = 2$, $|Fc| = \tfrac14|c| + \tfrac94\sum_u \bar c_u \le \tfrac14|c| + \tfrac34|c| = |c|$, with equality iff $c$ is top-flat.

*Claim 1: if $c \ge 0$ and $|F^k c| = |c|$ then $c = 0$.* Suppose $c \ne 0$ and $|F^k c| = |c|$. The chain $|c| \ge |Fc| \ge \dots \ge |F^k c|$ has equal ends, so $F^i c$ is top-flat for $i = 0, \dots, k-1$.

(a) *If $1 \le j \le k-2$, and $c$ and $Fc$ are both $j$-flat, then $c$ is $(j+1)$-flat.* Take $m \equiv 2 \pmod 9$ and $m' = m + i3^{k-j}$; then $m' \equiv m \pmod 9$ because $k - j \ge 2$. As $c$ is top-flat ($j$-flat with $j \ge 1$ implies top-flat), $\bar c_u = \hat c_u$, the common value on the lifts of $u$. Now $(Fc)_{m'} = \tfrac14 c_{4m'} + \tfrac34 \hat c_{u'}$ with $u' = (4m'-2)/3 = u + 4i3^{k-j-1}$, and $c_{4m'} = c_{4m}$ by $j$-flatness. Since $(Fc)_{m'} = (Fc)_m$, $\hat c_{u + 4i3^{k-j-1}} = \hat c_u$; and $u + 4i3^{k-j-1} \equiv u + i3^{k-j-1} \pmod{3^{k-j}}$, on which $\hat c$ depends. By (B2) every $u \in [3^{k-1}]$ arises. So $\hat c$ depends only on $u \bmod 3^{k-j-1}$.

(b) *If $c, Fc, \dots, F^j c$ are top-flat and $j \le k-2$, then $c$ is $(j+1)$-flat.* Induction on $j$; $j = 0$ is the hypothesis. For the step, the statement at $j-1$ applied to $c$ and to $Fc$ makes both $j$-flat, and (a) applies.

(c) With $j = k-2$: $c$ depends only on $m \bmod 3$, so $c = t\mathbf{1}$ with $t > 0$, and $F^{k-1}\mathbf{1}$ must be top-flat.

(d) *$F^{i}\mathbf{1}$ is not top-flat at level $i + 1$.* Define $V_0 = 1$ on $[3]$ and $V_{i+1}(m) = \tfrac14 V_i(4m) + \tfrac34 V_i(\tfrac{4m-2}{3})[m \equiv 2\ (9)] + \tfrac32 V_i(\tfrac{2m-1}{3})[m \equiv 8\ (9)]$ for $m \in [3^{i+2}]$, arguments reduced mod $3^{i+1}$. By induction $F^i\mathbf{1}$ at level $k$ equals $V_i(m \bmod 3^{i+1})$ for $i \le k-1$ (each $F^{i}\mathbf 1$ with $i \le k-2$ is top-flat, so no minimum is active). The induction starts at $i = 1$ (at $i = 0$ the statement is vacuous, $-1$ being the only element of $[3]$): $V_1 = (1, \tfrac14, \tfrac74)$ on $(2, 5, 8)$ is not constant on the lifts of $-1 \bmod 3$. If $V_i$ is not constant on the lifts $-1 + j3^i$ of $-1 \bmod 3^i$, then for the lifts $-1 + j3^{i+1}$, all $\equiv 8 \pmod 9$,
$$V_{i+1}(-1 + j3^{i+1}) = \tfrac14 V_i(-4) + \tfrac32 V_i(-1 + 2j3^i),$$
and $2j \bmod 3$ runs over all three digits, so $V_{i+1}$ is not constant on them. Hence $F^{k-1}\mathbf 1 = V_{k-1}$ is not top-flat, contradicting (c).

*Conclusion.* On the simplex $\{c \ge 0, |c| = 1\}$ the continuous function $(\lambda, c) \mapsto |F_\lambda^k c|$ is $< 1$ at $\lambda = 2$ by Claim 1 and the bound $|Fc| \le |c|$, hence by compactness $< 1$ for $\lambda \in (2 - \varepsilon_k, 2]$. A feasible $c > 0$ at such a $\lambda$ would give $c \le F_\lambda^k c$ by monotonicity, so $|c| \le |F_\lambda^k c| < |c|$. No monotonicity in $\lambda$ is needed for $\gamma_k < 1$: the feasible set misses $(2 - \varepsilon_k, 2]$. $\square$

The proof gives no explicit $\varepsilon_k$. Numerically (Exp 3) the sum $|F_2^j\mathbf 1|$ first drops at $j = k$ exactly, and the growth rate of $F_2^n\mathbf 1$ is $0.734, 0.823, 0.861, 0.880, 0.895, 0.910, 0.919$ for $k = 3, \dots, 9$.

*Meaning.* Exponent 1 is out of reach at every finite level, so a positive-density theorem cannot come from a single feasible vector of this program. Whether this was written down before was not searched beyond the two papers read; it is elementary.

### 4.3 Theorem M (the averaged program is the Syracuse distribution) — proved, given Tao's Lemma 1.12

Tao (*Almost all orbits of the Collatz map attain almost bounded values*, arXiv:1909.03562; **read at source**) defines $\mathrm{Syrac}(\mathbb{Z}/3^n\mathbb{Z}) \equiv \sum_{m=1}^n 3^{n-m}2^{-a_{[m,n]}} \bmod 3^n$ for independent $a_i$ with $\mathbb{P}(a_i = a) = 2^{-a}$. Write $p_n(x)$ for its probability mass function. From the definition, $\mathrm{Syrac}(\mathbb{Z}/3^{n+1}) \equiv 2^{-a}(3\,\mathrm{Syrac}(\mathbb{Z}/3^{n}) + 1)$ with a fresh $a$, which is his Lemma 1.12:
$$p_{n+1}(x) = \sum_{a \ge 1,\ 2^a x \equiv 1\ (3)} 2^{-a}\, p_n\!\Big(\frac{2^a x - 1}{3}\Big), \qquad p_n(y) = \sum_{j} p_{n+1}(y + j3^n).$$
The second identity is the marginal: reduced mod $3^n$, the $m = 1$ term of $\mathrm{Syrac}(\mathbb{Z}/3^{n+1})$ vanishes and the remaining terms are a copy of $\mathrm{Syrac}(\mathbb{Z}/3^{n})$ in the variables $a_2, \dots, a_{n+1}$.

**Theorem M.** For $k \ge 2$ the vector $c_m = p_k(m)$, $m \in [3^k]$, is positive and satisfies every row of $L_k^{NT}(2)$ **with equality once $\bar c_u$ is replaced by $\mathrm{avg}_u$**.

*Proof.* Let $x \equiv 2 \pmod 3$; the admissible $a$ are the odd ones. Splitting off $a = 1$ and substituting $a = a' + 2$ in the rest,
$$p_k(x) = \tfrac12\, p_{k-1}\!\Big(\frac{2x-1}{3}\Big) + \tfrac14\, p_k(4x).$$
Let $y = (2x-1)/3$. If $x \equiv 8 \pmod 9$ then $y \equiv 2 \pmod 3$ and $p_{k-1}(y) = 3\,\mathrm{avg}_y$, giving the weight $\tfrac32 = 2^{\alpha-1}$. If $x \equiv 2 \pmod 9$ then $y \equiv 1 \pmod 3$; for such $y$ the admissible $a$ are even and the same substitution gives $p_{k-1}(2y) = 2p_{k-1}(y)$, so $p_{k-1}(y) = \tfrac32\mathrm{avg}_{2y}$ with $2y = (4x-2)/3$, giving the weight $\tfrac34 = 2^{\alpha-2}$. If $x \equiv 5 \pmod 9$ then $3 \mid y$ and $p_{k-1}(y) = 0$. Positivity: by induction on $n$, $p_n(x) > 0$ for every unit $x$ mod $3^n$. At $n = 1$, $p_1(2) = \tfrac23$ and $p_1(1) = \tfrac13$ (this also gives $p_1(2y) = 2p_1(y)$ at the first level where it is used). For the step, 2 has order 6 modulo 9, so some $a \le 6$ has $2^a x \equiv 4$ or $7 \pmod 9$; then $(2^a x - 1)/3$ is a unit and $p_{n+1}(x) \ge 2^{-a}p_n\big((2^a x-1)/3\big) > 0$. $\square$

**Corollary.** $Z_D(a; 2) = \tfrac{3^{D+1}}{2}\,p_{D+1}(a)$ for the critical tree sum $Z_D$ of Section 6.1. Both sides satisfy the same implicit recursion in $D$ (multiply the two-term identity by $3^{k}/2$ and use the three cases above), whose solution is unique because the coefficient $\tfrac14$ of the $4m$ term is a contraction around the cycle of $m \mapsto 4m$; and $Z_0 = 1 = \tfrac32 p_1(2)$.

Checked: the recursion reproduces Tao's worked example $p_2 = (0, 8, 16, 0, 11, 4, 0, 2, 22)/63$ in exact rationals; the rows hold to $2\times10^{-15}$ for $k \le 11$ (Exp 4). **Computed twice**: the same numbers come from the lab's independent tree recursion, by the Corollary (agreement to $10^{-13}$).

So the Krasikov–Lagarias program at $\lambda = 2$ is the stationarity equation of the Syracuse measure with one change: where the measure averages over the unknown top 3-adic digit, the program takes the worst digit. At $\lambda = 2$ that replacement is the only difference.

## 5. The deficit law

### 5.1 What the numbers are

By Lemma A the deficit is governed, assuming a tight extremal vector, by the top-digit gap of that vector. The natural comparison is the top-digit oscillation of the solution of the averaged problem, the Syracuse density $f_n = 3^n p_n$ (equivalently $Z_D$, $n = D+1$):
$$\mathrm{Osc}(D) = \mathbb{E}_a\,\big|Z_D(a) - \mathbb{E}[Z_D \mid a \bmod 3^{D}]\big| .$$
Up to normalisation this is Tao's $\mathrm{Osc}_{n-1,n}$. His Proposition 1.14 (fine-scale mixing) proves $\mathrm{Osc}_{m,n} \ll_A m^{-A}$ for every $A$, as an $\ell^1$ sum over residues; Proposition 1.17 is the equivalent Fourier statement. His Remark 1.15 expects the truth to be $\exp(-cm)$. (**Read at source.**)

| $k$ | $1 - \gamma_k$ | ratio | $1 - R(\lambda_k)$ | ratio | $\mathrm{Osc}(k-2)/\mathrm{Osc}(k-3)$ |
|---|---|---|---|---|---|
| 11 | 0.158243 | 0.9284 | 0.057344 | 0.9127 | 0.9176 |
| 12 | 0.146864 | 0.9281 | 0.052378 | 0.9134 | 0.9203 |
| 13 | 0.136994 | 0.9328 | 0.048183 | 0.9199 | 0.9226 |
| 14 | 0.127548 | 0.9310 | 0.044265 | 0.9187 | 0.9244 |
| 15 | 0.118752 | 0.9310 | 0.040699 | 0.9195 | 0.9263 |
| 16 | 0.110733 | 0.9325 | 0.037519 | 0.9218 | 0.9279 |
| 17 | 0.103388 | 0.9337 | 0.034663 | 0.9239 | 0.9293 |
| 18 | 0.096711 | 0.9354 | 0.032114 | 0.9265 | 0.9307 |
| 19 | 0.090562 | 0.9364 | 0.029806 | 0.9281 | — |
| 20 | 0.084894 | 0.9374 | 0.027711 | 0.9297 | — |

$R(\lambda) = 3(\lambda-1)/\lambda^{\alpha}$ is the ratio of Lemma A. Level 20 uses the iteration value $0.915106$ (not certified as an optimum; with the certified $0.915100$ the two ratios are $0.9375$ and $0.9298$). The oscillation column stops at depth 16, the largest computed ($3^{17}$ residues). A geometric fit on $k = 9, \dots, 19$ gives $0.3442 \cdot 0.93177^k$, the Stage 20 law; adding level 20 moves it to $0.3420 \cdot 0.93226^k$. The ratios it averages rise from $0.928$ to $0.937$.

Three observations (**computed once**, Exp 5 and Exp 7):

1. The level-to-level ratio of $1 - R(\lambda_k)$ (the gap of the extremal vector, if it is tight in every row) and the ratio of $\mathrm{Osc}(D)$ at $D = k - 2$ agree to within $0.007$ at every level where both are available, and both rise slowly.
2. The root-mean-square oscillation does **not** decay: it is $0.529$–$0.532$ at every depth from 6 to 16.
3. The $\theta$-th moment of the oscillation decays by a factor that depends on $\theta$, close to $M(\theta) = 3^{\theta-1}/(2^\theta-1)$ for $\theta \ge 1.8$.

### 5.2 Where $M(\theta)$ comes from

The backward tree of a 3-adic integer $a \equiv 2 \pmod 3$ consists of chains $v, 4v, 16v, \dots$; from a chain, one side branch leaves at every node $\equiv 2 \pmod 9$ (to $(4v-2)/3$, size ratio $4/3$) and at every node $\equiv 8 \pmod 9$ (to $(2v-1)/3$, size ratio $2/3$). Give a node the weight $2^{-\mathrm{cost}}$, cost being $\log_2$ of the accumulated size ratio. For a Haar-random $a$ each side branch of Syracuse valuation $j$ exists with probability $\tfrac13$ and has weight $3 \cdot 2^{-j}$, so the expected sum of $\theta$-th powers of the weights of the children of one node is
$$M(\theta) = \sum_{j \ge 1} \tfrac13\,(3 \cdot 2^{-j})^{\theta} = \frac{3^{\theta-1}}{2^{\theta}-1},$$
and $\mathbb{E}\sum_{v \text{ at depth } D} w_v^{\theta} = M(\theta)^D$ exactly, for the real tree. (**Proved.** Setting: $a$ is Haar-uniform on $\{a \in \mathbb{Z}_3 : a \equiv 2 \ (3)\}$, equivalently uniform on $[3^{D+1}]$. A node at depth $D$ is a label $(i_1, t_1, \dots, i_D, t_D)$, $t_d \in \{R, A\}$, meaning: go $i_d$ steps up the chain, then take the side step of type $t_d$; it is counted when it exists, and its weight $3^D 2^{-\sum_d j_d}$, $j_d = 2i_d + 2$ for $R$ and $2i_d + 1$ for $A$, does not depend on $a$. Fix a label of depth $D - 1$ with node $v$. $v$ is an affine function of $a$ with slope $2^s/3^{D-1}$, so its class modulo 9 is determined by $a \bmod 3^{D+1}$ and is uniform over $\{2,5,8\}$ given $a \bmod 3^{D}$, which fixes the existence of $v$. The chain $v, 4v, 16v, \dots$ visits the classes cyclically, $2 \to 8 \to 5 \to 2$, with weights $4^{-i}$, and emits a child of relative weight $\tfrac34$ at each class-2 node and $\tfrac32$ at each class-8 node. Summing the three geometric series, the average over the class of $v$ of $\sum_{\text{children}} (w/w_v)^\theta$ is $\big[(\tfrac34)^\theta + (\tfrac32)^\theta\big](1 + 4^{-\theta} + 16^{-\theta})/\big(3(1 - 64^{-\theta})\big) = 3^{\theta-1}(1 + 2^\theta)/(4^\theta - 1) = M(\theta)$. Induct on $D$ and sum over labels (all terms are non-negative).) $M(1) = M(2) = 1$: the equation $2^\theta - 1 = 3^{\theta-1}$, that is $(\tfrac23)^\theta - (\tfrac13)^\theta = \tfrac13$, has exactly these two real roots, the left side being non-positive for $\theta \le 0$ and unimodal for $\theta > 0$. $M(1) = 1$ is the statement that the mean density is 1; $M(2) = 1$ says the expected sum of squared weights never decays, because of rare residues close to the negative cycles $-1$, $\{-5,-7,-10\}$, $\{-17, \dots\}$, along which weights grow ($\tfrac32$ per level next to $-1$; numerically $C_k^{\max}/C_k^{\min}$ also grows by about $1.5$ per level, $2783 \to 4231$ from level 19 to 20, which is consistent with this and not proved).

Between the roots $M < 1$, with minimum $0.9465$ at $\theta = \log_2\frac{\alpha}{\alpha-1} = 1.438$.

**Model.** If the classes mod 9 of the nodes at depth $D$ behaved like independent uniform digits given the weights (a branching random walk), the oscillation would be a sum of independent centred terms $w_v\xi_v$, and its $\theta$-th moment would scale like $\mathbb{E}\sum_v w_v^\theta = M(\theta)^D$ for $\theta \ge \theta_c$ (for $\theta > 2$ the model assumes the moment is carried by the largest weights, so that $\mathbb{E}(\sum_v w_v^2)^{\theta/2}$, which is at least $M(\theta)^D$, is comparable to $M(\theta)^D$; not justified here) and like $\rho^{\theta D}$ below the freezing point $\theta_c$, where
$$\theta_c (\ln M)'(\theta_c) = \ln M(\theta_c), \qquad \theta_c = 1.3551, \qquad \rho = M(\theta_c)^{1/\theta_c} = 0.9614 .$$
For the $L^1$ oscillation ($\theta = 1 < \theta_c$) the model predicts the rate $\rho = 0.9614$ per digit, approached from below with polynomial corrections. (**Heuristic.** Standard for branching random walks; not proved for the 3x+1 tree, where the digits are deterministic functions of $a$.)

**Fit to data** (depth 16, Exp 5): $\theta = 2$: $1.0010$ against $1.0000$; $\theta = 1.8$: $0.9694$ against $0.9702$; $\theta = 2.5$: $1.1200$ against $1.1158$; $\theta = 1.6$: $0.9470$ against $0.9516$; $\theta = 1$: $0.9307$ against $0.9614$. Every ratio is still moving toward its model value, fastest away from $\theta_c$.

### 5.3 Answer to "what produces a ratio near 0.93?"

- $1 - \gamma_k$ is, to first order and assuming a tight extremal vector (Lemma A), proportional to the mean gap, over the top 3-adic digit, of a vector that solves a worst-case version of the Syracuse stationarity equation.
- For the Syracuse density itself that gap decays at a rate set by how evenly the weight of the depth-$D$ tree is spread over its nodes: the rate function is $M(\theta) = 3^{\theta-1}/(2^\theta-1)$, the same function whose roots $1$ and $2$ govern the mean density and the maximum excursion.
- The observed $0.93$ is a pre-asymptotic value of a sequence that the model sends to $0.9614$. The Stage 20 law $0.344 \cdot 0.9318^k$ should therefore not be extrapolated: the model's deficit is larger at large $k$. Starting from level 20, $\gamma \ge 0.99$ is reached at $k \approx 53$ if the ratio stays at its present $0.937$ and at $k \approx 74$ if it were already $0.9614$; the Stage 20 figure $k \approx 51$ is the optimistic end of that range. Either way the level is far beyond reach: every level triples the memory.
- **Not established:** that the extremal vector of the program has the same rate as the Syracuse density (observation 1 is numerical, 8 levels); that the 3x+1 tree obeys the model at all (Tao proves only $m^{-A}$); the value of the limit.

### 5.4 Is $\gamma_k \to 1$ a stated conjecture?

Yes (**read at source** unless marked). Applegate–Lagarias (1995, part II, §4, preprint version) attribute to Krasikov the conjecture that the level-$k$ inequalities give $x^{1-\varepsilon}$ for every $\varepsilon$, call the numerical evidence strong, and reduce it — assuming their Conjecture 4.1 that the non-truncated program is the best use of the inequalities — to $\lambda_k \to 2$, equivalently to the ratio of Lemma A tending to 1. Krasikov–Lagarias (2003) say only that "one hopes" for $x^{1-\varepsilon}$ and repeat the ratio criterion; Lagarias's bibliography calls the hope "not yet realized". For the weaker tree-search exponent, part I calls $\gamma^*_k \to 1$ natural to conjecture. No paper studying the rate in $k$ was found. Wirsching's book and his 2003 paper were not read (paywall); through the bibliography and a 2026 preprint that summarises them, his reduction needs a pointwise lower bound, uniform in the 3-adic variable, on quantities whose 3-adic average he controls.

## 6. Attempt on $\gamma_k \to 1$

### 6.1 Proposition T (tree criterion) — proved

For a 3-adic integer $a \equiv 2 \pmod 3$ and $D \ge 0$ let
$$Z_D(a;\lambda) = \sum_{v} \lambda^{-\mathrm{cost}(v)},$$
the sum over chain roots $v$ at division depth $D$ of the formal backward tree of $a$ (the root $a$ is the chain root at depth 0), where a path with $n_4$ multiplications by 4, $n_R$ steps $v \mapsto (4v-2)/3$ and $n_A$ steps $v \mapsto (2v-1)/3$ has cost $2n_4 + (2-\alpha)n_R + (1-\alpha)n_A$. $Z_D$ depends only on $a \bmod 3^{D+1}$ and satisfies $Z_0 = 1$,
$$Z_D(a) = \lambda^{-2}Z_D(4a) + \lambda^{\alpha-2}Z_{D-1}(\tfrac{4a-2}{3})[a \equiv 2\ (9)] + \lambda^{\alpha-1}Z_{D-1}(\tfrac{2a-1}{3})[a \equiv 8\ (9)].$$

**Proposition T.** If $1 < \lambda \le 2$, $1 \le D \le k-1$ and $Z_D(a;\lambda) \ge 1$ for every $a \in [3^{D+1}]$, then $L_k^{NT}(\lambda)$ is feasible. Hence $\gamma_k \ge \gamma_{\mathrm{tree}}(D) := \log_2\sup\{\lambda \in (1, 2] : \min_a Z_D(a;\lambda) \ge 1\}$ for all $k \ge D+1$.

*Proof.* For $c \ge 0$ on $[3^k]$ let $G(c)$ be the unique $h$ with $h_m = \lambda^{-2}h_{4m} + s_m(c)$, namely $h_m = \sum_{i \ge 0}\lambda^{-2i}s_{4^i m}(c)$. $G$ is monotone, homogeneous and superadditive, because $s$ is. If $h$ depends only on $m \bmod 3^i$ with $i \le k-1$, then $\bar h_u = h_u$ and $G(h)$ depends only on $m \bmod 3^{i+1}$ and is given by the recursion above. By induction $G^D\mathbf 1 = Z_D(\cdot \bmod 3^{D+1})$ for $D \le k-1$: no minimum is active in the first $k-1$ levels. So the hypothesis says $G^D\mathbf 1 \ge \mathbf 1$. Put $w = \sum_{i=0}^{D-1}G^i\mathbf 1 \ge \mathbf 1$. By superadditivity $G(w) \ge \sum_{i=1}^{D}G^i\mathbf 1 = w - \mathbf 1 + G^D\mathbf 1 \ge w$. Let $c = G(w) \ge w > 0$. Then $c_m = \lambda^{-2}c_{4m} + s_m(w) \le \lambda^{-2}c_{4m} + s_m(c) = (F_\lambda c)_m$ by monotonicity of $s$. $\square$

Checked (Exp 6): $G^D\mathbf 1 = Z_D$ to rounding, and the vector $c$ of the proof has $\min_m (F c)_m / c_m = 1.000000000000$ at $D = 3, 5, 7$.

This is the weighted form of the tree-search method of Applegate–Lagarias (1995, part I). It is much weaker than the program at the same level:

| $D$ | 2 | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|
| $\gamma_{\mathrm{tree}}(D)$ | 0.5063 | 0.5899 | 0.6385 | 0.6725 | 0.6988 | 0.7187 |
| $\gamma_{D+1}$ | 0.6113 | 0.7336 | 0.7826 | 0.8168 | 0.8418 | 0.8630 |

### 6.2 Proposition U (what would suffice) — proved as an implication; its hypothesis is derived in the ledger, Section 35 (given Tao's Proposition 1.14)

Let $Z_D^{\beta}(a) = \sum_v 2^{-\mathrm{cost}(v)}$ over chain roots at depth $D$ with $\mathrm{cost}(v) \ge \beta D$.

**Hypothesis (U).** There are $\beta > 0$ and $\eta(D) \to 0$ with $\min_{a \in [3^{D+1}]} Z_D^{\beta}(a) \ge 2^{-\eta(D) D}$ for all large $D$.

By the Corollary of Theorem M, (U) is a **pointwise lower bound on the Syracuse distribution**. A node's cost is $j_1 + \dots + j_D - \alpha D$ and the $j_d$ are the valuations $a_n, \dots, a_2$ ($n = D + 1$); $a_1$ enters $\mathrm{Syrac}(\mathbb{Z}/3^n)$ only through its parity. The node with valuations $(j_1, \dots, j_D)$ corresponds to the valuation sequence $(a_n, \dots, a_2) = (j_1, \dots, j_D)$, so the identity of the Corollary holds path by path, and hence restricted to cost $\ge \beta D$. So (U) is equivalent to: for every $a \equiv 2 \pmod 3$ modulo $3^n$,
$$\mathbb{P}\big(\mathrm{Syrac}(\mathbb{Z}/3^n\mathbb{Z}) = a \ \text{and}\ a_2 + \dots + a_n \ge (\alpha + \beta)(n-1)\big) \ \ge\ 3^{-n}2^{-o(n)} .$$

**Proposition U.** (U) implies $1 - \gamma_k \le \eta(k-1)/\beta$ for all large $k$; in particular $\gamma_k \to 1$. A polynomial bound $\min_a Z^\beta_D(a) \ge D^{-C}$ gives $1 - \gamma_k = O(\log k / k)$.

*Proof.* Take $D = k - 1$ large enough that $\eta(D) < \beta$, and $\gamma = 1 - \eta(D)/\beta \in (0, 1)$, so that $\lambda = 2^\gamma \in (1, 2)$. Then $Z_D(a;\lambda) = \sum_v 2^{-\gamma\,\mathrm{cost}(v)} \ge \sum_{\mathrm{cost}(v) \ge \beta D} 2^{-\mathrm{cost}(v)}\,2^{(1-\gamma)\mathrm{cost}(v)} \ge 2^{(1-\gamma)\beta D} Z_D^\beta(a) \ge 2^{((1-\gamma)\beta - \eta(D))D}$, which is $\ge 1$. Apply Proposition T. ($\eta > 0$ is forced by Theorem S.) $\square$

The rate $O(\log k/k)$ is far slower than the observed one because Proposition T discards the freedom to choose $c$; the tree bound's own deficit, $D(1 - \gamma_{\mathrm{tree}}(D)) = 0.99, 1.64, 2.17, 2.62, 3.01$ at $D = 2, 4, 6, 8, 10$, grows about like $\log D$ at these depths, which is consistent with a polynomial lower bound and proves nothing.

**Evidence for (U)** (**computed once**; the untruncated minimum only): $\min_a Z_D(a;2) = 0.0771, 0.0667, 0.0545, 0.0501, 0.0441, 0.0418$ at $D = 6, 8, 10, 12, 14, 16$, while the maximum is $1.5^D$. The minimum falls by 5% from depth 14 to 16. This matches what Applegate–Lagarias found for unweighted trees: the real minimum is far tighter than a branching model predicts.

**Update, 2026-12-11 (ledger, Section 35).** Hypothesis (U) holds with $\beta = \tfrac13$ and a constant in place of $2^{-\eta(D)D}$: $\min_a Z_D^{1/3}(a) \ge c > 0$ for all large $D$ (Theorem 35.6). The proof is the selected-block argument of a 2026 preprint of N. El Jaouhari for the uniform atom bound, whose selected words have total valuation close to twice their length and so cost about $(2 - \alpha)D$. Hence $\gamma_k \ge 1 - C/k$ (Theorem 35.7), with an astronomically large $C$: the limit is settled, the rate is not. The path-by-path identity above is exact in the form $\mathrm{cost} = j_1 + \dots + j_D + [a_1 \text{ even}] - \alpha D$ (Lemma 35.5); the extra term only helps.

### 6.3 What blocks a proof

1. **Mean against minimum.** Every known fine-scale result of the right order (exponent 1) is an average over residues; the bounds that are uniform over residues, Krasikov–Lagarias and Applegate–Lagarias, have exponent below 1. The averaged results are: Wirsching's theorem that the 3-adic average of the predecessor counting functions has the right order; Tao's Proposition 1.14, an $\ell^1$ bound. Lemma A shows the average of the constraint is exactly neutral at $\lambda = 2$; Theorem M shows the averaged problem is solved. The program, and Hypothesis (U), need the inequality at **every** residue class modulo $3^k$.
2. **$\ell^1$ smallness does not localise.** The root-mean-square oscillation of the Syracuse density is constant in the depth while its mean decays: the oscillation concentrates on a set of residues of shrinking measure on which it stays of order 1 or larger. The minimum in the program is free to sit on that set. Tao's bound $m^{-A}$ against $3^m$ residue classes leaves room for $3^m m^{-A}$ exceptional classes, so no Markov-type argument converts it into a statement about all of them. An exponential $\ell^1$ rate would not close this by a union bound unless it beat $3^{-m}$; the computed rates ($0.93$–$0.96$) are far from that.
3. **Second moments show no decay.** $\mathbb{E}\sum_v w_v^2 = M(2)^D = 1$ (proved, for the tree weights), and the root-mean-square oscillation is constant to depth 16 (computed). No argument through the $\ell^2$ norm of the oscillation can see decay at the depths computed; this is the same wall as the Parseval remark of Stage 23, reached from the other side. The cause is concrete: the neighbourhoods of the negative cycles.
4. **The right statement is one-sided.** Near $-1$ the density is unbounded, so two-sided uniform flatness is false; only a lower bound can hold. Fourier decay alone is two-sided; a lower bound would need it combined with positivity of the part of the density carried by the spikes, and no such decomposition was found.
5. **Compared with Stages 23–24.** There the obstruction was a single orbit beyond its first $\log_2 n$ parities. Here the statement is averaged over paths (the Syracuse variable) but must hold uniformly over the 3-adic starting point: an $L^1$–$L^\infty$ gap on $\mathbb{Z}_3$ in place of a single-point gap on $\mathbb{Z}$. It is a different obstruction, and not obviously an easier one: (U) implies, through Proposition U and Theorem 2.2, $\pi_a(x) \ge x^{1-\varepsilon}$ for every $a \not\equiv 0 \pmod 3$; the converse is not known.
6. **What a proof would have to supply.** One of: (i) a pointwise lower bound of the form in Hypothesis (U), that is, restricted to cost $\ge \beta D$ (a plain bound $p_n(a) \ge 3^{-n}2^{-o(n)}$ is not known to suffice, because mass of negative cost shrinks under the tilt $\lambda < 2$); this is the uniformity missing in Wirsching's reduction; (ii) an explicit family of vectors $c^{(k)}$ whose top-digit gap, measured as in Lemma A, tends to 0 **and** which satisfy every row — the Syracuse density has the first property on average and fails the second on the exceptional set; (iii) a proof that the minimum over lifts is attained, in the stationary flow of the extremal vector, mostly at residues where the Syracuse density is flat. None was found.

Whether the 2026 positive-density preprints of Section 3 contain (i) in some form was not examined. Positive density for each $a$ does not by itself give $\lambda_k \to 2$: that needs uniformity over residue classes, and the optimality of the program among uses of the inequalities is itself only conjectured (Applegate–Lagarias, Conjecture 4.1).

## 7. Corrections to earlier stages

- **Stage 20, novelty paragraph:** the level-18 claim is located (Mazur, July 2026). Level 18 here confirms it independently and gives the optimum $0.903288$ against his certified $0.901$.
- **Stage 20, "float + margin":** levels 15–19 are now exact.
- **Stage 20, reach of the method:** the extrapolation "$\gamma \ge 0.99$ at $k \approx 51$" used a geometric fit whose ratio is still rising; see 5.3.
- **Stage 20, last line of §4:** "the open Applegate–Lagarias conjecture" should read "Krasikov's conjecture, as stated by Applegate–Lagarias".
- **Section 13 of the ledger** cites Liu, arXiv:2512.13760, as a difference-inequality paper. It proves $x^{0.3227}$ by another method.

## 8. Grades

| Claim | Grade |
|---|---|
| Exact feasibility at levels 11–14 | computed twice |
| Exact feasibility at levels 15–19 | computed once (checker validated at 11–14 and by two negative controls) |
| Exact feasibility at level 20 | computed once (one exact checker; two solver runs, two different single-precision vectors, both with zero violations; checker also validated on single-precision vectors at levels 13 and 15) |
| Weight lower bounds | computed twice (rational intervals, 70-digit decimals) |
| Theorem 2.2 covers all $k \ge 2$; program matches | read at source by a reading agent; their proof not re-derived here |
| $\phi \to \pi_a$ step | proved |
| Lemma A (as an inequality for feasible vectors, identity for tight ones), Theorem S, Theorem M and its Corollary, Propositions T and U | proved (one independent reviewer, two passes; see the note below the table) |
| Existence of a tight extremal vector at $\lambda_k$ | observed to $10^{-8}$; not proved |
| $\mathbb{E}\sum w^\theta = M(\theta)^D$ for the tree weights | proved (same review) |
| Oscillation ratios, moment ratios, $\min Z_D$, $\gamma_{\mathrm{tree}}$ | computed once |
| Rate $0.9614$; extremal vector shares the rate of the Syracuse density | heuristic, not proved |
| Mazur $x^{0.90}$; positive-density preprints | read at source by a search agent (claims only); unrefereed; not verified |
| Krasikov's conjecture in Applegate–Lagarias II; Tao Props 1.14, 1.17 | read at source by a reading agent (preprint versions) |
| Wirsching's book and 2003 paper; Applegate–Lagarias Exp. Math. 1995; published Math. Comp. versions | not read |
| Hypothesis (U); $\gamma_k \to 1$ | open |

**Review.** One independent reviewer (a separate model instance, told to look for errors and given no conclusions) read every proof twice. First pass: Lemma A, the three bijections, Theorem S, Propositions T and U correct; the $\phi \to \pi_a$ step, Theorem M and the moment identity correct with gaps (the range of $x$ and the use of (L0); the marginal identity, a circular positivity argument, the unproved identity $Z_D = \tfrac{3^{D+1}}{2}p_{D+1}$; the missing uniform-class step). It also found overstatement: Lemma A is an identity only for a tight extremal vector, whose existence is not proved; the Syracuse form of Hypothesis (U) named the wrong variables; six sentences of 6.3 claimed more than was shown. Second pass, on the rewritten text: all gaps closed; one new error (a remark on $\theta > 2$ that compared the wrong quantities) and three sentences still unconditional, all since corrected as the reviewer specified. Those last corrections were not read a third time. The reviewer re-computed independently: Tao's example modulo 9, the rows of Theorem M for $k \le 5$, the first drop of $|F_2^j\mathbf 1|$ at $j = k$ for $k \le 6$, and $\mathbb{E}\sum w^\theta = M(\theta)^D$ by exact enumeration at $D \le 3$. The reviewer did not check the Krasikov–Lagarias proof, the literature reports, or the C code.

## 9. Reproduce

```bash
python3 topology-lab/kl_asymptotics_lab.py
```

```bash
KL_KMAX=20 KL_DEPTH=16 python3 topology-lab/kl_asymptotics_lab.py
```

The first needs `numpy` and a C compiler and takes under a minute (levels 11–14, all seven experiments; 23 s with `KL_DEPTH=16`). The second re-solves and re-certifies levels 15–20 and extends Exp 5 to depth 16. It was run once from start to finish after the last change to the lab: every assertion passed in 1069 s (level 19: 698 s; level 20: 205 s on four threads), peak memory 4.7 GB. Check free memory before running it. `KL_KMAX=19` stops before level 20 (peak 3.1 GB).

In that run levels 15–19 reproduced the recorded vectors bit for bit. Level 20 produced a different vector, as a multi-threaded solver will ($\lambda = 1.8857004409863833$ against the recorded $1.8857004416567442$), with the same exponent to nine places and again zero violations.
