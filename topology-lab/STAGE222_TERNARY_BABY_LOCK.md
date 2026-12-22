# Stage 222: The Ternary Baby Lock

**Neither the Collatz conjecture nor Erdős's ternary conjecture is proved here.**
This stage moves the search for a new concept to the smallest problem that carries the same lock, and measures how far existing mathematics reaches there.
Lab: [`stage222_ternary_baby_lock_lab.py`](stage222_ternary_baby_lock_lab.py) (`exit 0`, `total_errors=0`, about 10 s, needs numpy). No Lean this stage: nothing below is a new theorem that survived to the formalisation step.

**Erdős's conjecture (1979).** For $n > 8$ the ternary expansion of $2^n$ contains the digit 2. The known exceptions are $2^0 = 1$, $2^2 = 11_3$, $2^8 = 100111_3$. Verified for $n \le 2 \cdot 3^{45} \approx 5.9 \times 10^{21}$ (Saye 2022).

Notation: $C$ is the set of non-negative integers with ternary digits in $\{0,1\}$, $\Sigma \subset \mathbb{Z}_3$ its 3-adic closure, $\alpha = \log 2/\log 3 = 0.6309$.

---

## 0. Audit of Stage 221

Stage 221 claimed three "illegal moves" that break walls `W2`–`W5`. None of them can forbid a cycle.

1. **The carry laws hold on negative integers.** The carry of $x + 2x + 1$ satisfies $\kappa_0 = 1$, $\kappa_{j+1} = \mathrm{maj}(b_j, b_{j-1}, \kappa_j)$. A step $1 \to 0$ forces $b_j = b_{j-1} = 0$, so the next carry is 0; a step $0 \to 1$ forces $b_j = b_{j-1} = 1$, so the next carry is 1. Hence "carry $\le 1$, no `101`, no `010`" for every 2-adic integer. Experiment E0: zero failures on 50,001 negative odd integers, 5,000 negative 64-bit ones, and the odd members of the cycles $-1$, $-5$, $-17$. A law that holds on the $-17$ cycle does not exclude cycles.
2. **The `3x-1` "100% anchor failure" is a convention.** $3x - 1 = -(3(-x) + 1)$, so `3x-1` on positive integers is `3x+1` on negative ones, where the law holds as stated.
3. **The Janus equation is an identity.** In `stage221_janus_holonomy_lab.py` each `defect` is computed from the orbit point `cur`, so `mult * r0 - ra == w_janus` is a telescoped sum and a "splice hit" means $x_a = x_0$. The Stage 221 table shows the equation exact on all 13 sibling cycles, so it fails the sibling test on its own evidence. The "Janus Splice Fixed-Point Conjecture" is the statement "no cycle" rewritten.

`OPEN_BARRIER.md` Section 21 (12 December 2026) had already recorded that no sign mechanism should be expected and that a proof must contain an effective randomness statement plus a finite check. Stage 221 searched for the mechanism that section ruled out.

---

## 1. Why this problem: the dictionary

Only even $n$ can work ($2^n \equiv 2 \bmod 3$ for odd $n$), so write $n = 2k$ and study $4^k$. Put $h(k) = (4^k - 1)/3 = 1 + 4 + \dots + 4^{k-1}$. Removing the last digit 1 of $4^k$ gives $h(k)$, so $4^k \in C \iff h(k) \in C$.

| | Collatz | Erdős ternary |
| --- | --- | --- |
| Space | $\mathbb{Z}_2$ | $\mathbb{Z}_3$ |
| Coordinate change | parity-vector map $\Phi$ (an isometry, nowhere differentiable) | $h(k) = (4^k-1)/3$ (an analytic isometry, $h(k) = \sum_{j \ge 1} \binom{k}{j} 3^{j-1}$) |
| Triangular law | first $K$ parities $\leftrightarrow$ $n \bmod 2^K$ | digit $j$ of $4^k$ $= k_{j-1} + \varphi_j(k_0, \dots, k_{j-2}) \bmod 3$ |
| The set in question | integers = finite expansions | the same |
| Claim | the orbit reaches 1 | $h(k)$ leaves $\Sigma$ |
| Horizon | $K = \log_2 n$ steps (the bits of $n$) | $K = \log_3 k$ digits (the digits of $k$) |
| Trivial bound at the horizon | $2^{0.95K}$ residue classes survive | $\#\{k \le N\} \ll N^{\alpha}$ (Narkiewicz 1980) |
| What a proof needs | all steps past the horizon | all $1.26\,k$ digits of $4^k$ |
| Odds per extra step | $2^{-0.05}$ | $2/3$ |
| Finite part | Catalan cycles and one accident ($-17$) | Catalan members and one accident ($256$), Section 2.2 |
| Best proved randomness | Tao 2019: decay faster than any power of $n$ | Yu 2026: decay $3^{-\gamma K}$, a power saving |

The ternary problem has the same shape, an explicit analytic coordinate change, and about twelve times the slack per step. A concept that cannot find a non-random digit property here would not have survived on Collatz.

The triangular law, the permutation property of $E_K(k) = h(k) \bmod 3^K$, and the identity $4^k = \sum_j \binom{k}{j} 3^j$ (the ternary expansion of $4^k$ is row $k$ of Pascal's triangle with base-3 carries) are checked in E1.

---

## 2. Results

Each item says whether it is prior work, a derivation of this stage, or a measurement.

### 2.1 Prior work found

- **Han Yu, "Ternary expansions of $2^n$", arXiv:2611.35742 (26 November 2026).** $\#(T \cap I) \ll N^{\alpha - \delta}$ for every interval $I$ of $N$ integers, with $\delta = (2\alpha-1)(1-\alpha)/(5-2\alpha) = 0.0258536\ldots$ The first improvement on Narkiewicz. The proof uses the coordinates above ($E_K$, its inverse the discrete logarithm $l_K$, and $T_K = l_K(C_K)$) and an $L^2$ Fourier decay bound $|\widehat{T_K}(\xi)| \ll 3^{-\gamma K}$ for $3 \nmid \xi$, $\gamma = (2\alpha - 1)/4 = 0.0655$, adapted from Banaji–Yu. The paper remarks that finiteness fails for $3^n$ in place of $2^n$, and that there is "no sign of $\alpha - \delta$ approaching 0".
- **Eric Brussel, "A family of p-adic isometries, fixed points, and the number three", arXiv:math/0603387 (2006).** The map $h$ is the $q$-bracket $\iota_4$. For $p = 3$, $q \equiv 1 \bmod 3$, $q \not\equiv 1 \bmod 9$ it has exactly one nontrivial fixed point; for $q = 4$ it is $-1/2$. The paper does not mention ternary digits of powers of 2.
- **Lagarias 2009** (3-adic and real generalisations, exceptional sets), **Abram–Lagarias 2014** (intersections of multiplicative translates of 3-adic Cantor sets), **Saye 2022** (verification).
- **Dyson's remark** (via Lipton 2014): a statement can be true because digits behave randomly, and then any proof must rest on a non-random property of the digits.

### 2.2 The completed problem and the Catalan dictionary (derivation, checked in E2)

Take both signs and negative exponents, as Section 21 of `OPEN_BARRIER.md` did for Collatz ("one map on all of $\mathbb{Z}$").

**Checked.** For $s = \pm 1$ and $|n| \le 5000$, $s \cdot 2^n \in \Sigma$ exactly for
$$+2^0 = 1,\quad +2^2 = 11_3,\quad +2^8 = 100111_3,\quad -2^{-1} = \ldots 1111_3,\quad -2^{-3} = \ldots 0101_3 .$$
All five are powers of $x^* = -1/2$, with exponents $0, -2, -8, 1, 3$.

**Why four of them exist.** $1/(1 - 3^j) = \sum_i 3^{ij} \in \Sigma$, and it equals $-2^{-m}$ exactly when $3^j - 1 = 2^m$. $3^j + 1 \in C$ for $j \ge 1$, and it equals $2^m$ exactly when $3^j + 1 = 2^m$. By the theorem on $|2^m - 3^j| = 1$ (Levi ben Gerson) these have the solutions $3 - 2$, $9 - 8$ and $4 - 3$ only.

| Identity in 2 and 3 | Collatz cycle (`OPEN_BARRIER.md` §21) | Member of $\Sigma$ |
| --- | --- | --- |
| $2^1 - 3^0 = 1$ | cycle through 0 | $1 = 3^0$ |
| $2^2 - 3 = 1$ | cycle through 1 | $4 = 3 + 1$ |
| $3 - 2 = 1$ | cycle through $-1$ | $-1/2 = 1/(1-3)$ |
| $3^2 - 2^3 = 1$ | cycle through $-5$ | $-1/8 = 1/(1-9)$ |
| none (accident) | cycle through $-17$ ($139 \mid W$) | $256 = 3^5 + 3^2 + 3 + 1$ |

On both sides the structured solutions come from the same three identities, and each side has exactly one further solution. This is a parallel of shape. No map between the two problems is claimed.

### 2.3 The self-power point (prior work plus one observation, checked in E3)

$g(k) = 4^k = 3h(k) + 1$ contracts $\mathbb{Z}_3$ by the factor $1/3$, so it has one fixed point: $4^{x^*} = x^*$ at $x^* = -1/2 = \ldots 1111_3$ (the 3-adic branch of $4^{-1/2}$ is $-1/2$, not $+1/2$). Brussel's three fixed points of $h$ are $0$, $1$, $-1/2$, and all three lie in $\Sigma$.

**Observation.** The known solutions $k = 0, 1, 4$ are the two integer fixed points of $h$ and the two-digit truncation of the third. Equivalently $1, 4, 256$ is the power tower $1,\ 4^1,\ 4^4$, which converges 3-adically to $\ldots 1111$: iterate $i$ agrees with $-1/2$ to $i+1$ digits (E3, $i \le 12$). So three of the six digits of $256$ are forced and the other three ($1, 0, 0$) are luck.

**Limit of the observation.** Near $x^*$ the forced depth is $\log_3 k$. The random record depth is $1 + \log_{1.5} k$, which is larger (E6). The fixed point explains the small solutions and has no effect at large $k$. I found no source that links Brussel's fixed point to Erdős's problem, after a short search.

### 2.4 The valuation ceiling (derivation and measurement, E4)

$2^n \in C$ means a sum of distinct powers of 3 is divisible by $2^n$. If $m \in C$ has $L$ digits, then $m < \tfrac32 \cdot 3^{L-1}$, so $2^n \mid m$ with $2^n > 3^{L-1}$ forces $m = 2^n$. Define
$$V(L) = \max\{ v_2(m) : 0 < m < 3^L,\ m \in C \}.$$
**Erdős's conjecture says $V(L)$ stays below the trivial ceiling $\log_2 m \approx 1.585\,L$ once $L > 6$.** The random model says $V(L) = L + O(1)$, since $2^L$ numbers are tested. So the conjecture asks for any improvement on a trivial bound, where the expected truth is a different slope.

Measured exactly for $L \le 46$ (meet in the middle): $V(L) - L$ ranges over $[-4, +9]$ with mean $+0.33$. The ceiling is met only at $L = 1, 2, 6$ (the three known solutions). At $L = 46$ the gap to the ceiling is 24 bits. The record excess $+9$ is $m = 2^{47} \cdot 4745 = 2^{46}(3^2+3+1)(3^6+1)$ at $L = 38$. Tail counts at $L = 40$ match $2^{L-k}$ within 5% for $k \le 30$.

| Sibling | $L$ | $V$ | random | trivial |
| --- | ---: | ---: | ---: | ---: |
| base 4, digits $\{0,1\}$, $p = 2$ (dependent bases) | 16 | 30 | 16.0 | 30.4 |
| base 3, digits $\{0,1\}$, $p = 5$ | 34 | 15 | 14.6 | 22.8 |
| base 3, digits $\{0,1\}$, $p = 7$ | 34 | 12 | 12.1 | 18.8 |
| base 5, digits $\{0,1\}$, $p = 2$ | 26 | 24 | 26.0 | 58.4 |
| base 5, digits $\{0,1,2\}$, $p = 2$ | 18 | 30 | 28.5 | 40.8 |

The ceiling is saturated exactly when the bases are multiplicatively dependent, and sits at the random value in every independent case.

### 2.5 How random is the log-Cantor set? (measurement, E5)

$T_K = \{k \bmod 3^K : h(k) \bmod 3^K \in C_K\}$ has $2^K$ elements. Its Fourier transform over frequencies $3 \nmid \xi$ was computed for $K = 4, \dots, 15$ (and once at $K = 16$), against a random set of the same tree shape (every node keeps 2 of its 3 children). Units of $2^{-K/2}$:

| $K$ | rms | median | max | baseline median | baseline max | max / baseline | $-\log_3(\max)/K$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.707 | 0.590 | 1.45 | 0.575 | 1.34 | 1.09 | 0.2305 |
| 7 | 0.707 | 0.562 | 2.41 | 0.590 | 1.84 | 1.31 | 0.2009 |
| 10 | 0.707 | 0.510 | 3.44 | 0.590 | 2.29 | 1.51 | 0.2029 |
| 13 | 0.707 | 0.507 | 4.46 | 0.589 | 2.53 | 1.76 | 0.2108 |
| 15 | 0.707 | 0.503 | 5.71 | 0.589 | 2.71 | 2.10 | 0.2098 |
| 16 | 0.707 | 0.498 | 6.08 | 0.589 | 2.88 | 2.11 | 0.2128 |

- The rms is exactly $1/\sqrt2$ for every $K$. This follows from Parseval and the tree shape.
- **$T_K$ is not Fourier-random.** Its median falls (0.59 to 0.50) while its maximum grows faster than the baseline (ratio 1.09 to 2.11). At $K = 16$ the 99%, 99.9% and 99.99% quantiles are 1.90, 2.70, 3.50 against 1.52, 1.86, 2.15. The distribution has a heavier tail than a random set of the same shape.
- The finite-$K$ exponent $-\log_3(\max)/K$ is flat at $0.20$–$0.21$ for $K = 7, \dots, 16$. For the baseline it rises (0.235 at $K = 9$, 0.255 at $K = 15$) toward the square-root value $\alpha/2 = 0.3155$.
- From $K \le 16$ I cannot tell whether the true exponent is about $0.21$ or drifts slowly up to $0.3155$. The baseline uses 1 to 3 random draws per $K$; the trend rests on 13 values of $K$.
- A possible cause, not derived: the discrete logarithm is affine in the upper half of the digits (the fact Yu's proof uses), so $T_K$ is a union of affine copies of Cantor sets, whose own Fourier coefficients are products of cosines with a multifractal distribution.

The least element of $T_K$ above 4 is $10, 10, 10, 12, 12, 12, 36, 93, 93, 166, 166, 567$ for $K = 4, \dots, 15$, within a factor 3 of $1.5^K$. Erdős's conjecture is the statement that this least element exceeds $0.79\,K$.

### 2.6 The ceiling of the Fourier method (derivation, E7)

A pointwise bound $|\widehat{T_K}(\xi)| \ll 3^{-\gamma K}$ and the triangle inequality give, for $N \le 3^K$,
$$\#(T \cap [1, N]) \le N (2/3)^K + O\!\left(K \, 3^{(\alpha - \gamma) K}\right).$$
Balancing at $N = 3^{(1-\gamma)K}$ gives the exponent $\alpha - \delta$ with $\delta = \gamma(1-\alpha)/(1-\gamma)$. With Yu's $\gamma$ this reproduces his $\delta = 0.0258536438$ to ten digits. Parseval caps $\gamma$ at $\alpha/2$.

| Source | $\gamma$ | exponent | horizon multiple $\kappa = K/\log_3 N$ |
| --- | ---: | ---: | ---: |
| Narkiewicz | 0 | 0.6309 | 1.000 |
| Yu 2026 (proved) | 0.0655 | 0.6051 | 1.070 |
| measured exponent, if it persists | 0.21 | 0.53 | 1.27 |
| square-root limit | 0.3155 | 0.4608 | 1.461 |
| finiteness | | 0 | grows like $N/\log N$ |

**So a pointwise Fourier bound with the triangle inequality cannot give better than $N^{\alpha/(2-\alpha)} = N^{0.4608}$, and it looks at most 1.46 times past the horizon.** Finiteness needs $K = 1.26\,N$ digits, an exponential multiple. Yu notes that $L^1$ and circle-method arguments do better than his $\delta$; those use cancellation between frequencies and are not covered by this ceiling.

---

## 3. The yardstick: the horizon multiple

Every tool can be graded by how many digits past $\log_3 k$ it controls, as a multiple $\kappa$.

- Residue counting: $\kappa = 1$.
- $L^2$ Fourier decay (Yu): $\kappa = 1.07$.
- Any pointwise Fourier bound: $\kappa \le 1.46$.
- The conjecture: $\kappa \to \infty$.

The same reading applies to Collatz, where the $x^{0.95}$ bound on exceptional residues is $\kappa = 1$ and the conjecture needs $\kappa \to \infty$. A proposed concept should say which $\kappa$ it reaches.

---

## 4. Candidates against three gates

**G1** not a tautology (computable without running the orbit). **G2** fails where it must (dependent bases; $3^n$ in place of $2^n$; negative integers for Collatz). **G3** bears on every $n$, i.e. reaches $\kappa = \infty$.

| Candidate | G1 | G2 | G3 | Verdict |
| --- | --- | --- | --- | --- |
| Stage 221 carry laws | pass | fail (true on the $-17$ cycle) | fail | dead |
| Stage 221 Janus equation | fail (needs the orbit) | fail (exact on all sibling cycles) | fail | dead |
| Self-power point $x^* = -1/2$ | pass | pass (accounts for both signs) | fail (forced depth $\log_3 k$ only) | explains the finite part |
| Axiom VC($c$): $V(L) \le cL + O(1)$ for some $c < \log_2 3$ | pass | pass (saturates in base 4, random in five independent cases) | as an axiom, yes | implies Erdős; unproved; stronger than Erdős (uniform over multipliers $u \le 2^{\delta L}$); statistical, names no mechanism |
| Axiom DL($c$): first digit 2 of $4^k$ before position $c \log k$ | pass | untested | as an axiom, yes | same class as VC |
| Pointwise Fourier decay | pass | pass (Yu: fails for $3^n$) | fail ($\kappa \le 1.46$) | real mathematics, capped |

No candidate passes all three as a theorem. The two axioms are sized to finish the problem and are consistent with the data. They are randomness statements, like the X-type axioms of `OPEN_BARRIER.md` Sections 10 to 22.

---

## 5. What this stage adds, and what it does not

Derived or measured here and not in the sources read: the Catalan dictionary of 2.2 with the check to $|n| \le 5000$; the reading of $1, 4, 256$ as a power tower converging to Brussel's fixed point; the valuation ceiling $V(L)$ to $L = 46$ with siblings; the Fourier statistics of $T_K$ to $K = 16$ and the heavier-than-random tail; the ceiling $\alpha/(2-\alpha)$; the horizon multiple as a grading scale. The literature search was short, so "not found" is weaker than "new".

Not achieved: any statement about every $n$, and any mechanism. The identified missing ingredient is the one fact no averaging method sees: $k$ is an integer, so its upper digits are zero and the series $\sum_j \binom{k}{j} 3^j$ stops at $j = k$. In Yu's proof the integers are the single point $b = 0$ of each affine fibre, which has measure zero in the average.

On the claim that current mathematics can never prove these conjectures: for the ternary problem, a power-saving randomness theorem was proved with existing tools three weeks before this stage. The measured gap between what is proved ($\gamma = 0.0655$) and what the data show ($\gamma \approx 0.21$ or more) is room for current methods. The gap between any such bound and finiteness is of a different kind, and nothing here closes it.

---

## 6. Next steps, in order

1. **Derive the sup-norm exponent of $\widehat{T_K}$.** A prediction near 0.21, or a proof that it tends to $\alpha/2$, is a testable formula. It decides whether the heavier tail is a real non-random property.
2. **Run the same measurement on Collatz.** Tao proved decay faster than any power of $n$ for the Syracuse random variable mod $3^n$. Measure whether the decay is in fact a power of $3^n$, and with what exponent against the square-root limit. A power saving there would sharpen almost-all results. It would say nothing about every orbit.
3. **Look for a statement that uses $b = 0$.** Any route to $\kappa = \infty$ has to use the termination of the binomial series or the real size of $4^k$, together with the 3-adic digits.

---

## Sources

- Han Yu, *Ternary expansions of $2^n$*, [arXiv:2611.35742](https://arxiv.org/abs/2611.35742) (2026).
- Eric S. Brussel, *A family of p-adic isometries, fixed points, and the number three*, [arXiv:math/0603387](https://arxiv.org/abs/math/0603387) (2006).
- J. C. Lagarias, *Ternary expansions of powers of 2*, [arXiv:math/0512006](https://arxiv.org/abs/math/0512006) (J. London Math. Soc. 2009).
- W. Abram, J. C. Lagarias, *Intersections of multiplicative translates of 3-adic Cantor sets*, [arXiv:1308.3133](https://arxiv.org/abs/1308.3133) (2014).
- R. I. Saye, *On two conjectures concerning the ternary digits of powers of two*, [arXiv:2202.13256](https://arxiv.org/abs/2202.13256) (J. Integer Seq. 2022).
- R. J. Lipton, *A challenge from Dyson*, [rjlipton.com](https://rjlipton.com/2014/09/09/a-challenge-from-dyson/) (2014).
- T. Tao, *Almost all orbits of the Collatz map attain almost bounded values* (2019), for the Syracuse Fourier decay cited in Section 1; cited from memory, not re-read for this stage.
