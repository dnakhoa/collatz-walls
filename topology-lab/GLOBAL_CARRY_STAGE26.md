# Stage 26 — The Global Carry on Average

Files: [`averaged_carry_lab.py`](averaged_carry_lab.py) (Sections 1–5), [`ballot_equidist.c`](ballot_equidist.c) and [`ballot_equidist_lab.py`](ballot_equidist_lab.py) (Section 6), [`tilted_syracuse_lab.py`](tilted_syracuse_lab.py) (Section 7). Builds on [`GLOBAL_CARRY_ATTEMPT.md`](GLOBAL_CARRY_ATTEMPT.md) (Stage 23), [`GLOBAL_CARRY_STAGE24.md`](GLOBAL_CARRY_STAGE24.md) and [`KL_ASYMPTOTICS.md`](KL_ASYMPTOTICS.md) (Stage 25).

Grades: **proved** (argument written out here), **computed** (with the number of independent implementations), **read at source** (by a reading agent), **conditional** (on a named hypothesis), **not proved**.

## 0. Outcome

**The Collatz conjecture is not proved, and neither is the Global Carry.** This stage changes the question rather than answering it.

Stages 23 and 24 ended with one sentence: every statement proved in this lab uses only the first $\log_2 n$ parities of an integer of size $n$, and the Global Carry is about what happens after that. The single-point version of "after that" is the conjecture itself (Theorem R of Stage 24). This stage isolates the **averaged** version: $W(K, j)$, the number of integers below $2^K$ whose ballot path runs $j$ steps past their bit length. (Results about long stretches of trajectories for almost every integer exist, notably Tao's 2019 theorem; they are of a different kind and do not bound $W(K,j)$.)

| Item | Statement | Grade |
| :--- | :--- | :--- |
| Theorem 26.1 | For a parity word $w$ of length $K$ with $a$ ones: $2^K x - 3^a r = C_w$, $0 \le x < 3^a$, and the endpoint $x = T^K(r)$ is Tao's Syracuse sum of the gaps of $w$ read from the end. On ballot words $x/3^a - r/2^K \in [\tfrac{1}{3 \cdot 2^K}, \tfrac{a}{3 \cdot 2^K}]$. | Proved; checked on all 131,070 words of length $\le 16$. |
| Theorem 26.2 | The integers $n < 2^K$ whose coefficient stopping time exceeds $K + j$ correspond exactly to the ballot words of length $K + j$ whose normalised Syracuse residue $x/3^a$ lies in $[0, 2^{-j})$, up to an explicit boundary layer. | Proved; checked in 54 cells. |
| Theorem 26.3 | Exact recursion for the Fourier sums of the ballot set; at odd frequencies the whole sum is produced by the paths that die at that step. | Proved; checked to $10^{-13}$. |
| Theorem 26.4 | If the Fourier sums of $x/3^a$ over ballot words decay like $2^{-\gamma K}/K$ for frequencies up to $2^{\gamma K}$, then $\#\{n \le X : \sigma(n) = \infty\} \ll X^{1 - \eta/(1-\gamma) + o(1)}$, against the known $X^{1-\eta}$ (sharpened to $X^{1-\eta}(\log X)^{-3/2}$ in Corollary 26.12). With decay $K^{-A}$ for every $A$ the gain is $(\log X)^{-A}$ for every $A$. | Conditional. |
| Theorem 26.5 | Gluing: for a word $pv$, $u(pv) \equiv \{x(p) 2^{-L} \bmod 3^{\alpha}\}/3^{\alpha} + G(v, \alpha) \pmod 1$. The Fourier sum over ballot words is a sum, over the number $\alpha$ of odd steps in the prefix, of a prefix sum at the 3-adic frequency $h 2^{-L}$ times a suffix sum. | Proved; checked on 20,000 random pairs and all ballot words of four lengths. |
| Theorem 26.6 | **Unconditional, on average over the length.** For every integer $h \ne 0$, the mean of $|\hat\nu_K(h)|^2$ over any $2 \cdot 3^{s-1}$ consecutive $K > s$ is at most $3^{e} A(s)$, with $A(s)$ explicit and $A(s) = O(s^4 2^{-0.205 s})$. Hence $\frac{1}{X}\sum_{K \le X} |\hat\nu_K(h)|^2 \ll_h X^{-0.129} (\log X)^4$. | Proved; refereed by an independent agent, three gaps closed (Section 10). |
| Corollary 26.7 | The mean over $K \le X$ of the discrepancy of the ballot residues in $[0, 2^K)$ is $\ll X^{-0.06}$. So for each fixed $j$, and for $K$ in a set of density one that is not explicit, the number of $n < 2^{K-j}$ with $\sigma_c(n) > K$ is $(2^{-j} + o(1)) |S_K|$, the first-order value of the Stage 24 coin model. The explicit bound is below $\tfrac12$ only for $X$ beyond about $10^{24}$. | Proved from 26.6. |
| Theorem 26.5′ | Symmetric gluing: the address of a ballot word is a 3-adic function of its past plus a 2-adic function of its future, up to $K/2^K$. | Proved; checked on 20,000 random pairs. |
| Proposition 26.8 | **At every length**, with no averaging: the Fourier coefficient at an odd frequency is exactly a parity-twisted sum over the lowest class, so it is at most the death fraction $\delta_K$ (mean 0.038; exactly 0 for 37% of lengths; at most 0.141 for $45 \le K \le 3000$, computed; no bound below 1 for all $K$ is proved). | Proved (elementary); refereed in the second review (Section 10). |
| Statement T | No large near-coincidences of $2^{-B} \bmod 3^k$ along the ballot region: $\|h 2^{-B}/3^k\| \ge K^{-C}$ for $B \ge 1$, $h$ coprime to 6. Scanned over its full window for $K \le 2000$ and five values of $h$: holds with $C = 2.09$, as a random model predicts for $C > 2$. | Open (Mahler-type). |
| Theorem 26.9, Corollary 26.10 | **Statement T implies** decay $\exp(-K^{1/4})$ of the lowest-class sums $F_{t,\alpha}(h 2^s)$ for $h \le K^A$, $|s| \le \sqrt K$, hence equidistribution at every length, hence $\#\{n \le X : \sigma(n) = \infty\} \ll X^{1-\eta} (\log X)^{-A}$ for every $A$ (the unconditional baseline is $(\log X)^{-3/2}$, Corollary 26.12). | Conditional on T; proof in Section 5.8; refereed in the second review, no error found, gaps closed (Section 10). |
| Theorem 26.11, Corollary 26.12 | **Exact and unconditional.** $K |S_K| = \sum_{k=1}^{K} N_k |S_{K-k}|$, where $N_k$ counts the words of length $k$ whose endpoint is above the line (Sparre Andersen's identity). Hence $|S_K| \asymp 2^{(1-\eta)K} K^{-3/2}$ and $\#\{n \le X : \sigma(n) = \infty\} \ll X^{1-\eta} (\log X)^{-3/2}$. | Proved, with a self-contained proof (cyclic lemma); refereed in a third review (Section 10); recursion checked exactly for $K \le 1200$ here and $K \le 3000$ by the referee. |
| Theorem 26.13, Corollary 26.14 | **Unconditional, every length, no rate.** By Ridout's theorem (Mahler's method) in place of Statement T: lowest-class sums are $o(|B(t,\alpha)|)$ at each fixed frequency, so $\hat\mu_K(l) \to 0$ and $W(K-j,j)/|S_K| \to 2^{-j}$ along **all** $K$, and $\#\{n \le X : \sigma(n) = \infty\} = o(X^{1-\eta} (\log X)^{-3/2})$. Ineffective as proved here; Theorem 26.20 (Section 5.13) later gives an effective proof by a different input. | Proved, ineffectively; refereed twice (fourth and fifth reviews), no error found (Section 10). |
| Proposition 26.15, Lemma 26.J, Corollary 26.16 | **Where the ineffectivity sits.** Everything in Theorem 26.13 is computable except one quantity, the largest depth $\Delta_K$ of a near-coincidence at scale $K$: the theorem holds at every $K$ with $\Delta_K \le K/(600 z(\eta))$. Computed: depth at most $20.5$ over all pairs up to scale 1500. An elementary gap principle shows that deep coincidences number $O(\log \Lambda)$ up to $2^\Lambda$, which is not enough to replace Ridout. | Proved (short); checked numerically; refereed once (sixth review), three corrections. |
| Proposition 26.17, Corollary 26.18 | **The bad lengths lie in boundedly many windows.** A Möbius change of variable puts the deep integers into Evertse's quantitative Roth theorem with the three places $\infty, 2, 3$ and targets $-1, 0, 1$: at most $N(\kappa) = 2^{762}\kappa^{-42}$ of them, whatever $h'$. Hence Theorem 26.13 holds at every $K \ge K_2$ outside at most $N$ windows $[\lambda/1.2, 2.1\lambda]$, with $K_2$ and $N$ computable and only the positions unknown. | Proved given Evertse's bound (pages 225–229 read); refereed once (sixth review): conclusion stands, the height convention and one constant corrected. |
| Proposition 26.19 | **The Diophantine input is not an artifact.** Exactly, $F_{t,\alpha}(m 2^t) = \sum_w e(m\, C_w/3^\alpha)$, a characteristic function of a real random variable. Computed: at the moving frequency $2^t$ the normalised sum stays near $0.003$ for $t$ up to 1000, against $10^{-37}$ at a fixed frequency. So $x(w)$ modulo $3^\alpha$ is not equidistributed on a lowest class, and a near-coincidence is a place where a fixed frequency looks like a moving one. | Identity proved (one line) and checked on every word of a small class; the non-decay is numerical; not refereed. |
| Lemmas 26.K–26.M, Theorem 26.20, Corollary 26.21 | **Every length, effective, with a rate.** A published bound for linear forms in two 3-adic logarithms shows that a triangle spans at most a factor $O(\log^2 K)$ in the column index. Placing the chain in the columns $\sqrt K, \dots, K/13$, and replacing independence by a monotonicity property of the ballot conditioning, gives $|F_{t,\alpha}(h 2^s)| \le |B|\exp(-c_* \log K/\log\log K)$ for all large $K$ and all $h \le K^A$, hence a rate for $D_K$ and $E(X) \ll X^{1-\eta}(\log X)^{-3/2} \exp(-c' \log\log X/\log\log\log X)$. The constants are absurdly small. | Proved given (P), a published bound quoted at second hand (the 1996 original was not read); refereed once (seventh review): no mathematical error, seven corrections of wording and consistency; Lemmas 26.K and 26.L checked exactly by two independent computations. |
| Numerics | $S_K$ for $K \le 44$ ($8.3 \cdot 10^{10}$ residues): Fourier coefficients at the square-root level and no bias at the scales measured (bins of width $2^{-14}$, frequencies $l \le 256$). | Computed once; brute-force check for $K \le 22$. |
| Tao's method | His Fourier-decay proof does not transfer to the ballot set: it needs the walk's slope to exceed the triangles' slope ($\tfrac14 \log 9 < \log 2$), an equality at the critical tilt, where his majorant fails to decay uniformly in the frequency (Monte Carlo). For fixed frequencies the gap is arithmetic, which is what Sections 5.8 and 5.10 supply. | Read at source twice (second reading against v7, with corrections); the majorant failure is computed, $n \le 240$. |

Theorem 26.6 is, as far as this lab knows, the first unconditional bound below the trivial one for $W(K, j)$. It is weak: the window form is below 1 only for windows of more than about $10^4$ lengths, it holds on average over the length and not for every length, only for fixed or very slowly growing $j$, and it does not bear on any single integer.

## 1. The address identity

Notation as in Stage 24. $T(x) = x/2$ or $(3x+1)/2$. For a word $w \in \{0,1\}^K$ let $a = |w|$ be its number of ones, $k_0 < \dots < k_{a-1}$ their positions (from $0$), $r(w) \in [0, 2^K)$ the unique integer whose first $K$ parities are $w$, and

$$x(w) = T^K(r(w)), \qquad C_w = \sum_{i=0}^{a-1} 3^{a-1-i}\, 2^{k_i}, \qquad u(w) = \frac{x(w)}{3^a} .$$

$w$ is **ballot** if $3^{a_t} > 2^t$ for $1 \le t \le K$; $B(K)$ is the set of ballot words, so $|B(K)| = |S_K|$, and $\sigma_c(n) > K$ exactly when the length-$K$ word of $n$ is ballot.

**Theorem 26.1.** For every $w \in \{0,1\}^K$:

- (a) $2^K x(w) - 3^a r(w) = C_w$.
- (b) $0 \le x(w) < 3^a$. So $x(w)$ is the least non-negative residue of $C_w 2^{-K}$ modulo $3^a$.
- (c) With the gaps read from the end, $b_1 = K - k_{a-1}$ and $b_m = k_{a-m+1} - k_{a-m}$ for $2 \le m \le a$,
  $$x(w) \equiv \sum_{m=1}^{a} 3^{m-1}\, 2^{-(b_1 + \dots + b_m)} \pmod{3^a},$$
  which is the Syracuse sum $F_a$ of Tao (arXiv:1909.03562) on the reversed gap sequence.
- (d) If $w$ is ballot, $\dfrac{1}{3 \cdot 2^K} \le u(w) - \dfrac{r(w)}{2^K} \le \dfrac{a}{3 \cdot 2^K}$.

*Proof.* (a) Induction on $t$ gives $T^t(n) = (3^{a_t} n + C_t)/2^t$ with $C_{t+1} = C_t$ after an even step and $C_{t+1} = 3 C_t + 2^t$ after an odd one; unrolling gives $C_w$.

(b) Induction on $K$. Let $r' < 2^{K+1}$ and $r = r' \bmod 2^K$, so $r' = r + m 2^K$ with $m \in \{0,1\}$ and $T^K(r') = x + m 3^a \le 2 \cdot 3^a - 1$ by the incremental recurrence of Stage 24 and the induction hypothesis. If the next step is even, $T^K(r')$ is even, hence $\le 2 \cdot 3^a - 2$, and $T^{K+1}(r') \le 3^a - 1$. If it is odd, $T^{K+1}(r') \le (3(2 \cdot 3^a - 1) + 1)/2 = 3^{a+1} - 1$.

(c) The term $i$ of $C_w 2^{-K}$ is $3^{a-1-i} 2^{-(K - k_i)}$; put $m = a - i$ and note $b_1 + \dots + b_m = K - k_{a-m}$.

(d) By (a), $u - r/2^K = C_w/(3^a 2^K) = 2^{-K} \sum_i 2^{k_i}/3^{i+1}$. A ballot word starts with an odd step, so $k_0 = 0$ and the term $i = 0$ is $1/3$. For $i \ge 1$ the ballot condition at $t = k_i$, where $a_t = i$, gives $3^i > 2^{k_i}$, so the term is below $1/3$. $\qquad\blacksquare$

Part (d) says that on ballot words the 2-adic address $r/2^K$ and the 3-adic address $x/3^a$ are the same real number up to $K/2^K$. This is formula (1) of Stage 24 divided by $2^K$; the point of restating it is part (c): the real position of a ballot residue in $[0, 2^K)$ **is** the archimedean position of a Syracuse residue in $[0, 3^a)$.

## 2. The carry beyond the bit length is a small Syracuse residue

Let $W(K, j) = \#\{0 \le n < 2^K : \sigma_c(n) > K + j\}$. These are the integers of at most $K$ bits whose ballot path continues $j$ steps past their own bit length. Stage 24 measured $W$ against a coin model for $K \le 36$; nothing was proved about it beyond $W(K, j) \le |S_K|$.

**Theorem 26.2.** For $K, j \ge 1$ and $K' = K + j$:

$$\#\{w \in B(K') : u(w) < 2^{-j}\} \;\le\; W(K, j) \;=\; \#\{w \in B(K') : r(w) < 2^K\} \;\le\; \#\Big\{w \in B(K') : u(w) < 2^{-j} + \frac{K'}{3 \cdot 2^{K'}}\Big\}.$$

*Proof.* $n \mapsto$ (its word of length $K'$) is a bijection from $[0, 2^{K'})$ to $\{0,1\}^{K'}$, and $\sigma_c(n) > K'$ iff that word is ballot, so $W(K,j)$ counts the ballot words of length $K'$ with $r(w) < 2^K$, that is $r(w)/2^{K'} < 2^{-j}$. Apply 26.1(d). $\qquad\blacksquare$

So the averaged Global Carry is an equidistribution question: **how many ballot words have their Syracuse residue in the initial interval of relative length $2^{-j}$?** If $u(w)$ were equidistributed over $B(K')$ the answer would be $|S_{K'}| 2^{-j}$, which is the coin model of Stage 24. The bound $W(K,j) \le |S_K|$ of the literature is what one gets from knowing nothing about $u$.

The single-point Global Carry is the degenerate case: $\sigma_c(n) = \infty$ means that $u$ of the length-$K'$ prefix of the parity sequence of $n$ is at most $(n + K'/3)/2^{K'}$ for every $K'$.

## 3. Where non-uniformity can come from

Let $e(t) = e^{2\pi i t}$, $S_K^{\text{low}} = \{r \in S_K : 3^a < 2^{K+1}\}$ (the residues whose even continuation dies) and

$$M_K(l) = \sum_{r \in S_K} e\!\left(\frac{l\, r}{2^K}\right).$$

**Theorem 26.3.** For every integer $l$,

$$M_{K+1}(l) = \big(1 + (-1)^l\big) \sum_{r \in S_K} e\!\left(\frac{l\, r}{2^{K+1}}\right) \;-\; \sum_{r \in S_K^{\text{low}}} (-1)^{l\, x(r)}\, e\!\left(\frac{l\, r}{2^{K+1}}\right), \qquad x(r) = T^K(r).$$

In particular, for odd $l$, $M_{K+1}(l) = -\sum_{r \in S_K^{\text{low}}} (-1)^{x(r)} e(l r/2^{K+1})$.

*Proof.* The two lifts of $r \in S_K$ to $\mathbb{Z}/2^{K+1}$ are $r$ and $r + 2^K$, with endpoints $x$ and $x + 3^a$ of opposite parity. Both lifts together contribute $e(lr/2^{K+1})(1 + (-1)^l)$. The odd lift always stays ballot. The even lift is $r + 2^K [x \text{ odd}]$, it leaves the ballot set exactly when $3^a < 2^{K+1}$, and its term is $(-1)^{l x} e(l r/2^{K+1})$. $\qquad\blacksquare$

Two consequences.

- Lifting alone is the inverse of the doubling map on addresses and creates no bias at odd frequencies. **All** bias at an odd frequency is created at the last step, by the paths that die, and it is the correlation between the next parity of the endpoint and the position of the residue.
- Equivalently (same proof): the $i$-th binary digit of $r$ equals the $i$-th parity of $r$ XOR the $i$-th parity of $r \bmod 2^i$. The top digits of a ballot residue are the "carry" bits in the literal sense.

## 4. What equidistribution would give

Write $E(X) = \#\{1 \le n \le X : \sigma(n) = \infty\}$ and $\eta = 1 - H_2(\log_3 2) = 0.05004447$. The known bound is $E(X) \ll X^{1-\eta}$ (Lagarias's Theorem F, from $|S_K| \le 2^{(1-\eta)K}$).

**Hypothesis $H(\gamma)$**, for a constant $0 < \gamma < 1$: there is $C$ such that for all $K'$ and all integers $1 \le h \le 2^{\gamma K'}$,

$$\Big|\sum_{w \in B(K')} e\big(h\, u(w)\big)\Big| \le C\, \frac{2^{-\gamma K'}}{K'}\, |B(K')| .$$

**Theorem 26.4 (conditional).** Under $H(\gamma)$, $E(X) \ll X^{\,1 - \eta/(1-\gamma)}$.
Under the weaker hypothesis that for every $A$ the sums are at most $C_A K'^{-A} |B(K')|$ for $1 \le h \le K'^A$, $E(X) \ll_A X^{1-\eta} (\log X)^{-A}$ for every $A$.

*Proof.* Let $n \le 2^K$ with $\sigma(n) = \infty$ and fix $j$. Either $\sigma_c(n) > K + j$, or $\sigma_c(n) = t \le K + j$ and $T^t(n) \ge n$, which by Theorem R(i),(iii) of Stage 24 forces $n < t^{14.3}/2$. Hence $E(2^K) \le W(K, j) + (K+j)^{14.3}$.

By Theorem 26.2, $W(K,j) \le |B(K')| \cdot \nu([0, \beta))$ with $\nu$ the law of $u$ on $B(K')$ and $\beta = 2^{-j} + K'/(3 \cdot 2^{K'})$. The Erdős–Turán inequality (Kuipers–Niederreiter, Theorem 2.5) gives, for every $H \ge 1$,

$$\nu([0,\beta)) \le \beta + \frac{6}{H+1} + \frac{4}{\pi} \sum_{h=1}^{H} \frac{|\hat\nu(h)|}{h} .$$

Take $j = \lfloor \gamma K' \rfloor$ and $H = 2^j$. Under $H(\gamma)$ the sum is $O(2^{-\gamma K'})$, so $W(K,j) \ll 2^{-\gamma K'} |B(K')| \le 2^{(1 - \eta - \gamma) K'}$, and $K = K' - j \ge (1-\gamma) K'$ gives the exponent $(1-\eta-\gamma)/(1-\gamma) = 1 - \eta/(1-\gamma)$. For the second statement apply the hypothesis with $A' = (A+1)/\eta$ and take $j = \lfloor A' \log_2 K' \rfloor$, $H = 2^j$: then $\nu([0,\beta)) \ll K'^{-A'} \log K'$, and $|B(K')| \le 2^{(1-\eta)K'} \le 2^{(1-\eta) K} K'^{(1-\eta) A'}$, so $W(K, j) \ll 2^{(1-\eta)K} K'^{-\eta A'} \log K' \ll 2^{(1-\eta) K} K^{-A}$. $\qquad\blacksquare$

| $\gamma$ | exponent of $E(X)$ | meaning |
| :--- | :--- | :--- |
| $0$ | $0.94996$ | the known bound |
| $0.036$ | $0.94809$ | decay at the Stage 25 model rate $0.9614$ per odd step |
| $0.25$ | $0.93327$ | |
| $(1-\eta)/2 = 0.475$ | $0.90468$ | the square-root (random-set) level |

Three remarks on scope.

- **This would be a rigorous bound on the averaged Global Carry $W(K, j)$ below the trivial $|S_K|$**, even in the logarithmic version. It is an averaged statement over the ballot set, so the single-point obstruction of Stages 23–24 does not apply to it.
- **It cannot reach the conjecture.** The law $\nu$ has only $|B(K')|$ atoms, so no interval shorter than about $1/|B(K')|$ can be controlled and $j$ is at most $(1-\eta) K'$; under $H(\gamma)$ the method stops at $j = \gamma K'$. Full equidistribution down to the scale $1/|S_{K'}|$ would say that no $n < 2^K$ survives past $K' \approx K/\eta \approx 20 K$, which is the random model's $\sigma_c(n) \lesssim 20 \log_2 n$ and, by Corollary R2 of Stage 24, far more than the conjecture needs. No Fourier bound gives that.
- **It is not Tao's theorem.** Tao's mixing is for gaps that are independent with $P(b = k) = 2^{-k}$. The uniform measure on $B(K')$ is exponentially rare under that law ($2^{-\eta K'}$) and Tao's decay is $O_A(n^{-A})$ for every $A$, faster than any power but not exponential. The measure that makes ballot words typical is the tilted one, with gaps geometric of mean $\log_2 3$: the multiplicative drift is then zero and the ballot condition costs only a power of $K'$. So $H$ needs the Syracuse mixing **at the critical tilt, conditioned on the ballot event**.

## 5. An unconditional result on average over the length

### 5.1 Gluing

For $s \ge 1$ and $1 \le \alpha \le s$ let $B(s, \alpha)$ be the ballot words of length $s$ with $\alpha$ ones, and $V(s, \alpha; L)$ the words $v$ of length $L$ such that $pv$ is ballot for $p \in B(s, \alpha)$. This set depends on $p$ only through $(s, \alpha)$: it is the set of $v$ that keep the margin $3^{\alpha + a_t(v)}/2^{s+t}$ above 1 for $1 \le t \le L$. $B(s,\alpha)$ is non-empty exactly when $3^\alpha > 2^s$ (Lemma 26.C below), and only such $\alpha$ occur. So

$$B(s + L) = \bigsqcup_{\alpha} B(s, \alpha) \times V(s, \alpha; L).$$

For a word $v$ taken on its own, $r(v)$, $x(v)$, $a(v)$ are as in Section 1.

**Theorem 26.5 (gluing).** Let $p \in \{0,1\}^s$ have $\alpha \ge 1$ ones and $v \in \{0,1\}^L$. Then $y = T^s(r(pv))$ is the unique integer in $[0, 2^L 3^{\alpha})$ with $y \equiv x(p) \pmod{3^{\alpha}}$ and $y \equiv r(v) \pmod{2^L}$, and

$$u(pv) \equiv \frac{\{x(p)\, 2^{-L}\}_{3^\alpha}}{3^{\alpha}} + G(v, \alpha) \pmod 1, \qquad G(v, \alpha) = \frac{x(v)}{3^{\alpha + a(v)}} - \frac{\{r(v)\, 2^{-L}\}_{3^\alpha}}{3^{\alpha}},$$

where $\{\cdot\}_{3^\alpha}$ is the least non-negative residue modulo $3^{\alpha}$ and $2^{-L}$ is the inverse of $2^L$ modulo $3^\alpha$.

*Proof.* $r(pv) \equiv r(p) \pmod{2^s}$, so $r(pv) = r(p) + M 2^s$ with $0 \le M < 2^L$ and $y = x(p) + M 3^{\alpha}$, which gives $y \equiv x(p) \pmod{3^\alpha}$ and $0 \le y < 2^L 3^\alpha$ by 26.1(b). The next $L$ parities of $y$ are $v$, so $y \equiv r(v) \pmod{2^L}$, say $y = r(v) + N 2^L$ with $N = \lfloor y/2^L \rfloor \in [0, 3^{\alpha})$, and $x(pv) = T^L(y) = x(v) + N 3^{a(v)}$. From $N 2^L \equiv x(p) - r(v) \pmod{3^{\alpha}}$ we get $N/3^{\alpha} \equiv \{x(p) 2^{-L}\}/3^{\alpha} - \{r(v) 2^{-L}\}/3^{\alpha} \pmod 1$, and $u(pv) = x(v)/3^{\alpha + a(v)} + N/3^{\alpha}$. $\qquad\blacksquare$

The integer met by the trajectory at time $s$ is the Chinese-remainder glue of the past (a residue modulo $3^\alpha$) and the future (a residue modulo $2^L$). The theorem says that, modulo 1, the address of the whole word is a **sum** of a term that sees only the prefix and a term that sees only the suffix. For an integer $h$ this gives the exact decomposition (a sum over $\alpha$ of products, not a single product)

$$\sum_{w \in B(s+L)} e\big(h\, u(w)\big) = \sum_{\alpha} \Phi_{s,\alpha}\big(h\, 2^{-L}\big)\, \Psi_{\alpha}, \qquad \Phi_{s,\alpha}(\xi) = \sum_{p \in B(s,\alpha)} e\!\Big(\frac{\xi\, x(p)}{3^{\alpha}}\Big), \quad \Psi_\alpha = \sum_{v \in V(s,\alpha;L)} e\big(h\, G(v,\alpha)\big). \tag{5.1}$$

$\Phi_{s,\alpha}$ is a function on $\mathbb{Z}/3^{\alpha}$. The frequency at which the prefix is tested, $h 2^{-L} \bmod 3^{\alpha}$, is halved 3-adically each time the word is made one letter longer.

### 5.2 Three elementary lemmas

**Lemma 26.A (fibres).** For $y \in \mathbb{Z}$, $\#\{p \in B(s, \alpha) : x(p) = y\} \le \alpha/6 + 1$.

*Proof.* By 26.1(a),(d), $r(p) = 2^s y/3^{\alpha} - C_p/3^{\alpha}$ with $C_p/3^\alpha \in [\tfrac13, \tfrac{\alpha}{3}]$. So $r(p)$ lies in an interval of length $(\alpha - 1)/3$; it is odd because a ballot word starts with an odd step; and $p \mapsto r(p)$ is injective. An interval of length $\ell$ contains at most $\ell/2 + 1$ odd integers. $\qquad\blacksquare$

(In the enumeration to $s = 24$ every fibre has size 1. Injectivity is not needed and is not claimed.)

**Lemma 26.B (comparison of continuation counts).** Let $3^{\alpha_0} > 2^s$ and $\alpha_0 < \alpha \le s$. Then $|V(s, \alpha_0; L)| \le |V(s, \alpha; L)|$, and with $d = \lceil (\alpha - \alpha_0) \log 3/\log\tfrac32 \rceil$,

$$|V(s, \alpha; L)| \le 2^{d}\, |V(s, \alpha_0; L)| \qquad \text{for every } L \ge 0 .$$

(The hypothesis $3^{\alpha_0} > 2^s$ is needed: from a state with margin below 1 there are no continuations at all.)

*Proof.* Monotonicity: a continuation that keeps the margin above 1 from a lower start keeps it above 1 from a higher one. For the inequality, let $v \in V(s, \alpha; L)$. After $d$ odd steps from the state $(s, \alpha_0)$ the margin is $(3/2)^d\, 3^{\alpha_0}/2^s \ge 3^{\alpha}/2^s$, every intermediate margin is larger than the starting one, which exceeds 1 by hypothesis, and from there $v$ keeps every margin at least as large as it does from $(s, \alpha)$. So $1^d v \in V(s, \alpha_0; L + d)$, and $v \mapsto 1^d v$ is injective. Restricting a word of $V(s, \alpha_0; L + d)$ to its first $L$ letters lands in $V(s, \alpha_0; L)$ and is at most $2^d$-to-one. $\qquad\blacksquare$

**Lemma 26.C (cycle lemma).** If $3^{\alpha} > 2^{s}$ then $|B(s, \alpha)| \ge \binom{s}{\alpha}/s$.

*Proof.* Give an odd letter the weight $\log 3 - \log 2$ and an even letter $-\log 2$; a word is ballot iff all its partial sums are positive. A word with $\alpha$ ones has positive total. Rotating it to start just after the last position where the partial sum is minimal makes all partial sums positive, so every cyclic class contains a ballot word, and a class has at most $s$ elements. $\qquad\blacksquare$

### 5.3 The theorem

Let $\nu_K$ be the law of $u(w)$ for $w$ uniform on $B(K)$ and $\hat\nu_K(h) = |B(K)|^{-1} \sum_{w \in B(K)} e(h\, u(w))$. Put $d(\alpha, \alpha_0) = \lceil (\alpha - \alpha_0) \log 3/\log\tfrac32 \rceil$ for $\alpha_0 < \alpha$ and $d = 0$ for $\alpha_0 \ge \alpha$, and define

$$\omega_s(\alpha) = \Big( \sum_{\alpha_0} |B(s, \alpha_0)|\, 2^{-d(\alpha, \alpha_0)} \Big)^{-1}, \qquad A_e(s) = \sum_{\alpha} |B(s,\alpha)|\, \omega_s(\alpha)\, \min\!\Big(1,\ \frac{3^{e+1}}{2} \cdot \frac{\alpha/6 + 1}{|B(s,\alpha)|}\Big), \qquad A = A_0 .$$

**Theorem 26.6.** Let $h \ne 0$ be an integer and $3^e$ the exact power of 3 dividing $h$. For every $s \ge 1$ and every $K_0 > s$, with $P = 2 \cdot 3^{s-1}$,

$$\frac{1}{P} \sum_{K = K_0}^{K_0 + P - 1} \big|\hat\nu_K(h)\big|^2 \le A_e(s) \le 3^e A(s), \qquad A(s) = O\big(s^4\, 2^{-c s}\big), \quad c = 0.205 .$$

Consequently, for $X \ge 3$, $\ \dfrac{1}{X} \sum_{K \le X} |\hat\nu_K(h)|^2 \ll 3^e\, X^{-0.129} (\log X)^4$.

*Proof.* Fix $s$, write $K = s + L$, and let $\pi_K(\alpha) = |B(s,\alpha)|\,|V(s,\alpha;L)|/|B(K)|$, a probability vector in $\alpha$.

*Step 1 (reduction to the prefix).* By (5.1) and $|\Psi_\alpha| \le |V(s,\alpha;L)|$,
$$|\hat\nu_K(h)| \le \sum_\alpha \pi_K(\alpha)\, f_\alpha(L), \qquad f_\alpha(L) = \frac{|\Phi_{s,\alpha}(h\, 2^{-L})|}{|B(s,\alpha)|} \le 1,$$
and by Jensen $|\hat\nu_K(h)|^2 \le \sum_\alpha \pi_K(\alpha) f_\alpha(L)^2$.

*Step 2 (weights, uniformly in $K$).* For any $\alpha_0$ with $B(s, \alpha_0) \ne \emptyset$, $|V(s,\alpha_0;L)| \ge 2^{-d(\alpha,\alpha_0)} |V(s,\alpha;L)|$ by Lemma 26.B. Summing $|B(K)| = \sum_{\alpha_0} |B(s,\alpha_0)|\,|V(s,\alpha_0;L)|$ gives $|V(s,\alpha;L)|/|B(K)| \le \omega_s(\alpha)$, that is $\pi_K(\alpha) \le |B(s,\alpha)|\, \omega_s(\alpha)$ for every $K > s$.

*Step 3 (Parseval over one period).* Write $h = 3^e h'$. If $\alpha \le e$ use $f_\alpha \le 1$; this is what $A_e$ charges, because $|B(s,\alpha)| \le 2^s < 3^{\alpha} \le 3^e$ makes the minimum in its definition equal to 1. If $\alpha > e$, then $e(h\, 2^{-L} x/3^{\alpha}) = e(h' 2^{-L} x/3^{\alpha - e})$ depends on $x \bmod 3^{\alpha - e}$, and since 2 is a primitive root modulo $3^{\alpha-e}$, as $L$ runs over $P$ consecutive integers the frequency $h' 2^{-L}$ runs over the units of $\mathbb{Z}/3^{\alpha-e}$, each exactly $P/(2 \cdot 3^{\alpha-e-1})$ times. With $N(y) = \#\{p \in B(s,\alpha) : x(p) \equiv y \bmod 3^{\alpha-e}\}$, Parseval on $\mathbb{Z}/3^{\alpha - e}$ gives
$$\sum_{\xi\ \mathrm{unit}} \Big|\sum_y N(y)\, e\Big(\frac{\xi y}{3^{\alpha-e}}\Big)\Big|^2 \le 3^{\alpha-e} \sum_y N(y)^2 \le 3^{\alpha - e} \cdot 3^e \big(\tfrac{\alpha}{6} + 1\big) \cdot |B(s,\alpha)|,$$
because a residue class modulo $3^{\alpha-e}$ contains at most $3^e$ integers of $[0, 3^{\alpha})$ and each has at most $\alpha/6 + 1$ preimages (Lemma 26.A). Dividing by the number $2 \cdot 3^{\alpha-e-1}$ of units, the mean of $f_\alpha(L)^2$ over the window is at most $\tfrac{3^{e+1}}{2} (\alpha/6 + 1)/|B(s,\alpha)|$, and also at most 1.

*Step 4.* Sum Step 1 over the window and insert Steps 2 and 3: the mean is at most $A_e(s)$.

*Step 5 (size of $A$).* Since $|B(s,\alpha)|\,\omega_s(\alpha) \min(1, \cdot) \le \tfrac32 (\alpha/6 + 1)\, \omega_s(\alpha)$, it suffices to show $\omega_s(\alpha) = O(s^2 2^{-cs})$ uniformly in $\alpha$; there are at most $s$ values of $\alpha$ and the factor is $O(s)$. Let $\kappa = \log 3/\log \tfrac32 = 2.7095$, let $\beta^* = 2^\kappa/(1 + 2^\kappa) = 0.8674$, so that $H_2'(\beta^*) = -\kappa$, and $c = H_2(\beta^*) - \kappa (1 - \beta^*) = 0.5645 - 0.3593 = 0.205$. Keep one term $\alpha_0$ in the sum defining $\omega_s(\alpha)$ and use Lemma 26.C with $\binom{s}{\alpha_0} \ge 2^{s H_2(\alpha_0/s)}/(s+1)$:
$$\omega_s(\alpha) \le \frac{2^{d(\alpha,\alpha_0)}}{|B(s,\alpha_0)|} \le s(s+1)\, 2^{d(\alpha, \alpha_0) - s H_2(\alpha_0/s)} .$$
If $\alpha \le \beta^* s$ take $\alpha_0 = \alpha$: $d = 0$, and $H_2(\alpha/s) \ge H_2(\beta^*) \ge c$ because $H_2$ decreases on $[\tfrac12, 1]$ and $\alpha/s > \log_3 2 > \tfrac12$. If $\alpha > \beta^* s$ take $\alpha_0 = \lfloor \beta^* s \rfloor$ (for $s \ge 8$ this satisfies $3^{\alpha_0} > 2^s$, since $\beta^* s - 1 > s \log_3 2$): then $d \le \kappa(\alpha - \alpha_0) + 1 \le \kappa (1 - \beta^*) s + \kappa + 1$ and $H_2(\alpha_0/s) \ge H_2(\beta^*)$, so the exponent is at most $-cs + \kappa + 1$. $\qquad$

*Cesàro form.* Choose $s$ with $P = 2 \cdot 3^{s-1} \le X < 3P$ and cover $(s, X]$ by $\lceil (X - s)/P \rceil$ windows of length $P$ that start above $s$: $\sum_{K \le X} |\hat\nu_K(h)|^2 \le s + 2X A_e(s)$, and $2^{-cs} \asymp X^{-c/\log_2 3} = X^{-0.129}$. $\qquad\blacksquare$

Computed values of the bound (exact rational arithmetic on the ballot counts): $A(10) = 0.850$, $A(20) = 0.246$, $A(40) = 1.99 \cdot 10^{-2}$, $A(80) = 1.07 \cdot 10^{-4}$, $A(200) = 8.97 \cdot 10^{-12}$, with $\log_2 A(s)/s = -0.192$ at $s = 400$. The bound is below 1 from $s \approx 9$, that is for windows of about 13,000 consecutive lengths.

**Corollary 26.7.** Let $D_K = \sup_I |\nu_K(I) - |I||$ over intervals $I \subset [0,1)$.

- (a) $\dfrac{1}{X} \sum_{K \le X} D_K \ll X^{-0.06}$. In particular $D_K \to 0$ along a set of $K$ of density one, and the same holds for the addresses $r/2^K$ of the ballot residues, which differ from $u$ by at most $K/(3 \cdot 2^K)$.
- (b) For every $1 \le j < K$: $\ \Big| \dfrac{W(K - j,\, j)}{|S_K|} - 2^{-j} \Big| \le D_K + \dfrac{K}{3 \cdot 2^K}$.

*Proof.* (a) Erdős–Turán: $D_K \le 6/(H+1) + \tfrac4\pi \sum_{h \le H} |\hat\nu_K(h)|/h$. Average over $K \le X$, use Cauchy–Schwarz and Theorem 26.6 in the form $\tfrac1X \sum_K |\hat\nu_K(h)|^2 \le 3^{e(h)} (s/X + 2A(s))$, and $\sum_{h \le H} 3^{e(h)/2}/h \le (1 + \ln H) \sum_{e \ge 0} 3^{-e/2}$. Take $H = X^{0.06}$. (b) is Theorem 26.2 with $K$ in place of $K'$. $\qquad\blacksquare$

**What this says.** For every fixed $j$ and for $K$ in a set of density one, among the $|S_K|$ ballot residues modulo $2^K$ the proportion lying below $2^{K-j}$ is $2^{-j} + o(1)$. Those are the integers of at most $K - j$ bits whose ballot path has run $j$ steps past their bit length. The $o(1)$ is not uniform in $j$; the argument allows $j \le (0.06 - \varepsilon) \log_2 K$. The trivial bound, the only one we know of for this count, is that the proportion is at most 1.

**How weak it is.** The window form is below 1 from $s = 9$ ($A(9) = 0.991$, windows of 13,122 lengths), and the Cesàro form from $X \approx 10^7$. The explicit bound on the mean discrepancy in Corollary 26.7 falls below 1 at $X \approx 3 \cdot 10^{17}$, below $\tfrac12$ at $X \approx 4 \cdot 10^{24}$ and below $0.1$ at $X \approx 3 \cdot 10^{39}$. No computation can reach that range, so the corollary is a statement about the limit.

**What it does not say.**

- It holds on average over the length, not for every length, so it gives no bound on $E(X)$ at a given $X$.
- Against the trivial $E(2^K) \le |S_K| + K^{14.3}$ it gives, for $K$ in a set of density one, $E(2^K) \le (2^{-j} + o(1))\, |S_{K+j}| + (K+j)^{14.3}$. That is smaller by the factor $|S_{K+j}|/(2^j |S_K|)$, which is at most a constant times $2^{-\eta j}$ by Corollary 26.12(c).
- The rate is far from the truth (Section 6).
- The only source of cancellation is the first $s \approx \log_3 K$ letters of the word. The suffix sums $\Psi_\alpha$ are bounded trivially, and the average over $K$ replaces a bound on $\Phi_{s,\alpha}$ at a single frequency.

### 5.4 No square-root bound uniform in the frequency

One might hope to remove the average over $K$ by bounding $\sup_\xi |\Phi_{s,\alpha}(\xi)|$ over all units $\xi$, which is the form of Tao's Proposition 1.17 for his measure. For ballot classes that supremum is of order 1 at every size computed, far above the square-root level.

By 26.1, $x(p)/3^{\alpha} = (r(p) + c_p)/2^s$ with $c_p = C_p/3^{\alpha} \in [\tfrac13, \tfrac\alpha3]$, so for the frequency $\xi = c\, 2^{s-j}$,

$$e\Big(\frac{\xi\, x(p)}{3^{\alpha}}\Big) = e\Big(\frac{c\, r(p)}{2^j}\Big)\, e\Big(\frac{c\, c_p}{2^j}\Big).$$

Such a frequency reads the lowest $j$ binary digits of $r(p)$, that is the first $j$ letters of the word, which are far from equidistributed on ballot words (every ballot word of length $\ge 2$ starts with two odd steps, so $r \equiv 3 \bmod 4$). At $\xi = 2^{s-2}$ this gives $|\Phi_{s,\alpha}| = |\sum_p e(c_p/4)|$.

| $s$ | $\alpha$ | $|B(s,\alpha)|$ | $\sup_{\xi\ \mathrm{unit}} |\Phi_{s,\alpha}(\xi)|/|B(s,\alpha)|$ | attained at |
| :--- | :--- | ---: | ---: | :--- |
| 11 | 8 | 55 | 0.940 | $\pm 2^{9}$ |
| 14 | 10 | 303 | 0.897 | $\pm 2^{12}$ |
| 17 | 12 | 1,691 | 0.855 | $\pm 2^{15}$ |
| 20 | 14 | 9,592 | 0.817 | $\pm 2^{18}$ |
| 23 | 15 | 51,033 | 0.758 | $\pm 2^{21}$ |

(Computed by a full transform on $\mathbb{Z}/3^{\alpha}$; in every class examined the maximum is at $\pm 2^{s-2}$, and the root mean square over units is $|B|^{-1/2}$ to three digits.) The values fall slowly with $s$ (from 0.94 to 0.76) while $|B|^{-1/2}$ falls from 0.13 to 0.004. Whether they tend to 0 is not decided here; the numbers $c_p$ are sums of inverse margins along the path and have a non-degenerate spread, so a positive limit is the natural guess. So the prefix sums are small at almost every unit frequency and large at the frequencies $c\, 2^{s-j}$ with $c$ and $j$ small. These play the role of Tao's "black" points in this setting.

For the frequency that actually occurs, $\xi = h\, 2^{-(K-s)} \bmod 3^{\alpha}$, being of that form means $3^{\alpha} \mid c\, 2^{K-j} - h$ with $c, j$ small. So the bound for every $K$ is a statement about how close $h\, 2^{-m}$ can be, 3-adically, to a small integer, along the whole path. Lower bounds for linear forms in 3-adic logarithms control only the extreme case; they do not give the density of near-coincidences that a proof would need.

### 5.5 The symmetric form of the gluing

Theorem 26.5 treats the two halves of the word differently. They are in fact on the same footing.

**Theorem 26.5′.** With the notation of Theorem 26.5,

$$u(pv) \equiv \frac{\{x(p)\, 2^{-L}\}_{3^\alpha}}{3^{\alpha}} + \frac{\{r(v)\, 3^{-\alpha}\}_{2^L}}{2^{L}} + \frac{C_v}{2^L\, 3^{\alpha + a(v)}} \pmod 1,$$

where $3^{-\alpha}$ is the inverse modulo $2^L$. If $pv$ is ballot the last term lies in $[0, K/(3 \cdot 2^K)]$.

*Proof.* $y = T^s(r(pv))$ satisfies $y \equiv x(p) \pmod{3^\alpha}$ and $y \equiv r(v) \pmod{2^L}$, so by the Chinese remainder theorem $y/(2^L 3^\alpha) \equiv \{x(p) 2^{-L}\}_{3^\alpha}/3^\alpha + \{r(v) 3^{-\alpha}\}_{2^L}/2^L \pmod 1$. Identity 26.1(a) holds for any integer whose next $L$ parities are $v$: $2^L x(pv) - 3^{a(v)} y = C_v$. Divide by $2^L 3^{\alpha + a(v)}$. If $pv$ is ballot then $2^{k_i(v)} < 3^{\alpha + i}/2^s$ for each odd step of $v$, so $C_v/3^{a(v)} < a(v)\, 3^{\alpha - 1}/2^s$. $\qquad\blacksquare$

So the address of a ballot word is, up to $K/2^K$, **a 3-adic function of its past plus a 2-adic function of its future**, and the suffix sum in (5.1) is

$$\Psi_\alpha = \sum_{v \in V(s,\alpha;L)} e\Big(\frac{h\, 3^{-\alpha}\, r(v)}{2^L}\Big) + O\Big(\frac{|h| K}{2^K}\Big) |V(s,\alpha;L)| :$$

the Fourier transform of the set of residues modulo $2^L$ that continue the ballot path from the state $(s, \alpha)$, at the 2-adic frequency $h\, 3^{-\alpha}$. Theorem 26.6 bounds this factor by 1. The lifting argument of the next section, repeated for the residues that continue from the state $(s, \alpha)$, shows that for odd $h$ it is at most the number of those paths that die at the last step, up to $O(|h| K/2^K)$.

### 5.6 What holds at every length

Write $\mathrm{Low}_K = \{r \in S_K : 3^{a} < 2^{K+1}\}$, the residues that die at step $K+1$ unless that step is odd; it is the whole class $B(K, \alpha)$ with $2^K < 3^\alpha < 2^{K+1}$, and it is empty when no power of 3 lies in that interval. Let $\hat\mu_K(l) = |S_K|^{-1} \sum_{r \in S_K} e(l r/2^K)$ and

$$\delta_K = \frac{|\mathrm{Low}_{K-1}|}{|S_K|} = \frac{2 |S_{K-1}|}{|S_K|} - 1, \qquad T_K = \sum_{r \in \mathrm{Low}_K} (-1)^{x(r)} .$$

**Proposition 26.8 (every $K \ge 2$; no averaging).**

- (a) For odd $l$: $\ \hat\mu_K(l) = -\dfrac{1}{|S_K|} \displaystyle\sum_{r \in \mathrm{Low}_{K-1}} (-1)^{x(r)}\, e\Big(\dfrac{l r}{2^K}\Big)$, so $|\hat\mu_K(l)| \le \delta_K$. If no power of 3 lies in $(2^{K-1}, 2^K)$, then $\hat\mu_K(l) = 0$ for every odd $l$.
- (b) For $l = 2^m l'$ with $l'$ odd and $m \le K - 2$: $\ |\hat\mu_K(l)| \le \dfrac{2^{m+1} |S_{K-m-1}|}{|S_K|} - 1$, the fraction of the $2^{m+1}$-fold lifts of $S_{K-m-1}$ that have died by time $K$.
- (c) $W(K, 1) = \tfrac12 \big(|S_{K+1}| - T_K\big)$ exactly. The one-step coin model at length $K$ is the statement that the next parity is balanced over the lowest class.
- (d) For every $j \ge 1$: $\ \big|W(K, j) - 2^{-j} |S_{K+j}|\big| \le \#\{w \in B(K) : 3^{a} < 2^{K+j}\}$.

*Proof.* (a), (b): Theorem 26.3 with $K - 1$ in place of $K$ gives, for odd $l$, $M_K(l) = -\sum_{\mathrm{Low}_{K-1}} (-1)^{l x(r)} e(lr/2^K)$, and for even $l$, $M_K(l) = 2 M_{K-1}(l/2) - (\text{a sum of } |\mathrm{Low}_{K-1}| \text{ unit terms})$. Iterating, $|M_K(2^m l')| \le \sum_{i=0}^{m} 2^i |\mathrm{Low}_{K-1-i}|$, and $|\mathrm{Low}_{t}| = 2|S_t| - |S_{t+1}|$ makes the sum telescope to $2^{m+1} |S_{K-m-1}| - |S_K|$. (c): $r \in S_K$ fails to continue as itself exactly when $r \in \mathrm{Low}_K$ and $x(r)$ is even, so $W(K,1) = |S_K| - \#\{\text{even}\}$, and $|S_{K+1}| = 2|S_K| - |\mathrm{Low}_K|$. (d): $|S_{K+j}| = \sum_{w \in B(K)} |V(K, a; j)|$ and $W(K,j) = \sum_{w \in B(K)} \mathbf{1}[\text{the next } j \text{ parities of } r(w) \text{ lie in } V(K,a;j)]$. When $3^a > 2^{K+j}$ every continuation survives, $|V| = 2^j$, and the two summands agree; otherwise they differ by at most 1. $\qquad\blacksquare$

Computed from the exact counts $|S_K|$ (dynamic programme, $K \le 3000$): $\delta_K = 0$ for 37% of the lengths (the proportion $1 - 1/\log_2 3$ of intervals $(2^{K-1}, 2^K)$ with no power of 3), its mean is $0.038$ (compare $2^\eta - 1 = 0.0353$), and its maximum is $0.141$ on $45 \le K \le 200$, $0.095$ on $200 \le K \le 1000$ and $0.083$ on $1000 \le K \le 3000$. The bound in (b) has mean $0.079$ for $m = 1$, $0.35$ for $m = 7$ and passes 1 at $m \approx 19 \approx 1/\eta$. Parts (a), (b) were checked against the enumerated sets for $K \le 20$, $l \le 64$ (largest ratio of the two sides $0.92$ for $5 \le K \le 20$; equality occurs at $K \le 4$), and (c) for $K \le 19$.

**Reading.**

- Every Fourier coefficient of the ballot set at an odd frequency is at most $\delta_K$, at every length, for a trivial reason: lifting doubles the set and only the deaths break the symmetry. This is a constant, not a decay. $\delta_K \le 0.141$ for $45 \le K \le 3000$ (computed), but $\delta_K = 1, 0.5, 0.37$ at $K = 2, 5, 8$, and no bound below 1 for all $K$ is proved.
- Part (d) is informative only for small $j$. Its error term is the fraction of words with margin below $2^j$, not the death fraction: relative to the main term $2^{-j}|S_{K+j}|$ it is $0.08$–$0.16$ at $j = 1$, $0.29$–$0.65$ at $j = 3$ to $5$, and above 1 from $j = 8$ or $9$ at $K = 500$ to $1000$ (second referee's computation). So the every-length question is already open at $j \approx 6$.
- **At odd frequencies, the Fourier coefficient at length $K$ is exactly a parity-twisted sum over the lowest class**, $\sum_{r \in \mathrm{Low}_{K-1}} (-1)^{x(r)} e(lr/2^K)$. In words: among the integers about to touch the boundary, is the parity of the next step independent of the address? Equidistribution at all frequencies is equivalent to cancellation in these twisted sums together with the untwisted lowest-class sums at the frequencies $2^\sigma l'$ that appear when Theorem 26.3 is iterated (Corollary 26.10 below). By the gluing, each is a Fourier sum of Syracuse residues over a single class $B(t, \alpha)$ at a single 3-adic frequency.

### 5.7 The arithmetic that a proof for every length would need

By Theorem 26.1(c), for a word with odd steps at positions $k_0 < \dots < k_{a-1}$,

$$e\Big(\frac{h\, x(w)}{3^a}\Big) = \prod_{k=1}^{a} e\Big(\frac{h\, 2^{-B_k}}{3^{k}}\Big), \qquad B_k = K - k_{k-1},$$

where $2^{-B}$ is the inverse modulo $3^k$: the $k$-th odd step contributes a phase that depends on its distance $B_k$ from the end of the word. Moving that odd step one position later multiplies the term by $e(h\, 2^{-B_k}/3^k)$. So the sum over words has cancellation from the $k$-th odd step unless

$$\Big\| \frac{h\, 2^{-B}}{3^{k}} \Big\|_{\mathbb{R}/\mathbb{Z}} \ \text{is small}$$

(a *near-coincidence* at $(k, B)$; these are the black points of Tao's Section 7, and a near-coincidence of size $2^{-c}$ blocks the cancellation on a triangle of about $c^2$ neighbouring points). A ballot path visits $(k, B)$ with $B \approx K - k \log_2 3$, to within about $\sqrt K$.

- **For $k \le \log_3 K$** the near-coincidences are periodic in $K$ and explicit. Theorem 26.6 uses exactly these columns, and the average over $K$ is the average over the period.
- **For larger $k$** nothing is known beyond lower bounds for linear forms in logarithms, which exclude only near-coincidences of almost maximal size ($\| \cdot \| \le 3^{-k(1 - c/\log k)}$).
- **Measured in a narrow band** ($h = 1$, all $(k, B)$ with $3 \le k \le K/\log_2 3$ and $B$ within 60 to 150 above the ballot boundary; this lab):

| $K$ | points | largest near-coincidence | random expectation $\approx 1/\text{points}$ |
| :--- | ---: | ---: | ---: |
| 500 | 18,028 | $2^{-16.0}$ | $2^{-14.1}$ |
| 1500 | 92,307 | $2^{-17.9}$ | $2^{-16.5}$ |
| 3000 | 278,469 | $2^{-19.3}$ | $2^{-18.1}$ |

(The lab asserts the first two rows; the third is from a single scratch run.)

- **Measured in the full window of Statement T below** (second referee's scan, every $(k,B)$ in the window for $64 \le K \le 2000$, about $1.5$ million points per $h$): the least $C$ for which $T(K, C, h)$ holds is, at worst over $K$,

| $h$ | 1 | 5 | 7 | 11 | 13 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| worst $C$ | 2.09 | 1.89 | 1.90 | 1.85 | 2.02 |
| median $C$ | 1.66 | 1.71 | 1.68 | 1.64 | 1.62 |

No structural failure was found beyond the two excluded in the statement. A random model puts about $K^{1-C}$ points of the window below $K^{-C}$, so $T$ should hold for all large $K$ when $C > 2$ and fail infinitely often when $C \le 2$; the scan agrees. In the region that matters, the near-coincidences are as small as chance allows: size $O(\log K)$, against the size $\sqrt K$ that could trap a path.

**Statement $T(K, C, h)$**, for $h$ coprime to 6. *$\ \| h\, 2^{-B}/3^k \| \ge K^{-C}$ for all integers $1 \le k \le K$ and $B \ge 1$ with $|B - (K - k \log_2 3)| \le K^{2/3}$.*

The restrictions are necessary: for $B \le 0$ the residue is the small integer $h 2^{|B|}$, and an even $h$ only shifts $B$. Two ranges are automatic: if $3^k \le K^C$ the residue is a unit modulo $3^k$, so the norm is at least $3^{-k}$; and if $2^B \le K^{C}/2$ the norm is at least about $2^{-B}$, because $2^{-B} \bmod 3^k = (1 + t' 3^k)/2^B$ with $t'$ odd.

This is a statement about the binary digits of $3^{-k}$ in $\mathbb{Z}_2$ (equivalently, about how small $2^{-B} \bmod 3^k$ can be for $B$ far below the period), of the same family as Mahler's problem on powers of $3/2$, and it is open. It is the precise form of "arithmetic input on the black triangles" from Section 7. It is expected only for $C > 2$, and is false for most $K$ when $C \lesssim 1.6$. The next section proves that it is sufficient.

### 5.8 Statement T implies decay at every length

For a class with $3^\alpha > 2^t$ and an element $\xi$ of $\mathbb{Z}/3^\alpha$ write $F_{t,\alpha}(\xi) = \sum_{w \in B(t,\alpha)} e(\xi\, x(w)/3^\alpha)$, and $c_i = \lfloor i \log_2 3 \rfloor$.

**Lemma 26.D (structure of a class).**

- (a) $B(t, \alpha)$ is the set of sequences $0 = k_0 < k_1 < \dots < k_{\alpha - 1} \le t - 1$ with $k_i \le c_i$ for $1 \le i \le \alpha - 1$.
- (b) $e(\xi\, x(w)/3^\alpha) = \prod_{i=0}^{\alpha-1} e(\varphi_i(k_i))$ with $\varphi_i(j) = \xi\, 2^{j - t}/3^{i+1} \bmod 1$, and $\varphi_i(j+1) \equiv 2 \varphi_i(j)$.
- (c) Fix the even-indexed positions $E = (k_0, k_2, \dots)$. The odd-indexed positions then range **independently**, $k_i$ over the interval $I_i(E) = \{j : k_{i-1} < j \le \min(k_{i+1} - 1,\, c_i)\}$ (with $k_\alpha := t$).

*Proof.* (a) Between two odd steps the margin $3^{a_\tau}/2^\tau$ decreases, so the ballot condition has to be checked only at $\tau = k_{i}$, where it reads $3^{i} > 2^{k_i}$, and at $\tau = t$, where it reads $3^\alpha > 2^t$. (b) Reduce 26.1(a) modulo $3^\alpha$: $x \equiv 2^{-t} C_w = \sum_i 3^{\alpha - 1 - i} 2^{k_i - t}$. (c) The constraints in (a) are the ordering and one upper bound per index. $\qquad\blacksquare$

**Lemma 26.E (alternating freeze).** With $\rho_i(w) = |I_i|^{-1} \big| \sum_{j \in I_i} e(\varphi_i(j)) \big|$, which depends only on $E(w)$,

$$\frac{|F_{t,\alpha}(\xi)|}{|B(t,\alpha)|} \le \mathbb{E}\Big[ \prod_{i\ \mathrm{odd}} \rho_i(w) \Big] \quad (w \text{ uniform on } B(t,\alpha)), \qquad \rho_i \le 1 - \frac{8 \varepsilon^2}{|I_i|} \ \text{ if } j, j+1 \in I_i \text{ and } \|\varphi_i(j)\| \ge \varepsilon .$$

*Proof.* By 26.D, $F = \sum_E (\text{unimodular}) \prod_{i\ \mathrm{odd}} \sum_{j \in I_i} e(\varphi_i(j))$ and the number of words with a given $E$ is $\prod |I_i|$. For the second claim, $\varphi_i(j+1) - \varphi_i(j) \equiv \varphi_i(j)$, so the two terms sum to at most $|1 + e(\varphi_i(j))| = 2|\cos \pi \varphi_i(j)| \le 2 - 8 \|\varphi_i(j)\|^2$. $\qquad\blacksquare$

**Lemma 26.F (runs).** Let $0 < \varepsilon < \tfrac14$ and call $j$ *black* in column $i$ if $\|\varphi_i(j)\| < \varepsilon$, *white* otherwise. On an interval of $j$ where $\|\varphi_i(j)\| \ge \delta$: every run of black points has length at most $m = \lceil \log_2(\varepsilon/\delta) \rceil$, and is followed by at least $g = \lfloor \log_2 (1/4\varepsilon) \rfloor$ white points (or by the end of the interval). Hence any $m + g$ consecutive points of the interval contain at least $g$ white ones, if points outside the interval are counted as white.

*Proof.* If $\|\varphi\| < \tfrac14$ then $\|2\varphi\| = 2\|\varphi\|$. Along a black run the norm doubles at each step, starting from at least $\delta$ and staying below $\varepsilon$. The first white point after it has norm $v \in [\varepsilon, 2\varepsilon)$, and the point $r$ steps later has norm $2^r v \ge \varepsilon$ as long as $2^{r-1} v < \tfrac14$, which holds for $r \le \log_2(1/8\varepsilon)$. $\qquad\blacksquare$

**Theorem 26.9 (conditional).** For every $C \ge 1$ and $A \ge 1$ there is $K_0(C, A)$ such that the following holds for $K \ge K_0$. Let $h = 3^e h'$ with $h'$ coprime to 6 and $3^e \le K^A$, and assume $T(K, C, h')$. Let $t$, $s$, $\alpha$ be integers with $K - \sqrt K \le t \le K$, $|s| \le \sqrt K$ and $0 < \alpha \log_2 3 - t < 3$. Then

$$\big| F_{t,\alpha}(h\, 2^{s}) \big| \le |B(t,\alpha)|\, \exp\big(-K^{1/4}\big).$$

*Proof.* Put $\theta = \alpha/t$, $\varepsilon = K^{-1/4}$, and let $P$ be the law of an infinite sequence of independent letters, each odd with probability $\theta$; its odd steps are at positions $k_0 < k_1 < \dots$ with independent gaps $g_i = k_i - k_{i-1}$, $P(g_i = n) = \theta (1-\theta)^{n-1}$.

*Step 0 (change of measure).* Under $P$ every word of length $t$ with $\alpha$ ones has the same probability, so the uniform law on $B(t,\alpha)$ is $P$ conditioned on the event $\mathcal{B}$ that the first $t$ letters form a word of $B(t,\alpha)$. By Lemma 26.C and because $\alpha$ is a mode of the binomial law, $P(\mathcal{B}) \ge \binom{t}{\alpha} \theta^\alpha (1-\theta)^{t-\alpha}/t \ge 1/(t(t+1))$. Hence for every event $A$: $\ P(A \mid \mathcal{B}) \le K(K+1)\, P(A \cap \mathcal{B})$.

*Step 1 (the white set).* In column $i \ge e$ the phase is $\varphi_i(j) = h' 2^{-B}/3^{k}$ with $k = i + 1 - e$ and $B = t - j - s$. Let $J_i$ be the interval of integers $j$ with $|j - i \log_2 3| \le \tfrac12 K^{2/3}$ and $j \le t - \sqrt K - 1$. For $j \in J_i$ we have $B \ge 1$ and $|B - (K - k \log_2 3)| \le \tfrac12 K^{2/3} + 2\sqrt K + (e+1) \log_2 3 \le K^{2/3}$ (here $e \le A \log_3 K$), so $T$ gives $\|\varphi_i(j)\| \ge K^{-C}$ on $J_i$. By Lemma 26.F with $\delta = K^{-C}$: declaring the points outside $J_i$ white, any $m + g$ consecutive integers contain at least $g$ points that are white in column $i$, where $m \le (C - \tfrac14) \log_2 K + 1$ and $g \ge \tfrac14 \log_2 K - 3$.

Let $\Omega$ be the event that $|k_i - i \log_2 3| \le \tfrac12 K^{2/3} - 4$ for all $i < \alpha$. Since $|i/\theta - i \log_2 3| \le |t - \alpha \log_2 3| < 3$, Hoeffding's inequality for the number of odd letters among the first $n \le 2K$ gives $P(\Omega^c) \le 2K \exp(-K^{1/3}/12)$. For a word of the class, $k_{i-1} \le t - 1 - (\alpha - i)$ because positions increase. So on $\mathcal{B} \cap \Omega$, for every index $i \le \alpha - 2\sqrt K$ the points $k_{i-1} + 1$ and $k_{i-1} + 2$ lie in $J_i$, and a declared white point among them is genuinely white.

*Step 2 (the path meets many white pairs).* Let $D = (m+g)^2$. For an odd index $D + e < i \le \alpha - 2\sqrt K$ let $Y_i = 1$ if $k_{i-1} + 1$ is white in column $i$ in the declared sense of Step 1 and $g_i + g_{i+1} \ge 3$. Given $k_0$ and the gaps up to index $i - 1 - D$ (under $P$ the position $k_0$ of the first odd letter is random), $k_{i-1}$ is a fixed integer plus a sum $S_D$ of $D$ independent gaps, and $P(S_D = n) = \tfrac{D}{n} P(\mathrm{Bin}(n, \theta) = D) \ge c_0/\sqrt D$ for $|n - D/\theta| \le \sqrt D$, with $c_0 > 0$ absolute for $\theta \in [0.6, 0.66]$ and $D \ge D_0$ (de Moivre–Laplace). The window $|n - D/\theta| \le \sqrt D$ contains two disjoint blocks of $m + g$ consecutive integers, hence at least $2g$ values for which $k_{i-1} + 1$ is white. The gaps $g_i, g_{i+1}$ are independent of all this and $P(g_i + g_{i+1} \ge 3) = 1 - \theta^2$. So

$$P\big(Y_i = 1 \mid k_0, g_1, \dots, g_{i-1-D}\big) \ge \frac{2 c_0 (1 - \theta^2)\, g}{m + g} =: p \ge \frac{c_1}{C} .$$

Take odd indices $i_1 < i_2 < \dots$ in that range, spaced by $D + 4$ or $D + 5$ (whichever is even); there are $n \ge K/(4 C^2 \log_2^2 K)$ of them, and $Y_{i_r}$ is determined by the gaps up to $i_r + 1 \le i_{r+1} - 1 - D$. By the tower property $P(Y_{i_r} = 1 \mid Y_{i_1}, \dots, Y_{i_{r-1}}) \ge p$, and a sum of indicators with that property is stochastically above a binomial, so $N_1 := \sum_r Y_{i_r} \ge pn/2$ except on an event of probability $\exp(-pn/8)$.

*Step 3 (the barrier is rarely touched).* Let $Z$ be the number of indices $i < \alpha - 2$ with $k_i = c_i$, and $\tau_1 < \tau_2 < \dots$ the positions of these visits. Since $\log_2 3 < 2$ we have $c_{i+1} \le c_i + 2$, so if the two letters after a visit are both even then $k_{i+1} \ge c_i + 3 > c_{i+1}$ and the word is not ballot. Let $G_r$ be the event that the two letters after $\tau_r$ are not both even, and $H_r = G_r \cap \{\tau_{r+1} < \infty\}$. Each $\tau_r$ is a stopping time for the letters, $P(G_r \mid \mathcal{F}_{\tau_r}) = 1 - (1-\theta)^2$, and $H_{r}$ is $\mathcal{F}_{\tau_{r+1}}$-measurable (the only overlap is $\tau_{r+1} = \tau_r + 1$, and then the first of the two letters is odd, so $G_r$ holds). By induction $P(H_1 \cap \dots \cap H_{z-1} \cap G_z) \le (1 - (1-\theta)^2)^z$, so $P(\mathcal{B} \cap \{Z \ge z\}) \le (1 - (1-\theta)^2)^{z} \le 0.87^{z}$, using $\theta \le \log_3 2 + 3/t < 0.639$.

*Step 4 (white pairs lie in the free intervals).* Let $w \in \mathcal{B} \cap \Omega$ and $Y_i(w) = 1$. If $k_{i-1} + 2 \le c_i$, then $j = k_{i-1} + 1$ and $j + 1$ both lie in $I_i$ (because $k_{i+1} \ge k_{i-1} + 3$), $j$ is white, and Lemma 26.E gives $\rho_i \le \exp(-8\varepsilon^2/|I_i|)$. If $k_{i-1} + 2 > c_i$ then $k_{i-1} \ge c_i - 1 \ge c_{i-1}$, a visit to the barrier. So the number $N$ of good indices is at least $N_1 - Z$, and by Cauchy–Schwarz with $\sum_{i\ \mathrm{odd}} |I_i| \le t \le 2K$,

$$\prod_{i\ \mathrm{odd}} \rho_i \le \exp\Big(-8\varepsilon^2 \sum_{\mathrm{good}} \frac{1}{|I_i|}\Big) \le \exp\Big(-\frac{4 \varepsilon^2 N^2}{K}\Big).$$

*Step 5.* On the event $\{N_1 \ge pn/2\} \cap \{Z \le pn/4\} \cap \Omega$ we get $N \ge pn/4 \ge c_2 K/(C^3 \log_2^2 K)$ and the product is at most $\exp(-c_3 K^{1/2}/(C^6 \log_2^4 K))$. By Step 0 the complement has conditional probability at most $K(K+1)\big[\exp(-pn/8) + 0.87^{pn/4} + 2K \exp(-K^{1/3}/12)\big]$. Lemma 26.E and $\rho_i \le 1$ give the theorem for $K \ge K_0(C, A)$. $\qquad\blacksquare$

*Remarks.* (i) $K_0$ is astronomically large: the Hoeffding term alone needs $K > 2 \cdot 10^{13}$, and the main term needs $K^{1/4} \gg C^6 \log^4 K$. The theorem is asymptotic. (ii) The hypothesis is stronger than the proof needs: if $T$ fails in at most $K/(8 C^2 \log_2^2 K)$ columns, the indices $i_r$ in those columns can be dropped from Step 2 and the rest is unchanged. (iii) With $\|\cdot\| \ge \exp(-K^\beta)$ in place of $K^{-C}$ the same argument gives superpolynomial decay for $\beta < \tfrac1{12}$ (second referee's count of exponents).

**Corollary 26.10 (conditional).** Suppose that for some $C$ and every $A$, $T(K, C, h)$ holds for all large $K$ and all $1 \le h \le K^A$ coprime to 6. Then for every $A$ and all large $K$:

- (a) $|\hat\mu_K(l)| \le \exp(-K^{1/5})$ for $1 \le l \le K^A$;
- (b) $D_K \ll_A K^{-A}$, and $W(K - j, j) = (2^{-j} + O_A(K^{-A}))\, |S_K|$: the first-order coin model at **every** length, meaningful for $j \le (A - 1) \log_2 K$;
- (c) $E(X) \ll_A X^{1-\eta} (\log X)^{-A}$.

*Proof.* (a) Write $l = 2^{\mu} l'$ with $l'$ odd (so $l' = 3^e h'$ with $h'$ coprime to 6), $\mu \le A \log_2 K$. Iterating Theorem 26.3 as in Proposition 26.8,
$M_K(l) = 2^{\mu} M_{K-\mu}(l') - \sum_{i=0}^{\mu - 1} 2^i \sum_{r \in \mathrm{Low}_{K-1-i}} e(2^{\mu - i - 1} l'\, r/2^{K-1-i})$ and $M_{K-\mu}(l') = -\sum_{r \in \mathrm{Low}_{K-\mu-1}} (-1)^{x(r)} e(l' r/2^{K-\mu})$. Each $\mathrm{Low}_t$ is a class $B(t, \alpha)$ with $0 < \alpha \log_2 3 - t < 1$. By 26.1(d), $r/2^t = x/3^\alpha - c_w/2^t$ with $c_w \le \alpha/3$, and $(-1)^x e(l' x/(2 \cdot 3^\alpha)) = e(l' 2^{-1} x/3^\alpha)$ for odd $l'$. So every inner sum is $F_{t,\alpha}(l' 2^{\sigma})$ with $-1 \le \sigma \le \mu$, up to a relative error $O(K^{A+1} 2^{-t})$. Theorem 26.9 bounds each by $|\mathrm{Low}_t| \exp(-K^{1/4})$, and $\sum_{i \le \mu} 2^i |\mathrm{Low}_{K-1-i}| = 2^{\mu+1}|S_{K-\mu-1}| - |S_K| \le 2^{\mu + 1} |S_K|$. (b) Erdős–Turán with $H = K^A$, and $W(K-j, j) = |S_K|\, \mu_K([0, 2^{-j}))$ by definition. (c) Theorem 26.4, second statement; $\hat\nu_K(h)$ and $\hat\mu_K(h)$ differ by $O(hK/2^K)$. $\qquad\blacksquare$

**What this is.** A reduction of the averaged Global Carry at every length to one Diophantine statement about $2^{-B} \bmod 3^k$. Tao's method fails at the critical drift because a path can be trapped in a large triangle (Section 7); $T$ says there are none, and then a short argument works. The argument is close to Tao's: the alternating freeze is his pairing device, made exact here by the product structure of a ballot class, and the renewal step is replaced by arithmetic input.

**What this is not.**

- $T$ is not proved and is not expected to be within reach: the known lower bounds are exponentially weaker.
- The gain over what is known is modest. By Corollary 26.12 below, $|S_K| \asymp 2^{(1-\eta)K} K^{-3/2}$ and $E(X) \ll X^{1-\eta} (\log X)^{-3/2}$ hold unconditionally; the conditional gain is $(\log X)^{-A}$ for every $A$ against $(\log X)^{-3/2}$.
- The corollary concerns the count of exceptional integers, not any single integer.
- The exact parts (Lemmas 26.D, 26.E, 26.F) are checked numerically by this lab and independently by the second referee. The probabilistic Steps 2–5 are not something a computation at this size can test; they rest on the written proof and one referee's reading.

### 5.9 The exact size of the ballot set

Let $N_n = \#\{w \in \{0,1\}^n : 3^{|w|} > 2^n\} = \sum_{\alpha > n \log_3 2} \binom{n}{\alpha}$: the words whose **endpoint** is above the line, with no condition on the path.

**Theorem 26.11 (exact).** With $|S_0| = 1$,

$$\sum_{K \ge 0} |S_K|\, z^K = \exp\Big( \sum_{n \ge 1} \frac{N_n}{n}\, z^n \Big), \qquad\text{equivalently}\qquad K\, |S_K| = \sum_{k=1}^{K} N_k\, |S_{K-k}| \quad (K \ge 1).$$

*Proof.* Give the letter 1 the weight $\log 3 - \log 2$ and the letter 0 the weight $-\log 2$, and for a word $u$ of length $n$ let $\Sigma_j(u)$ be the sum of its first $j$ weights ($\Sigma_0 = 0$). A word is ballot iff $\Sigma_t > 0$ for $1 \le t \le n$. Call $j \ge 1$ a *record* of $u$ if $\Sigma_j > \Sigma_i$ for all $0 \le i < j$; let $L_n$ be the set of words of length $n$ for which $n$ is a record, and $\rho(u)$ the number of records of $u \in L_n$.

*Step 1 (reversal).* For the reversed word $\bar u$, $\Sigma_j(\bar u) = \Sigma_n(u) - \Sigma_{n-j}(u)$, so $n$ is a record of $\bar u$ iff $\Sigma_t(u) > 0$ for $1 \le t \le n$. Hence $|S_n| = |L_n|$.

*Step 2 (cutting at records).* Let $f_m$ be the number of words of length $m \ge 1$ with $\Sigma_j \le 0$ for $0 < j < m$ and $\Sigma_m > 0$, and $F(z) = \sum_m f_m z^m$. Between two consecutive records the partial sums stay at or below the earlier record value, and each record exceeds the one before; so cutting $u \in L_n$ at its records writes it as a concatenation of $\rho(u)$ words counted by $f$, and conversely the records of such a concatenation are exactly the junctions. Hence $\#\{u \in L_n : \rho(u) = r\} = [z^n] F^r$, and as formal power series
$$\sum_{n \ge 0} |L_n| z^n = \frac{1}{1 - F}, \qquad \sum_{n \ge 1} \Big( \sum_{u \in L_n} \frac{1}{\rho(u)} \Big) z^n = \sum_{r \ge 1} \frac{F^r}{r} = \log \frac{1}{1 - F}.$$

*Step 3 (cyclic lemma): $\sum_{u \in L_n} 1/\rho(u) = N_n/n$.* Fix $w$ of length $n$ with $\Sigma_n(w) > 0$ and extend it periodically, so that $\Sigma_{t+n} = \Sigma_t + \Sigma_n(w) > \Sigma_t$. Let $R$ be the set of records of the infinite word.

- (i) For $t \ge n$: $t \in R \iff t + n \in R$. If $t + n \in R$ and $i < t$ then $\Sigma_t - \Sigma_i = \Sigma_{t+n} - \Sigma_{i+n} > 0$. If $t \in R$: for $n \le i < t + n$, $\Sigma_{t+n} - \Sigma_i = \Sigma_t - \Sigma_{i-n} > 0$; for $i < n$, $\Sigma_i < \Sigma_t < \Sigma_{t+n}$. So every window $[m, m+n)$ with $m \ge n$ contains the same number $r(w)$ of records, and $r(w) \ge 1$ because $\Sigma_t \to \infty$.
- (ii) For $0 \le i < n$ let $w^{(i)} = w_{i+1} \cdots w_{i+n}$. Since $\Sigma_j(w^{(i)}) = \Sigma_{i+j} - \Sigma_i$, the index $j$ is a record of $w^{(i)}$ iff $\Sigma_{i+j} > \Sigma_s$ for $i \le s < i + j$. For $j = n$ the remaining $s < i$ are automatic ($\Sigma_s < \Sigma_{s+n}$ and $i \le s + n < i + n$), so $w^{(i)} \in L_n \iff i + n \in R$. If $i + n \in R$, then every $s < i + n$ has $\Sigma_s < \Sigma_{i+n}$, so adding $\Sigma_n(w)$ shows that $j$ is a record of $w^{(i)}$ iff $i + n + j \in R$. Hence exactly $r(w)$ of the $n$ rotations lie in $L_n$, and each of them has exactly $r(w)$ records.
- (iii) Count the pairs $(w, i)$ with $\Sigma_n(w) > 0$, $0 \le i < n$, $w^{(i)} \in L_n$, each with weight $1/r(w)$. Summing over $w$ first gives $N_n$ by (ii). Summing over $u = w^{(i)}$ first: each $u \in L_n$ arises from exactly one $w$ for each $i$, with $\Sigma_n(w) = \Sigma_n(u) > 0$ and $r(w) = \rho(u)$, so the total is $n \sum_{u \in L_n} 1/\rho(u)$. Counting pairs, not distinct rotations, makes periodic words harmless.

*Step 4.* By Steps 2 and 3, $\log \frac{1}{1-F} = \sum_n N_n z^n/n$, and by Step 1, $\sum_K |S_K| z^K = \frac{1}{1-F}$. The recursion is the logarithmic derivative. $\qquad\blacksquare$

This is the combinatorial form of Sparre Andersen's identity for sums of independent variables (Sparre Andersen, Math. Scand. 1 (1953) and 2 (1954); Spitzer, Trans. AMS 82 (1956) 323–339; Feller, vol. II, XII.6–7), written out by the third referee so that nothing rests on a remembered citation. Only strict inequalities are used; the irrationality of $\log_2 3$ is not needed. The recursion is checked in exact integer arithmetic for every $K \le 1200$ by this lab and for every $K \le 3000$ by the referee's own code.

**Corollary 26.12 (unconditional).** There are constants $0 < c < C$ such that for all $K \ge 1$:

- (a) $\ c\, K^{-3/2} \le |S_K|\, 2^{-(1-\eta) K} \le C\, K^{-3/2}$;
- (b) $E(X) \ll X^{1-\eta} (\log X)^{-3/2}$;
- (c) $|S_{K+j}| \le (C/c)\, 2^{-\eta j} \cdot 2^j |S_K|$ for every $j \ge 0$: the survival ratio of the coin model decays like $2^{-\eta j}$ at every length.

*Proof.* (a) Put $a_n = N_n 2^{-(1-\eta)n}/n$ and $b_n = |S_n| 2^{-(1-\eta)n}$, so that $n b_n = \sum_{k=1}^n k a_k\, b_{n-k}$ and $b_0 = 1$. Let $\alpha_0 = \lceil n \log_3 2 \rceil$. For $\alpha \ge \alpha_0$ the ratio $\binom{n}{\alpha+1}/\binom{n}{\alpha} = (n - \alpha)/(\alpha + 1)$ is at most $(1 - \theta^*)/\theta^* = 0.585$ with $\theta^* = \log_3 2$, so $\binom{n}{\alpha_0} \le N_n \le 2.41 \binom{n}{\alpha_0}$. For $1 \le k \le n - 1$, $\sqrt{n/(8k(n-k))}\; 2^{nH_2(k/n)} \le \binom{n}{k} \le \sqrt{n/(2\pi k(n-k))}\; 2^{nH_2(k/n)}$ (MacWilliams–Sloane, Ch. 10, Lemma 7). For $n \ge 3$ we have $\alpha_0 \le n - 1$ and $\alpha_0/n \in (\theta^*, 0.97]$, so $\alpha_0 (n - \alpha_0)/n \asymp n$ and $\binom{n}{\alpha_0} \asymp n^{-1/2}\, 2^{n H_2(\alpha_0/n)}$; the cases $n = 1, 2$ go into the constants. Since $0 < \alpha_0/n - \theta^* < 1/n$ and $|H_2'| \le \log_2(0.97/0.03)$ on that range, the mean value theorem gives $2^{nH_2(\alpha_0/n)} \asymp 2^{n H_2(\theta^*)} = 2^{(1-\eta) n}$. Hence $c_1 n^{-1/2} \le n a_n \le c_2 n^{-1/2}$.

*Lower bound.* All terms are non-negative, so $n b_n \ge n a_n b_0$.

*Upper bound.* $\sum_n a_n =: \mathcal{A} < \infty$, so $\sum_n b_n = e^{\mathcal A} =: \mathcal{B}$ by the theorem at $z = 2^{-(1-\eta)}$ (all coefficients are non-negative, so the formal identity may be evaluated there term by term; numerically $\mathcal{A} \approx 1.90$, $\mathcal{B} \approx 6.7$). Suppose $b_m \le C m^{-3/2}$ for $1 \le m < n$. Splitting the recursion at $k = n/2$,
$$n b_n \le C (n/2)^{-3/2} \sum_{k \le n/2} c_2 k^{-1/2} + c_2 (n/2)^{-1/2}\, \mathcal{B} \le \frac{4 c_2 C}{n} + \frac{\sqrt2\, c_2 \mathcal{B}}{\sqrt n},$$
which is at most $C n^{-1/2}$ once $C \ge 2\sqrt2\, c_2 \mathcal{B}$ and $n \ge (8 c_2)^2$. That threshold does not depend on $C$, so $C$ may be enlarged to cover the smaller $n$.

(b) As in the proof of Theorem 26.4 with $j = 0$, $E(2^K) \le |S_K| + K^{14.3}$. For $2^{K-1} < X \le 2^K$, since $E$ is monotone and $K \ge \log_2 X$,
$$E(X) \le E(2^K) \le C K^{-3/2}\, 2^{(1-\eta)K} + K^{14.3} \le 2C\, X^{1-\eta} (\log_2 X)^{-3/2} + O\big((\log X)^{14.3}\big).$$
(c) is (a) at $K + j$ and at $K$, with $(K+j)^{-3/2} \le K^{-3/2}$. $\qquad\blacksquare$

*On the term $K^{14.3}$.* It comes from Theorem R(iii) of Stage 24, whose exponent uses Rhin's lower bound $|u_0 + u_1 \log 2 + u_2 \log 3| > H^{-13.3}$. Rhin's paper was not readable; Simons–de Weger (preprint version of Acta Arith. 117, Lemma 12) apply "the Proposition on p. 160" of it in exactly this form with $H$ the larger coefficient, but the range of $H$ and the absence of a constant were not confirmed at the source. Here and in Corollary 26.14(c) only $K^{O(1)} = o(2^{(1-\eta)K} K^{-3/2})$ is used, which any Baker-type bound gives, so neither statement depends on the exponent.

Computed: $|S_K| K^{3/2} 2^{-(1-\eta)K}$ lies in $[9.76, 10.83]$ for $600 \le K \le 1200$ and in $[10.18, 11.05]$ for $2000 \le K \le 3000$ (referee); over all $K \ge 1$ it ranges from $0.518$ (at $K = 1$) to $11.05$, so the constants of (a) satisfy $C/c \approx 21$ globally and about $1.07$ for large $K$.

It does not appear to converge (numerical; not proved). The step law is lattice, supported on $-\log 2 + (\log 3)\mathbb{Z}$, but non-arithmetic, so at an integer time the walk lives on a lattice shifted by $-K \log 2$ and the constant depends on $\varphi = \{K \log_3 2\}$. The third referee's fit for $1000 \le K \le 3000$: correlation $0.83$ with $\varphi$; after removing a drift in $K^{-1/2}$ the profile is a sawtooth in $\varphi$ with drops at $\{j \log_3 2\}$ for $j = 0, 1, 2, \dots$ (the largest, at $\varphi = 0$, from $11.36$ to $10.59$). The same lattice effect is the reason $\delta_K$ vanishes for 37% of the lengths.

**What this settles.**

- The classical bound $E(X) \ll X^{1-\eta}$ (Lagarias's Theorem F) carries an extra factor $(\log X)^{-3/2}$, unconditionally. This is a refinement of the counting, not new information about trajectories: it is the local limit theorem plus the ballot factor $1/K$, and the shape $\rho^n n^{-3/2}$ for the survival probability of a walk with negative drift is classical (Iglehart 1974, Doney 1989; recalled, not checked at the page).
- *Literature (third referee's search).* Not found in Lagarias's survey (Theorems D and F and their proofs), in OEIS A076227 (which is the sequence $|S_K|$; none of its formulas is this recursion or a $K^{-3/2}$ asymptotic), in OEIS A100982, or in the annotated bibliographies. Not searched: the full texts of Terras 1976, Everett 1977, Applegate–Lagarias and Korec. So "not found", not "new".
- The gain in Corollary 26.10 is therefore $(\log X)^{-A}$ for every $A$ against $(\log X)^{-3/2}$.
- By (c), the count in Corollary 26.7 is a genuine saving: on a density-one set of $K$, $E(2^K) \le (2^{-j} + o(1)) |S_{K+j}| + (K+j)^{14.3} \le ((C/c)\, 2^{-\eta j} + o(1))\, |S_K|$ for each fixed $j$, which is below the trivial $|S_K|$ once $j > \eta^{-1} \log_2 (C/c)$: about 88 with the global constants, and small for large $K$, where the effective ratio is near $1.07$.

### 5.10 Mahler's method: decay at every length without Statement T

Statement T asks for near-coincidences no smaller than $K^{-C}$. Ridout's theorem, the tool behind Mahler's 1957 bound $\|(3/2)^n\| > e^{-\epsilon n}$, gives much less: a near-coincidence cannot persist along more than $o(K)$ columns. This section shows that this is already enough for a qualitative result at every length. The price is that there is no rate and no computable threshold.

**Ridout's theorem** (Mathematika 4 (1957) 125–131). The paper itself was not readable; the statement below is the one Mahler quotes as his Theorem 3 in the same issue (Mathematika 4, 122–124, read from the page scan reprinted in Documenta Math., Mahler Selecta, 2019), and the one quoted by Kanado–Saito (arXiv 2312.13943, Theorem 7.1). Both say "any algebraic number other than 0", give separate lists of primes for $p$ and for $q$, and assume no coprimality. Let $\xi \ne 0$ be a real algebraic number (rational numbers are allowed; $p$ and $q$ need not be coprime), $P_1, \dots, P_a$ and $Q_1, \dots, Q_b$ primes, $0 \le \mu, \nu \le 1$ and $c > 0$. Consider integers $p, q > 0$ of the form $p = p^* P_1^{\rho_1} \cdots P_a^{\rho_a}$, $q = q^* Q_1^{\sigma_1} \cdots Q_b^{\sigma_b}$ with $0 < p^* \le c\, p^{\mu}$ and $0 < q^* \le c\, q^{\nu}$. If $\lambda > \mu + \nu$, then $0 < |\xi - p/q| < q^{-\lambda}$ has only finitely many solutions.

**Lemma 26.G (no long coincidences).** For every integer $h' \ge 1$ and every $\kappa > 0$ there is $N_0(h', \kappa)$ such that every integer $n$ with $|n| \ge N_0$ satisfies
$$2^{v_2(n)}\, 3^{v_3(n - h')} \le |n|^{1 + \kappa}.$$

*Proof.* Suppose not, for infinitely many $n$. Put $p = |n| = p^* 2^{v_2(n)}$ and $q = |n - h'| = q^* 3^{v_3(n-h')}$; then $p/q = n/(n-h') > 0$ for $|n| > h'$, $|1 - p/q| = h'/q \ne 0$, $q \le 2p$, and $p^* q^* = pq/(2^{v_2} 3^{v_3}) < q\, p^{-\kappa} \le 2 q^{1 - \kappa}$. So $\mu_n = \log p^*/\log q$ and $\nu_n = \log q^*/\log q$ satisfy $\mu_n + \nu_n < 1 - \kappa/2$ for large $q$. Round each up to a multiple of $\kappa/8$: infinitely many $n$ share the same pair $(\mu_0, \nu_0)$ with $\mu_0 + \nu_0 < 1 - \kappa/4$, $p^* \le q^{\mu_0} \le 2 p^{\mu_0}$ and $q^* \le q^{\nu_0}$. For these, $|1 - p/q| = h'/q < q^{-(1 - \kappa/8)}$ once $q > h'^{8/\kappa}$, and $1 - \kappa/8 > \mu_0 + \nu_0$. This contradicts Ridout's theorem with $\xi = 1$. $\qquad\blacksquare$

(Mahler applies the theorem in exactly this way: his Theorem 2 on $\|(u/v)^n\|$ "is the case $\vartheta = 1$", and he remarks that Roth's proof remains valid for a rational target provided $p/q$ is distinct from it. The product form of the theorem, $\prod_{\ell \in S} |p|_\ell |q|_\ell \cdot |\xi - p/q| < q^{-2-\epsilon}$ has finitely many solutions, as stated by Adamczewski (arXiv 1303.1685), by Bilu (arXiv 0907.2098, who notes it is non-trivial for rational targets) and by Waldschmidt, gives the lemma directly with $S = \{2, 3\}$ and $\xi = 1$. Source check by a research agent, Section 10.)

**Lemma 26.H (labels).** Let $h'$ be coprime to 6. For $k, B \ge 1$ let $n(k, B)$ be the integer with $2^B \mid n$, $n \equiv h' \pmod{3^k}$ and $-\tfrac12 2^B 3^k < n \le \tfrac12 2^B 3^k$. Then $\|h' 2^{-B}/3^k\| = |n(k,B)|/(2^B 3^k)$, and $n \ne 0$, $n \ne h'$. Fix $0 < \varepsilon_0 < \tfrac1{18}$ and call $(k, B)$ *black* if this norm is below $\varepsilon_0$; the integer $n(k,B)$ is its *label*. Let $(k, B)$ be black with norm $\rho$, and let $g \ge 2$ with $B - g \ge 1$.

- (a) If $(k+2, B-g)$ is black with the same label, then $2^g < 9\varepsilon_0/\rho$.
- (b) If $(k+2, B-g)$ is black with a different label, then $2^g > (1 - 9\varepsilon_0)/\rho$.
- (c) If the points $(k + 2\nu, B_\nu)$, $0 \le \nu \le w$, with $B_0 > B_1 > \dots > B_w \ge 1$, are all black with the same label $n$, then $9^w < \varepsilon_0\, 2^{v_2(n)} 3^{v_3(n-h')}/|n|$.

*Proof.* The residue $m = h' 2^{-B} \bmod 3^k$ gives $n = 2^B m$ or $2^B m - 2^B 3^k$, which is the first claim; $n \equiv h' \not\equiv 0 \pmod 3$ and $n$ is even while $h'$ is odd. (a) $|n| < \varepsilon_0 2^{B-g} 3^{k+2}$ and $|n| = \rho\, 2^B 3^k$. (b) Both labels are divisible by $2^{B-g}$ and congruent to $h'$ modulo $3^k$, so they differ by a non-zero multiple of $2^{B-g} 3^k$: $\ 2^{B-g} 3^k \le |n - n'| < \rho\, 2^B 3^k + \varepsilon_0 2^{B-g} 3^{k+2}$. (c) $2^{B_0} \mid n$, $3^{k + 2w} \mid n - h'$ and $|n| < \varepsilon_0 2^{B_0} 3^k$. $\qquad\blacksquare$

**Lemma 26.I (survival and local bounds).** Let $P$ be the law of independent letters, each odd with probability $\theta \in [0.6, 0.66]$, where $|\theta - \log_3 2| \le 2/t$; let $a_n$ be the number of odd letters among the first $n$ and $S_n = a_n \log 3 - n \log 2$. There is an absolute constant $C_1$ such that for $1 \le n \le t + 3$:

- (a) $P(S_1 > 0, \dots, S_n > 0) \le C_1/\sqrt n$;
- (b) $P(S_j < 3 \log 2 \text{ for } 0 \le j < n) \le C_1/\sqrt n$;
- (c) $\sup_a P(a_n = a) \le C_1/\sqrt n$.

*Proof.* The proof of Theorem 26.11 uses only that the weight of a word is additive under concatenation and invariant under rotation, and that reversal maps records to ballot words. If each word is counted with its probability under $P$, which is multiplicative under concatenation and invariant under rotation and reversal, the same four steps give, for any two real letter weights,
$$\sum_{n \ge 0} Q_n z^n = \exp\Big( \sum_{n \ge 1} \frac{q_n}{n} z^n \Big), \qquad Q_n = P(S_1 > 0, \dots, S_n > 0), \quad q_n = P(S_n > 0).$$
Write $q_k = \tfrac12 + e_k$. By the Berry–Esseen theorem for the binomial law, $|e_k| \le 0.7/\sqrt k + 1.8 \sqrt k/t$ (the second term is the shift of the threshold from the mean $k\theta$ to $k \log_3 2$), so $\sum_{k \le t+3} |e_k|/k \le M$ with $M$ absolute. Since $Q_n$ is non-increasing,
$$\frac n2\, Q_n \le \sum_{m \le n} Q_m = [z^n]\, (1 - z)^{-3/2} \exp\Big( \sum_{k \le n} \frac{e_k}{k} z^k \Big) \le 2\sqrt{n+1}\; e^{M},$$
because the coefficients of $(1-z)^{-3/2}$ are increasing and at most $2\sqrt{j+1}$, and the coefficients of the exponential are bounded in absolute value by those of $\exp(\sum |e_k| z^k/k)$, whose sum is at most $e^M$. This is (a). The same identity for the negated weights gives $P(S_1 < 0, \dots, S_n < 0) \le C/\sqrt n$ ($S_n \ne 0$, so $P(S_n < 0) = \tfrac12 - e_n$). A word that begins with four even letters has $S_4 = -4 \log 2 < -3\log 2$, so $P(S_1 < 0, \dots, S_{n+3} < 0) \ge (1-\theta)^4\, P(S_j < 3 \log 2,\ 0 \le j < n)$, which is (b). (c) For $\tfrac14 \le a/n \le \tfrac34$, $P(a_n = a) \le \binom na 2^{-nH_2(a/n)} \le \sqrt{n/(2\pi a(n-a))} \le 1/\sqrt n$; outside that range use Hoeffding. $\qquad\blacksquare$

**Theorem 26.13 (unconditional, ineffective).** Let $h = 3^e h' \ge 1$ with $h'$ coprime to 6, and let $\eta > 0$ (negative frequencies follow by complex conjugation). There is $K_0(h, \eta)$, not effectively computable, such that for all $K \ge K_0$ and all integers $t, s, \alpha$ with $K - \sqrt K \le t \le K$, $|s| \le \sqrt K$ and $0 < \alpha \log_2 3 - t < 3$,
$$\big| F_{t,\alpha}(h\, 2^s) \big| \le \eta\, |B(t,\alpha)| .$$

*Proof.* Keep $\theta = \alpha/t$, the law $P$, the event $\mathcal{B}$, the intervals $J_i$ and the event $\Omega$ of the proof of Theorem 26.9, and recall that in column $i \ge e$ the phase is $\varphi_i(j) = h' 2^{-B}/3^k$ with $k = i + 1 - e$, $B = t - j - s$, that $B \ge 1$ and $2^B 3^k \le 2^{K + K^{2/3}}$ for $j \in J_i$, and that $P(\Omega^c) \le 2K \exp(-K^{1/3}/12)$. Put $\varepsilon_0 = 2^{-10}$. A point $(i, j)$ is *black* if $i \ge e$, $j \in J_i$ and $\|\varphi_i(j)\| < \varepsilon_0$, with the label of Lemma 26.H; every other point is *white*. (On $\Omega$, $k_{i-1} \ge t_1$ forces $i > e$ once $K$ is large.) Let $z \ge 1$ be an integer, $\kappa = 1/(800 z)$, $t_1 = \lfloor t/4 \rfloor$, $t_2 = \lfloor t/2 \rfloor$, and let $\mathcal{F}_\tau$ be generated by the letters at positions below $\tau$.

*Step 1 (what has to be shown).* Call an odd index $i$ a *candidate* if $t_1 \le k_{i-1}$, $k_{i+1} < t_2 - 2$, the point $(i, k_{i-1} + 1)$ is white and $k_{i+1} - k_{i-1} \in \{3, 4\}$; let $N'$ be the number of candidates and $Z$ the number of indices $\nu$ with $t_1 \le k_\nu < t_2 - 4$ and $k_\nu = c_\nu$. Let $w \in \mathcal{B} \cap \Omega$ and let $i$ be a candidate with $k_{i-1} + 2 \le c_i$. Then $j = k_{i-1} + 1$ and $j + 1$ lie in $J_i$ (Step 1 of 26.9, since $i < \alpha - 2\sqrt K$), so $\|\varphi_i(j)\| \ge \varepsilon_0$; both lie in $I_i$; and $|I_i| \le k_{i+1} - k_{i-1} - 1 \le 3$. By Lemma 26.E, $\rho_i \le \exp(-8\varepsilon_0^2/3)$. If instead $k_{i-1} + 2 > c_i$ then $k_{i-1} = c_{i-1}$, which is counted by $Z$. Hence, with $\rho_i \le 1$ for the other indices,
$$\frac{|F_{t,\alpha}(h 2^s)|}{|B(t,\alpha)|} \le e^{-(8/3) \varepsilon_0^2 z} + P\big(\Omega^c \mid \mathcal{B}\big) + P\big(N' < 2z \mid \mathcal{B}\big) + P\big(Z \ge z \mid \mathcal{B}\big). \tag{5.2}$$

*Step 2 (conditioning on the class costs a constant).* By Lemma 26.C and the lower bound for a binomial coefficient used in Section 5.9, $P(\mathcal{B}) \ge t^{-1} \binom t\alpha 2^{-tH_2(\alpha/t)} \ge 1/(\sqrt 2\, t^{3/2})$. Let $\mathcal{B}_1 \in \mathcal{F}_{t_1}$ be the event that the first $t_1$ letters form a ballot word, and $\mathcal{B}_3$ the event that $3^{a_\tau} > 2^\tau$ for $t_3 < \tau \le t$ and $a_t = \alpha$, where $t_3 = \lfloor 3t/4 \rfloor$; then $\mathcal{B} \subset \mathcal{B}_1 \cap \mathcal{B}_3$. By Lemma 26.I(a), $P(\mathcal{B}_1) \le C_1/\sqrt{t_1}$. Given $\mathcal{F}_{t_2}$, the number $a_{t_3}$ has a shifted binomial law, and summing over its values,
$$P(\mathcal{B}_3 \mid \mathcal{F}_{t_2}) \le \sup_a P(a_{t_3 - t_2} = a) \cdot \sum_{a_3} P\big(\mathcal{B}_3 \mid a_{t_3} = a_3\big),$$
where the last probability is over the letters at positions $t_3, \dots, t-1$, with $a_{t_3} = a_3$ given.
Read the last $t - t_3$ letters backwards: with $o_j$ odd letters among the last $j$, the condition at $\tau = t - j$ is $o_j \log 3 - j \log 2 < \alpha \log 3 - t \log 2 < 3 \log 2$, so the sum is at most the probability in Lemma 26.I(b) with $n = t - t_3$. Hence $P(\mathcal{B}_3 \mid \mathcal{F}_{t_2}) \le C_2/t$, and for every event $A \in \mathcal{F}_{t_2}$,
$$P(A \cap \mathcal{B}) \le E\big[ 1_{\mathcal{B}_1} 1_A\, P(\mathcal{B}_3 \mid \mathcal{F}_{t_2}) \big] \le \frac{C_2}{t}\, P(\mathcal{B}_1)\, \sup P(A \mid \mathcal{F}_{t_1}), \qquad\text{so}\qquad P(A \mid \mathcal{B}) \le C_3\, \sup P(A \mid \mathcal{F}_{t_1}) \tag{5.3}$$
with $C_3$ absolute. Also $P(\Omega^c \mid \mathcal{B}) \le \sqrt2\, t^{3/2} P(\Omega^c) \to 0$.

*Step 3 (the chain).* Condition on $\mathcal{F}_{t_1}$. Let $i^*$ be the least odd index with $k_{i^* - 1} \ge t_1$, and for $\nu \ge 0$ let $p_\nu = (i^* + 2\nu,\ k_{i^* + 2\nu - 1} + 1)$ be the point of the path in the $\nu$-th odd column after $t_1$. The steps $g^{(\nu)} = k_{i^* + 2\nu + 1} - k_{i^* + 2\nu - 1}$ are independent, each the sum of two independent gaps, so $P(g^{(\nu)} \ge m) = (1-\theta)^{m-2} (1 + (m-2)\theta)$ for $m \ge 2$, and $g^{(\nu)}$ is independent of $\mathcal{G}_\nu$, the field generated by $\mathcal{F}_{t_1}$ and the letters up to position $k_{i^* + 2\nu - 1}$. The colour and label of $p_\nu$ are $\mathcal{G}_\nu$-measurable, and in the coordinates of Lemma 26.H the step from $p_\nu$ to $p_{\nu+1}$ is $(k, B) \mapsto (k + 2, B - g^{(\nu)})$.

Say that $\nu$ is an *exit* if $p_\nu$ is black and $p_{\nu+1}$ is not black with the same label, and a *bad exit* if moreover $p_{\nu+1}$ is black. Let $p_\nu$ be black with norm $\rho < \varepsilon_0$ and put $\gamma = \lceil \log_2(9\varepsilon_0/\rho) \rceil \ge 4$. By Lemma 26.H(a), $g^{(\nu)} \ge \gamma$ forces an exit. By 26.H(b), a bad exit forces $2^{g} > (1 - 9\varepsilon_0)/\rho = \lambda \cdot 9\varepsilon_0/\rho$ with $\lambda = (1 - 9\varepsilon_0)/(9\varepsilon_0) > 2^6$, hence $g^{(\nu)} \ge \gamma + 6$. Therefore
$$P(\text{bad exit at } \nu \mid \mathcal{G}_\nu) \le \frac{P(g \ge \gamma + 6)}{P(g \ge \gamma)}\, P(\text{exit at } \nu \mid \mathcal{G}_\nu) \le q\, P(\text{exit at } \nu \mid \mathcal{G}_\nu), \qquad q = (1-\theta)^6 \Big(1 + \frac{6\theta}{1 + 2\theta}\Big) < 0.012 . \tag{5.4}$$

*Claim.* For every $r_0$ and every set $R \subset \{1, \dots, r_0\}$, the probability that the chain has at least $r_0$ exits and that the exits numbered by $R$ are all bad is at most $q^{|R|}$. Indeed, let $r$ be the largest element of $R$ and sum over the position $\nu$ of the $r$-th exit: the event that exactly $r - 1$ exits precede $\nu$ and that those numbered by $R \setminus \{r\}$ are bad is $\mathcal{G}_\nu$-measurable, so by (5.4) the probability is at most $q$ times the probability that the exits of $R \setminus \{r\}$ are bad and an $r$-th exit exists. Induct on $|R|$.

*Step 4 (few white points force many exits).* Let $N_r = \lfloor t/20 \rfloor$ and consider $p_0, \dots, p_{N_r - 1}$; let $N_W$ be the number of white ones. Split the black ones into maximal blocks of consecutive points with a common label. By Lemma 26.H(c) and Lemma 26.G, a block of $w + 1$ points with label $n$ has $9^w < \varepsilon_0 |n|^{\kappa}$ if $|n| \ge N_0(h', \kappa)$, and $3^{2w} \le |n - h'| < N_0 + h'$ otherwise; since $|n| < 2^{K + K^{2/3}}$, every block has at most $\kappa K/2$ points once $K$ is large. Every block except possibly the last ends in an exit, and an exit followed by a white point uses up one white point. So if $N_W < 8z$, the chain has at least $(N_r - 8z) \cdot 2/(\kappa K) - 1 \ge 16 z$ exits among its first $N_r$ points, of which at most $8z$ are not bad. By the Claim with $r_0 = 16z$,
$$P\big(N_W < 8z \mid \mathcal{F}_{t_1}\big) \le \sum_{|R| = 8z} q^{|R|} \le 2^{16 z} q^{8z} \le 10^{-10 z}.$$

*Step 5 (candidates and the barrier).* Whether $p_\nu$ is white is $\mathcal{G}_\nu$-measurable, and $g^{(\nu)} \in \{3, 4\}$ has probability $2\theta^2(1-\theta) + 3\theta^2(1-\theta)^2 \ge 0.44$ independently of $\mathcal{G}_\nu$; so the indicators of $g \in \{3,4\}$ at the successive white points are independent, and among the first $8z$ white points fewer than $2z$ have this property with probability at most $e^{-z/2}$ (Hoeffding). The positions $k_{i^* + 2\nu + 1}$, $\nu < N_r$, are all below $t_2 - 2$ unless there are fewer than $2 N_r + 2$ odd letters in $[t_1, t_2 - 2)$, which has probability at most $e^{-t/100}$ (Hoeffding). Hence $\sup P(N' < 2z \mid \mathcal{F}_{t_1}) \le 10^{-10z} + e^{-z/2} + e^{-t/100}$. For the barrier, the argument of Step 3 of Theorem 26.9, run conditionally on $\mathcal{F}_{t_1}$, shows that the event that there are $z$ visits in the range and that each of the first $z - 1$ is followed by two letters that are not both even has conditional probability at most $0.87^{z-1}$; this event lies in $\mathcal{F}_{t_2}$ and contains $\{Z \ge z\} \cap \mathcal{B}$.

*Step 6.* By (5.2) and (5.3), for all large $K$,
$$\frac{|F_{t,\alpha}(h 2^s)|}{|B(t,\alpha)|} \le e^{-(8/3) 2^{-20} z} + C_3 \big( 10^{-10 z} + e^{-z/2} + 0.87^{z-1} + e^{-t/100} \big) + o(1).$$
Choose $z$ so that the first two terms are below $\eta/2$; then $\kappa$, $N_0$ and $K_0$ are determined. $\qquad\blacksquare$

**Corollary 26.14 (unconditional).** As $K \to \infty$ through all integers:

- (a) $\hat\mu_K(l) \to 0$ for every fixed integer $l \ne 0$;
- (b) $D_K \to 0$, and $W(K - j, j)/|S_K| \to 2^{-j}$ for every fixed $j \ge 0$: the residues modulo $2^K$ with coefficient stopping time above $K$ become equidistributed in $[0, 2^K)$, at **every** length;
- (c) $E(X) = o\big( X^{1-\eta} (\log X)^{-3/2} \big)$.

*Proof.* (a) The decomposition in the proof of Corollary 26.10(a) writes $M_K(l)$, $l = 2^\mu l'$, as a combination of at most $\mu + 1$ sums $F_{t,\alpha}(l' 2^\sigma)$ over classes $\mathrm{Low}_t$ with $K - \mu - 1 \le t \le K - 1$ and $-1 \le \sigma \le \mu$, with total weight at most $2^{\mu+1}|S_K|$ and relative errors $O(lK/2^t)$. Theorem 26.13 bounds each by $\eta |\mathrm{Low}_t|$, so $\limsup |\hat\mu_K(l)| \le 2^{\mu+1} \eta$ for every $\eta$. (b) Erdős–Turán with a fixed number of frequencies, and $W(K-j, j) = |S_K|\, \mu_K([0, 2^{-j}))$. (c) As in the proof of Theorem 26.4, $E(2^K) \le W(K, j) + (K+j)^{14.3}$ for every $j$. By (b) at length $K + j$ and Corollary 26.12(c), $W(K, j) = (2^{-j} + o(1)) |S_{K+j}| \le (C/c)\, (2^{-\eta j} + o(1))\, |S_K|$ for each fixed $j$, so $\limsup_K E(2^K)/|S_K| \le (C/c)\, 2^{-\eta j}$ for every $j$; now use Corollary 26.12(a) and the monotonicity of $E$. $\qquad\blacksquare$

**What this is.**

- The first statement in this stage about **every** length that is not a tautology of the lifting: Corollary 26.7 had it for a set of lengths of density one, Proposition 26.8 only up to the death fraction.
- A proof that the obstruction of Section 7 can be passed at the critical drift without Statement T, at the cost of all rates. A path cannot stay in one triangle for more than $o(K)$ columns (Ridout), and it cannot pass from one triangle to another without either meeting a white point or making a jump that has probability below $0.012$ (Lemma 26.H). The alternating freeze then needs only a bounded number of white points.
- In (c), a little-o against the bound of Corollary 26.12(b).

**What this is not.**

- As proved here it has no rate and no computable $K_0$: Ridout's theorem is ineffective. (Section 5.13 obtains both, by a different input.) It says nothing about $D_K$ at any particular $K$, and it does not give the $(\log X)^{-A}$ of Corollary 26.10.
- It concerns the distribution of the set $S_K$, not any single integer. The Global Carry is not approached.
- Sampling the uniform law on lowest classes (scratch run, $t = 40$ to $640$, frequencies 1 and 5) gives $E[\prod \rho_i] \approx 2^{-0.18 t}$, so the true decay of the bound in Lemma 26.E is exponential; nothing of that is proved.
- Exact values (fourth referee, dynamic programme at 60 digits, $t \le 260$, six frequencies): $|F_{t,\alpha}|/|B(t,\alpha)|$ is $2 \cdot 10^{-5}$ at $t = 40$ and $2.3 \cdot 10^{-37}$ at $t = 260$, about $|B|^{-1/2}$. The theorem proves $o(1)$.
- Refereed twice, independently (Section 10): no error found by either; eight small corrections made. Ridout's theorem was afterwards confirmed against Mahler's quotation of it and four later sources, not against Ridout's paper.

### 5.11 Where the ineffectivity sits

For $h'$ coprime to 6 and $k, B \ge 1$ write $d(k, B) = -\log_2 \|h' 2^{-B}/3^k\| = \log_2\big(2^B 3^k/|n(k,B)|\big)$ for the *depth* of the pair, and for an integer $n$ write $D(n) = \log_2\big(2^{v_2(n)} 3^{v_3(n-h')}/|n|\big)$, the depth at the apex of its triangle. Put
$$\Delta_K(h') = \max\big\{ d(k, B) : k, B \ge 1,\ K - K^{2/3} \le B + k \log_2 3 \le 1.2\, K \big\}.$$

**Proposition 26.15 (effective form of Theorem 26.13).** In the proof of Theorem 26.13 the only quantity that is not computable is $N_0$. Precisely: for $h = 3^e h'$ and every $\eta > 0$ there are computable $z(\eta)$ and $K_1(\eta, e)$ such that, for $K \ge K_1(\eta, e)$, the conclusion of Theorem 26.13 holds at $K$ whenever $\Delta_K(h') \le K/(600\, z(\eta))$.

*Proof.* Lemma 26.G is used only in Step 4, to bound a block. Let a block of $w + 1$ chain points with label $n$ start at $(k, B_0)$ and end at $(k + 2w, B_w)$. Then $2^{B_0} \mid n$, $n \equiv h' \pmod{3^{k+2w}}$ and $|n| < \varepsilon_0 2^{B_0} 3^k$, so $n$ is the label of the pair $(k + 2w, B_0)$ and $d(k+2w, B_0) > 2w \log_2 3 + 10$. Both ends lie in the band, so the scale $B_0 + (k+2w)\log_2 3$ of that pair lies between $K - K^{2/3}$ and $K + K^{2/3} + 2w \log_2 3 \le 1.2 K$ (the chain has $N_r \le K/20$ points). Hence $w < \Delta_K/(2\log_2 3)$, and the bound $w + 1 \le \kappa K/2$ with $\kappa = 1/(800z)$ follows from $\Delta_K \le K/(600 z)$ once $K \ge 15000\, z$. The remaining conditions on $K$ in Steps 1–6 are explicit; two of them (the band, and $i > e$ on the chain) involve $e$. $\qquad\blacksquare$

In these terms: Statement T says $\Delta_K = O(\log K)$; Ridout's theorem says $\Delta_K = o(K)$, with no bound on when; the trivial bound is $\Delta_K \le 0.6K + 1$, because $|n| \ge \max(2^B, 3^k - h')$ gives $d \le (\sigma + 1)/2$ at a pair of scale $\sigma$. No effective method known to me improves the constant $0.6$ to $o(1)$. The threshold $K_1(\eta)$ is astronomically large (the Hoeffding term alone needs $K > 10^{13}$), so the proposition is a statement about where the difficulty is, not a usable bound.

**Computed.** Over all $708{,}572$ pairs with $B + k \log_2 3 \le 1500$, the largest depth is $17.99$, $18.07$, $19.11$, $18.14$, $20.46$ for $h' = 1, 5, 7, 11, 13$, against $\log_2(2 \cdot 708572) = 20.4$ for random points; beyond scale 200 the ratio of depth to scale never exceeds $0.058$. Nothing in this range comes near $\Delta_K \asymp K$.

**Lemma 26.J (gap principle, elementary).** Let $n \ne n'$ be integers with $D(n), D(n') > 1$ and $|n| \le |n'|$, and let $(B, k) = (v_2(n), v_3(n - h'))$, $(B', k')$ likewise. Then either

- $B \le B'$ and $k \le k'$, and then $\log_2 |n'| \ge \log_2 |n| + D(n) - 1$; or
- the pairs are incomparable ($B < B'$, $k > k'$ or the reverse), and then $\min(B, B') + \min(k, k') \log_2 3 \le \log_2 |n'| + 1$.

*Proof.* $n - n'$ is a non-zero multiple of $2^{\min(B,B')} 3^{\min(k,k')}$ and $|n - n'| \le 2|n'|$. If $B' \le B$ and $k' \le k$ this reads $2^{B'} 3^{k'} \le 2|n'|$, that is $D(n') \le 1$. $\qquad\blacksquare$

**Corollary 26.16 (deep coincidences are sparse in scale).** Let $0 < \kappa \le 1$ and $L \ge 8/\kappa$. At most $6/\kappa + 1$ integers $n$ with $2^L \le |n| < 2^{(1 + \kappa/2)L}$ have $D(n) \ge \kappa \log_2 |n|$. Hence the number of such $n$ with $|n| < 2^\Lambda$ is $O_\kappa(\log \Lambda)$.

*Proof.* For two of them the first case of the lemma would give $\log_2|n'| \ge (1 + \kappa)L - 1 \ge (1 + \kappa/2)L$, so all pairs are incomparable: ordered by $B$, the $k$ decrease. For $i < i'$: $B_i + k_{i'} \log_2 3 < (1 + \kappa/2)L + 1$ and $B_{i'} + k_{i'} \log_2 3 = \log_2|n_{i'}| + D(n_{i'}) \ge (1 + \kappa)L$, so $B_{i'} - B_i > \kappa L/2 - 1 \ge \kappa L/4$, while $0 \le B_i < 1.5 L$. The windows $[L, (1+\kappa/2)L)$ needed to reach $\Lambda$ number $O(\kappa^{-1} \log \Lambda)$. $\qquad\blacksquare$

**Evertse's count** (J.-H. Evertse, *An improvement of the quantitative Subspace theorem*, Compositio Math. 101 (1996), p. 229, inequality (1.4) and bound (1.5); read from the page scan). Let $S$ be a set of $s$ places of $\mathbb{Q}$ containing $\infty$, let $\alpha_v$ ($v \in S$) be rational numbers of height at most $H$, and let $0 < \delta < 1$. Then
$$\prod_{v \in S} \min\big(1, |\beta - \alpha_v|_v\big) < H(\beta)^{-2-\delta}, \qquad \beta \in \mathbb{Q},$$
has at most $(24000\, \delta^{-1})^{2s+1}(2 + \log\log 2H) + (2^{240} \delta^{-14})^s \log 4 \cdot \log\log 4$ solutions, where $H(p/q) = (p^2 + q^2)^{1/2}$ in lowest terms and the absolute values are the standard ones. (This is the case of the rational field and rational targets, so the degree $D$ of the paper is 1; the general statement allows a number field and algebraic targets. The set-up, pages 225–227, was read by the sixth referee: $S$ must contain the infinite place, and the height uses the Euclidean norm there.)

**Proposition 26.17 (deep integers are boundedly many; given Evertse's count).** Let $h' \ge 1$ be coprime to 6 and $0 < \kappa \le 1$. The number of integers $n$ with $|n| > (27 h')^{2/\kappa}$ and $D(n) \ge \kappa \log_2 |n|$ is at most
$$N(\kappa) = 2^{762} \kappa^{-42},$$
independently of $h'$.

*Proof.* The natural variable $n/(n - h')$ has targets $1$, $0$ and $\infty$ at the places $\infty$, $2$, $3$; a Möbius map moves them to $-1, 0, 1$. Put $\beta = n/(2h' - n)$. Then:

- $\beta + 1 = 2h'/(2h' - n)$, so $|\beta + 1| = 2h'/|n - 2h'|$;
- $|\beta|_2 = |n|_2/|2h' - n|_2$, which equals $2^{1 - v_2(n)}$ when $v_2(n) \ge 2$; in every case $\min(1, |\beta|_2) \le 2^{1 - v_2(n)}$;
- $\beta - 1 = 2(n - h')/(2h' - n)$ and $2h' - n = h' - (n - h')$ is prime to 3 when $3 \mid n - h'$, so $\min(1, |\beta - 1|_3) = 3^{-v_3(n - h')}$ (when $3 \nmid n - h'$ both sides are 1).

Hence the product over $S = \{\infty, 2, 3\}$ with targets $-1, 0, 1$ is at most $4h' \cdot 2^{-v_2(n)} 3^{-v_3(n-h')}/|n - 2h'| \le 4.02\, h' |n|^{-2-\kappa}$, using $D(n) \ge \kappa \log_2|n|$ and $|n| > 729 h'^2$, which puts $|n - 2h'|$ within a factor $1 \pm 2/729$ of $|n|$. Also $H(\beta)^2 \le n^2 + (n - 2h')^2 \le 2.0055\, n^2$, so $H(\beta)^{-2-\kappa/2} \ge |n|^{-2-\kappa/2}/2.39$. The first is smaller than the second as soon as $|n|^{\kappa/2} > 9.6\, h'$. So every such $n$ gives a solution $\beta$ of Evertse's inequality with $\delta = \kappa/2$, and $n = 2h'\beta/(1 + \beta)$ recovers $n$. The targets have height at most $\sqrt 2 \le H = 2$. With $s = 3$: the count is at most $2.4\,(48000/\kappa)^7 + 0.46 \cdot 2^{762} \kappa^{-42} \le 2^{762}\kappa^{-42}$. $\qquad\blacksquare$

**Corollary 26.18 (the bad lengths lie in boundedly many windows; given Evertse's count).** Let $h = 3^e h'$ and $\eta > 0$, and put $\kappa = 1/(720\, z(\eta))$. There is a computable $K_2(h, \eta)$ such that the set of $K \ge K_2$ at which the conclusion of Theorem 26.13 fails is contained in the union of at most $N(\kappa)$ intervals $[\lambda/1.2,\ 2.1\lambda]$. In particular, for every $X \ge K_2$, the conclusion holds at all but at most $N(\kappa)$ of the lengths $X, 3X, 9X, \dots$, and so at one of the first $N(\kappa) + 1$ of them.

*Proof.* Let $K \ge K_2$ fail. By Proposition 26.15 some pair $(k, B)$ of scale $\sigma = B + k \log_2 3 \in [K - K^{2/3}, 1.2K]$ has depth $d > K/(600z) \ge \sigma/(720z) = \kappa\sigma$. Let $n$ be its label and $\lambda = \log_2|n| = \sigma - d$. Since $v_2(n) \ge B$ and $v_3(n - h') \ge k$, $D(n) \ge d > \kappa \sigma > \kappa\lambda$. Since $n$ is even, $n \ne h'$, so $3^k \le |n| + h'$ and $2^B \le |n|$, giving $\sigma \le 2\lambda + 1$ (for $|n| \ge h'$, which holds once $\sigma > 2\log_2 h' + 1$). So $\lambda \ge (K - K^{2/3} - 1)/2$, which exceeds $(2/\kappa)\log_2(27h')$ for $K \ge K_2$, and $n$ is one of the at most $N(\kappa)$ integers of Proposition 26.17. Finally $\lambda < \sigma \le 1.2K$ and $K - K^{2/3} \le 2\lambda + 1$, so $\lambda/1.2 < K \le 2.1\lambda$. Each interval has ratio $2.52 < 3$, so it contains at most one of $X, 3X, 9X, \dots$. $\qquad\blacksquare$

**What this adds, and what it does not.**

- *Added.* Everything in Corollary 26.18 is computable except the positions $\lambda$ of the windows. Theorem 26.13 gave "all large $K$" with no bound on "large"; this gives "all $K \ge K_2$ outside at most $N$ windows" with $K_2$ and $N$ computable in principle (the constants $C_1$, $C_3$ behind $z(\eta)$ are effective but were never evaluated). Corollary 26.7 is a different statement: it is about the discrepancy $D_K$, holds on a set of lengths of density one, and has a rate.
- *The numbers are useless in practice:* $N(\kappa) = 2^{762}(720z)^{42}$, and $K_2 > 10^{13}$.
- *Dependencies.* Evertse's bound as read from pages 225–229 of the paper, on top of everything Theorem 26.13 uses. The reduction is checked exactly on every deep label found by Experiment 12 (161 labels; the strict inequality on the 17 that are large enough).
- *Without any Diophantine input,* the gap principle (Corollary 26.16) gives only $O_\kappa(\log \Lambda)$ deep integers up to $2^\Lambda$, and since one of size $2^\lambda$ can spoil every length in its window, that is not enough for all lengths or for a density-one set.
- *Still ineffective within this proof* (Section 5.13 removes the ineffectivity by another route): nothing locates the windows. An effective version of Theorem 26.13 at *every* length needs, within this proof, an effective bound $\Delta_K \le K/\omega(K)$ with $\omega \to \infty$. That is a statement of the same kind as an effective form of Mahler's theorem on $\|(3/2)^n\|$, which is open: the effective bounds known there are of the form $\|(3/2)^n\| > c^n$ with a constant $c < 1$ (Zudilin, J. Théor. Nombres Bordeaux 19 (2007): $c = 0.5803$ beyond an effectively computable $n$, confirmed at the abstract; earlier Beukers, Dubickas, not checked), that is, depth linear in $n$.

### 5.12 The Diophantine input is not an artifact

**Proposition 26.19 (aliasing; exact).** Let $w \in B(t, \alpha)$ have its odd letters at positions $k_0 < \dots < k_{\alpha-1}$. For every integer $m$,
$$e\big(m\, 2^t x(w)/3^\alpha\big) = e\big(m\, Y(w)\big), \qquad Y(w) = \frac{C_w}{3^\alpha} = \sum_{i=0}^{\alpha-1} \frac{2^{k_i}}{3^{i+1}} ,$$
so that $F_{t,\alpha}(m 2^t) = \sum_{w \in B(t,\alpha)} e(m Y(w))$: at the frequency $m 2^t$ the sum is the characteristic function, at the integer $m$, of the **real** random variable $Y$. Every term of $Y$ is at most $1/3$.

*Proof.* $2^t x(w) - 3^\alpha r(w) = C_w$. For $i \ge 1$ the ballot condition at time $k_i$ reads $3^i > 2^{k_i}$, and $k_0 = 0$. $\qquad\blacksquare$

**Computed (Experiment 13; double precision, no cancellation to lose).** On lowest classes:

| $t$ | $\log_2 |B|$ | $m = 1$ | $m = 2$ | $m = 5$ | $|B|^{-1/2}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 160 | 141 | 0.00474 | 0.00056 | 0.00006 | $2^{-70}$ |
| 320 | 291 | 0.00406 | 0.00048 | 0.00006 | $2^{-146}$ |
| 640 | 594 | 0.00323 | 0.00051 | 0.00005 | $2^{-297}$ |

Over all $t$ from 300 to 330 and $t = 400, 500, \dots, 1000$ (scratch run), $|F_{t,\alpha}(2^t)|/|B|$ stays between $0.0025$ and $0.0043$, moving with the offset $\alpha \log_2 3 - t$ and showing no decay. At the fixed frequency 1 the same ratio is $2.3 \cdot 10^{-37}$ at $t = 260$ (fourth referee).

**Reading.**

- The residues $x(w)$ modulo $3^\alpha$ of a lowest class are **not** equidistributed: $2^t x(w)$ modulo $3^\alpha$ follows the law of $Y$ modulo 1, whose first Fourier coefficient is about $0.003$ (numerical). No bound of the kind in Theorem 26.13 can hold uniformly in the frequency.
- So any proof of Theorem 26.13 has to tell a fixed $h$ from $m 2^t$ modulo $3^\alpha$ with small $m$: if $h \equiv m 2^t \pmod{3^\alpha}$ then $F_{t,\alpha}(h) = \sum_w e(mY(w))$ exactly, and by the table that is not small. This congruence, read in one column, is the definition of a label: $n = 2^B m$ is the label of $(k, B)$ when $h' \equiv 2^B m \pmod{3^k}$ with $2^B |m|$ small. A deep triangle is a stretch of columns where the fixed frequency is indistinguishable from a moving one.
- What this shows: *some* lower bound for $\|h 2^{-B}/3^k\|$ is necessary, and the obstruction of Section 5.11 belongs to the problem, not to the method. What it does not show: that the strength of Ridout's theorem is necessary. For a fixed $m$ the congruence $h \equiv m 2^t \pmod{3^\alpha}$ on lowest classes is an $S$-unit equation $m 2^t - j 3^\alpha = h$ with bounded $j$, which has finitely many solutions effectively (Baker's method; recalled, not checked).
- The ratio falls as $m$ grows (roughly by a factor 8 from $m = 1$ to $2$ and again to $5$), but this does not help with deep triangles. Inside the triangle of a label $n$ the phases are $2^{f} \cdot 2^{k_i}/3^{i+1}$ with $2^f = |n|\, 2^{s-t} 3^e$, where $f$ is the height of the triangle's floor above the barrier. The dangerous triangles have $f < 0$: the effective real frequency is below 1 and there is no oscillation to use. (An earlier version of this bullet suggested the opposite; that was wrong.)

### 5.13 An effective rate at every length, from linear forms in 3-adic logarithms

Ridout's theorem bounds the *length* of a triangle by $o(K)$, ineffectively. Baker's method in its $p$-adic form gives something weaker in size but effective, and of a different shape: a triangle cannot span more than a factor $O(\log^2 K)$ in the column index. That is useless in the middle of the path, where Theorem 26.13 works, and decisive near its start, where the columns $\sqrt K, \dots, K/13$ span a factor of about $\sqrt K/13$.

**Input (P)** (linear forms in two 3-adic logarithms; see the note on sources below). For all integers $B \ge 1$, $h' \ge 1$ coprime to 6 and $m$ coprime to 6,
$$v_3\big(2^B m - h'\big) \le C_P\, \log \max(|m|, h', 3)\, \big(\log \max(B, 3)\big)^2, \qquad C_P = 5430 .$$

*Note on sources.* This is the specialisation of a theorem of Bugeaud and Laurent (J. Number Theory 61 (1996), 311–342, Théorème 3). **The original paper was not read**; the statement used is the quotation in Bennett–Bugeaud, *Effective results for restricted rational approximation to quadratic irrationals*, Theorem 2.1 ("a slightly simplified version"), read at source, and two further quotations (Pink–Ziegler, arXiv 1604.04720, Theorem 2; arXiv 2606.18500, Theorem 2.3) that differ in the general case and agree in ours. In the Bennett–Bugeaud form: for a prime $p$, multiplicatively independent algebraic $\alpha_1, \alpha_2$ with $v_p(\alpha_i) = 0$, $D = [\mathbb{Q}(\alpha_1, \alpha_2) : \mathbb{Q}]$, $g$ the least positive integer with $v_p(\alpha_i^g - 1) > 0$ for both $i$, $\log A_i \ge \max\{h(\alpha_i), (\log p)/D\}$, positive integers $b_1, b_2$ and $b' = b_1/(D \log A_2) + b_2/(D \log A_1)$,
$$v_p\big(\alpha_1^{b_1} - \alpha_2^{b_2}\big) \le \frac{24\, p\, g}{(p-1)(\log p)^4}\, D^4 \Big( \max\big\{ \log b' + \log\log p + 0.4,\ \tfrac{10 \log p}{D},\ 10 \big\} \Big)^2 \log A_1 \log A_2 .$$
Here $p = 3$, $\alpha_1 = 2$, $b_1 = B$, $\alpha_2 = h'/m$, $b_2 = 1$, $D = 1$, $g \le 2$, $\log A_1 = \log 3$, $\log A_2 = \log\max(|m|, h', 3)$, $b' \le (B+1)/\log 3$, and the prefactor is $72/(\log 3)^3 = 54.30$:
$$v_3(2^B m - h') \le 54.30\, \max\{\log(B+1) + 0.4,\ 10.99\}^2\, \log\max(|m|, h', 3) \qquad (m \ne \pm h'),$$
which is below $5430 (\log B)^2 \log \max(|m|, h', 3)$ for $B \ge 3$ (and below $58.5 (\log B)^2 \log\max$ for $B \ge 39{,}581$). The numbers $2$ and $h'/m$ are multiplicatively dependent only if $m = \pm h'$, and then $v_3(2^B \mp 1) \le 1 + v_3(B)$ by lifting the exponent. For $B \le 2$ the trivial bound $v_3(x) \le \log_3 |x|$ suffices. A bound of Yu (Forum Math. 19 (2007), as quoted in Bugeaud–Kaneko, arXiv 1704.00432, Theorem 2.1) has $\log B$ to the first power, needs no independence, and has the constant $1.83 \cdot 10^{11}$; it would change only constants below. Checked against exact arithmetic on 7,914 triples $(B, m, h')$, including about 1,900 chosen so that $v_3 \ge k$ for $k$ up to 14: no violation, and the largest value of $v_3/(\log\max \cdot (\log B)^2)$ over $B \ge 3$ is $1.29$.

A search (arXiv abstracts; Lagarias's annotated bibliographies, which stop around 2009; Tao's Remark 7.5) found linear forms in logarithms used on the $3x+1$ problem only in the archimedean form, for cycles (Steiner, Simons–de Weger, Belaga–Mignotte, Brox). No use of the $p$-adic form was found. The search was partial, so this is weak evidence of novelty.

**Lemma 26.K (a label spans a bounded ratio of columns).** Let $(k, B)$ be black with label $n$ (Lemma 26.H, any $\varepsilon_0 \le 1$), and suppose $B + k \log_2 3 \le 2K$. Then
$$v_3(n - h') \le \Lambda\, (k + \log_3 h'), \qquad \Lambda = C_P \log 3\, (\log 2K)^2 .$$
Hence if $(k + 2\nu, B_\nu)$, $0 \le \nu \le w$, are black with the same label, then $k + 2w \le \Lambda (k + \log_3 h')$.

*Proof.* Let $B_0 = v_2(n)$ and $m_0 = n/2^{B_0}$. Then $m_0$ is odd, prime to 3 (because $n \equiv h' \pmod 3$), and $|m_0| \le |n|/2^B < \varepsilon_0 3^k$. Also $B_0 \le \log_2 |n| \le 2K$. Apply (P) to $n - h' = 2^{B_0} m_0 - h'$, with $\max(|m_0|, h', 3) \le 3^k h'$ (as $k \ge 1$). $\qquad\blacksquare$

**Computed (Experiment 14).** Over the 1,446 labels of black pairs up to scale 1200 ($h' = 1, 5, 7, 11, 13$), the ratio $v_3(n - h')/\log_3 \max(|m_0|, h', 3)$ is at most $7$.

**Lemma 26.L (conditioning on a ballot prefix is monotone).** Let $P$ be the law of independent letters, odd with probability $\theta \in [0.6, 0.66]$, let $n_* \ge 1$ and $Q = P(\,\cdot \mid \text{the first } n_* \text{ letters form a ballot word})$. Let $\sigma$ be the position just after an odd letter (a stopping time), let $g', g''$ be the next two gaps and $g = g' + g''$, and write $x = a_\sigma \log_2 3 - \sigma$ for the height at $\sigma$.

- (a) For integers $2 \le \gamma \le \gamma'$: $\ Q(g \ge \gamma' \mid \mathcal{F}_\sigma) \le \dfrac{P(g \ge \gamma')}{P(g \ge \gamma)}\, Q(g \ge \gamma \mid \mathcal{F}_\sigma)$.
- (b) If $x > 1$, then $Q(g = 3 \mid \mathcal{F}_\sigma) \ge 2\theta^4(1-\theta) \ge 0.1$.

*Proof.* Let $\mathrm{Surv}$ be the event that the ballot condition holds at all positions from $\sigma + 1$ to $n_*$, and $s(n) = P(\mathrm{Surv} \mid \mathcal{F}_\sigma, g = n)$. Then $Q(g = n \mid \mathcal{F}_\sigma)$ is proportional to $P(g = n)\, s(n)$.

*$s$ is non-increasing.* Given $g = n$, the first gap $g'$ is uniform on $\{1, \dots, n-1\}$ and the letters after the second odd letter are independent of the gaps. Insert one more even letter, into the first gap with probability $g'/n$ and into the second otherwise: the new pair has $g = n + 1$ and its first gap is uniform on $\{1, \dots, n\}$, so this couples the two conditional laws. After the insertion point the new path is the old one delayed by one position and lowered by 1, so if the new path satisfies the ballot condition up to $n_*$ the old one does too (its last height is at least the previous one minus 1, which is positive). Hence $s(n+1) \le s(n)$.

(a) For a non-increasing $s$, $E[s(g) \mid g \ge \gamma'] \le E[s(g) \mid g \ge \gamma]$, which is the claim.

(b) Since $s \le s(2)$, $Q(g = 3 \mid \mathcal{F}_\sigma) \ge P(g = 3)\, s(3)/s(2)$, and $P(g = 3) = 2\theta^2(1-\theta)$. For $g = 2$ the path is $OO\omega$ with $\omega$ the later letters, at height $x + 1.17 + (\text{partial sums of } \omega)$. For the pair $(g', g'') = (2, 1)$ followed by two odd letters the path is $EOOOO\omega$: its first five heights are $x - 1, x - 0.42, x + 0.17, x + 0.75, x + 1.34$, all positive because $x > 1$, and afterwards it is above the path $OO\omega$ taken three positions earlier. So it survives whenever $OO\omega$ does, and $P(\mathrm{Surv} \mid g' = 2, g'' = 1) \ge \theta^2 s(2)$. The same holds for $(1, 2)$ (path $OEOOO\omega$, heights $x + 0.58, x - 0.42, x + 0.17, \dots$). Hence $s(3) \ge \theta^2 s(2)$. $\qquad\blacksquare$

**Lemma 26.M (after the start the barrier is rarely visited).** In the setting of Theorem 26.13, let $i_0 \ge 4$ and let $V$ be the event that $k_\nu = c_\nu$ for some $i_0 - 1 \le \nu \le \alpha/8$. Then $P(V \mid \mathcal{B}) \le C_5/\sqrt{i_0}$ with $C_5$ absolute.

*Proof.* Fix $\nu$ and put $j = c_\nu \le t/4$. On $\mathcal{B} \cap \{k_\nu = c_\nu\}$ the first $j$ letters form a ballot word with exactly $\nu$ odd letters and $0 < \nu \log_2 3 - j < 1$; call this event $\mathcal{B}^{(j)}$. The argument of Step 2 of the proof of Theorem 26.13, applied to the length $j$ with $j_1 = \lfloor j/4 \rfloor$ and $j_2 = \lfloor j/2 \rfloor$ (Lemma 26.I holds for all lengths up to $t + 3$; it needs $j \ge 4$, which holds since $j \ge c_3 = 4$), gives $P(\mathcal{B}^{(j)}) \le P(\mathcal{B}_1^{(j)})\, \sup P(\mathcal{B}_3^{(j)} \mid \mathcal{F}_{j_2}) \le C_6\, j^{-3/2}$. From a height below 1 at position $j$, three odd letters from the origin lead to a higher point, so the probability of satisfying the ballot condition from $j$ to $t_2 = \lfloor t/2 \rfloor$ is at most $\theta^{-3} C_1/\sqrt{t_2 - j}$ by Lemma 26.I(a). Finally $P(\mathcal{B}_3 \mid \mathcal{F}_{t_2}) \le C_2/t$. Multiplying, and dividing by $P(\mathcal{B}) \ge 1/(\sqrt 2\, t^{3/2})$: $\ P(k_\nu = c_\nu \mid \mathcal{B}) \le C j^{-3/2} \le C \nu^{-3/2}$. Sum over $\nu \ge i_0 - 1$. $\qquad\blacksquare$

**Theorem 26.20 (effective, with a rate; given (P)).** There is an effectively computable absolute constant $c_* > 0$, and for every $A \ge 1$ an effectively computable $K_0(A)$, such that for all $K \ge K_0(A)$, all $h = 3^e h' \le K^A$ with $h'$ coprime to 6, and all integers $t, s, \alpha$ with $K - \sqrt K \le t \le K$, $|s| \le \sqrt K$, $0 < \alpha \log_2 3 - t < 3$,
$$\big| F_{t,\alpha}(h\, 2^s) \big| \le |B(t,\alpha)|\, \exp\Big( - c_* \frac{\log K}{\log\log K} \Big) .$$

*Proof.* Keep $\theta$, $P$, $\mathcal{B}$, $J_i$, $\Omega$, $\varepsilon_0 = 2^{-10}$ and the colours and labels of the proof of Theorem 26.13. Let $t_2 = \lfloor t/2 \rfloor$, let $\mathcal{B}_2$ be the event that the first $t_2$ letters form a ballot word, and $Q = P(\,\cdot \mid \mathcal{B}_2)$.

*Step 1 (conditioning on the class costs a constant, now from the start).* As in Step 2 of Theorem 26.13, $P(\mathcal{B}) \ge 1/(\sqrt 2\, t^{3/2})$, $P(\mathcal{B}_3 \mid \mathcal{F}_{t_2}) \le C_2/t$ and, by Lemma 26.I(a), $P(\mathcal{B}_2) \le C_1/\sqrt{t_2}$. Since $\mathcal{B} \subset \mathcal{B}_2 \cap \mathcal{B}_3$, for every $A \in \mathcal{F}_{t_2}$
$$P(A \cap \mathcal{B}) \le \frac{C_2}{t}\, P(A \cap \mathcal{B}_2), \qquad\text{so}\qquad P(A \mid \mathcal{B}) \le C_3'\, Q(A), \quad C_3' = 2.1\, C_1 C_2 . \tag{5.5}$$
The difference from (5.3) is that nothing is lost for events near the start of the word; the price is that the letters are not independent under $Q$, which Lemma 26.L handles.

*Step 2 (the chain, on a logarithmic scale).* Let $i_0$ be the least odd integer $\ge \sqrt K$ (so $i_0 > e$ for large $K$), $i_1 = \lfloor \alpha/8 \rfloor$, $N = \lfloor (i_1 - i_0)/2 \rfloor$, and for $0 \le \nu < N$ let $p_\nu = (i, k_{i-1} + 1)$ with $i = i_0 + 2\nu$, $g^{(\nu)} = k_{i+1} - k_{i-1}$, and $\mathcal{G}_\nu$ the field of the letters up to position $k_{i-1}$ inclusive. On $\Omega$, $k_{i_1 + 1} \le (\alpha/8 + 1) \log_2 3 + \tfrac12 K^{2/3} < t_2$. Exits and bad exits are defined as in Step 3 of Theorem 26.13, and the two deterministic facts stand: with $\gamma = \lceil \log_2 (9\varepsilon_0/\rho) \rceil$, $g^{(\nu)} \ge \gamma$ forces an exit and a bad exit forces $g^{(\nu)} \ge \gamma + 6$. By Lemma 26.L(a) with $n_* = t_2$ and $\sigma = k_{i-1} + 1$,
$$Q(\text{bad exit at } \nu \mid \mathcal{G}_\nu) \le q\, Q(\text{exit at } \nu \mid \mathcal{G}_\nu), \qquad q < 0.012,$$
and the Claim of Theorem 26.13 holds under $Q$ with the same proof (it uses only this inequality and measurability).

*Step 3 (many blocks).* A black chain point $(k, B)$ has $k = i + 1 - e$ and $B + k \log_2 3 \le K + K^{2/3} \le 2K$. Put $U_\nu = i_0 + 2\nu + 1 - e + \log_3 h' \ge 1$. By Lemma 26.K a maximal block of black points with a common label, from $\nu_a$ to $\nu_b$, has $U_{\nu_b} \le (\Lambda + 1) U_{\nu_a}$. Cut the chain into *items*: the maximal blocks and the single white points. Passing an item multiplies $U$ by at most $\Lambda + 3$, so the number of items is at least
$$M = \frac{\log (U_N/U_0)}{\log(\Lambda + 3)} \ge \frac{\tfrac12 \log K - \log 14}{\log(\Lambda + 3)}$$
for large $K$, because $U_N \ge \alpha/8 - 3 - e$ and $U_0 \le \sqrt K + 3 + A \log_3 K$. Let $z = \lfloor (M - 2)/120 \rfloor$ and let $N_W$ be the number of white chain points. If $N_W < 40z$ there are at least $M - 40z$ blocks, each of which except the last ends in an exit, so at least $80z$ exits are followed by a chain point; an exit that is not bad is followed by a white point, so at most $N_W < 40z$ of them are not bad. By the Claim with $r_0 = 80z$,
$$Q(N_W < 40 z) \le \binom{80z}{40z} q^{40z} \le (4q)^{40z} \le 10^{-52 z} .$$

*Step 4 (good indices).* Call $i = i_0 + 2\nu$ *good* if $p_\nu$ is white, $k_{i-1} + 2 \le c_i$ and $g^{(\nu)} = 3$. For a good index of a word in $\mathcal{B} \cap \Omega$: $j = k_{i-1} + 1$ and $j + 1$ lie in $J_i$ (so the point is genuinely white) and in $I_i$, and $|I_i| \le k_{i+1} - k_{i-1} - 1 = 2$, so $\rho_i \le \exp(-4\varepsilon_0^2)$ by Lemma 26.E. The condition $k_{i-1} + 2 \le c_i$ says that the height $x$ at $\sigma = k_{i-1} + 1$ exceeds 1, and on $\{k_{i_1+1} < t_2\}$ it holds at every chain index outside the event $V$ of Lemma 26.M: under $Q$ the ballot condition holds up to $t_2$, so $k_{i-1} \le c_{i-1}$, and if $k_{i-1} < c_{i-1}$ then $k_{i-1} + 2 \le c_{i-1} + 1 \le c_i$. By Lemma 26.L(b), at each white chain point with $x > 1$ the event $g^{(\nu)} = 3$ has $Q$-probability at least $0.1$ given $\mathcal{G}_\nu$, and it is $\mathcal{G}_{\nu+1}$-measurable; so the number of successes among the first $40z$ such points is stochastically above a binomial, and is below $z$ with probability at most $e^{-1.1 z}$ (Chernoff). Let $N_g$ be the number of good indices and $A = \{k_{i_1+1} < t_2\} \cap V^c \cap \{N_g < z\} \in \mathcal{F}_{t_2}$. On $\{k_{i_1+1} < t_2\} \cap V^c \cap \{N_W \ge 40z\}$ there are $40z$ white chain points with $x > 1$, so
$$Q(A) \le 10^{-52z} + e^{-1.1z} .$$

*Step 5.* By Lemma 26.E, (5.5), Lemma 26.M and $\Omega \subset \{k_{i_1+1} < t_2\}$,
$$\frac{|F_{t,\alpha}(h 2^s)|}{|B(t,\alpha)|} \le e^{-4\varepsilon_0^2 z} + P(\Omega^c \mid \mathcal{B}) + P(V \mid \mathcal{B}) + P(A \mid \mathcal{B}) \le e^{-2^{-18} z} + 3K^{5/2} e^{-K^{1/3}/12} + C_5 K^{-1/4} + C_3' \big( 10^{-52z} + e^{-1.1z} \big).$$
Since $\log(\Lambda + 3) \le 3 \log\log K$ for large $K$, $z \ge \log K/(750 \log\log K)$, so the first term is at most $\exp(-5.09 \cdot 10^{-9} \log K/\log\log K)$ and the others are of smaller order; the sum is at most $\exp(-4 \cdot 10^{-9} \log K/\log\log K)$ for large $K$, which gives $c_* = 4 \cdot 10^{-9}$. $\qquad\blacksquare$

**Corollary 26.21 (effective; given (P)).** Write $\delta_K = \exp(-c_* \log K/\log\log K)$. For every $A$ and all $K \ge K_0'(A)$, effectively:

- (a) $|\hat\mu_K(l)| \le 3\, l\, \delta_K$ for $1 \le l \le K^A$;
- (b) $D_K \le C \sqrt{\delta_K}$, and $W(K - j, j) = \big(2^{-j} + O(\sqrt{\delta_K})\big) |S_K|$ for every $j \ge 0$: the first-order coin model at every length, meaningful for $j \le c \log K/\log\log K$;
- (c) $E(X) \le C\, X^{1-\eta} (\log X)^{-3/2} \exp\big( - c' \log\log X/\log\log\log X \big)$ for $X \ge X_0$, with $c' = \eta c_*/3$.

*Proof.* (a) The decomposition in the proof of Corollary 26.10(a) writes $M_K(l)$, $l = 2^\mu l'$, as a combination of sums $F_{t,\alpha}(l' 2^\sigma)$ over classes $\mathrm{Low}_t$ with $K - \mu - 1 \le t \le K - 1$, $-1 \le \sigma \le \mu$, of total weight at most $2^{\mu+1} |S_K| \le 2l |S_K|$, with relative errors $O(lK/2^t)$; here $\mu \le A \log_2 K \le \sqrt K - 1$ and $l' \le K^A$, so Theorem 26.20 applies to each. (b) Erdős–Turán with $H = \delta_K^{-1/2}$ frequencies: $D_K \le C/H + C \sum_{l \le H} |\hat\mu_K(l)|/l \le C/H + 3CH\delta_K$. (c) As in Corollary 26.14(c), $E(2^K) \le W(K, j) + (K+j)^{14.3}$ and, by (b) at length $K + j$ and Corollary 26.12(c),
$$W(K, j) \le \big(2^{-j} + C\sqrt{\delta_K}\big) |S_{K+j}| \le \tfrac Cc \big( 2^{-\eta j} + C 2^{(1-\eta) j} \sqrt{\delta_K} \big) |S_K| .$$
Take $2^{j} \approx \delta_K^{-1/2}$: both terms are $O(\delta_K^{\eta/2})$. Then Corollary 26.12(a) and the monotonicity of $E$. $\qquad\blacksquare$

**What this is.**

- The first statement of this stage that holds at **every** large length, with a **rate**, **effectively**, and with no unproved hypothesis beyond (P), a published theorem quoted at second hand (Note on sources): Theorem 26.13 had no rate and no computable threshold, Theorem 26.9 assumed Statement T. It is uniform in the frequency up to $K^A$, which Theorem 26.13 was not, and that is what gives the discrepancy a rate.
- In (c), an effective saving against Corollary 26.12(b) by the factor $(\log X)^{-c'/\log\log\log X}$, which tends to zero more slowly than any fixed power of $\log X$.
- The mechanism: near the start of the path the triangles are short for an effective reason (Lemma 26.K), and the ballot conditioning there, although it destroys independence, keeps the two one-sided properties the argument needs (Lemma 26.L). Visits to the barrier near the start are handled separately (Lemma 26.M); that term, $C_5 K^{-1/4}$, is the largest error after the main one.

**What this is not.**

- A strong rate. The saving is smaller than any fixed power of $\log X$; Statement T would give every power (Corollary 26.10), and the truth appears to be a power of $X$ (Section 6). The constants are absurd: $c_* = 4 \cdot 10^{-9}$, so the bound is below $\tfrac12$ only for $\log K/\log\log K > 10^8$.
- Independent of the literature: it rests on (P), a published theorem that is quoted here from three later papers, not proved and not read in the original.
- A statement about any single integer. The Global Carry is not approached.

## 6. Numerics: the truth is square-root cancellation

[`ballot_equidist.c`](ballot_equidist.c) enumerates $S_K$ by lifting, with 128-bit endpoints, for all $K \le 44$ in one depth-first pass ($1.6 \cdot 10^{11}$ tree nodes, 1,244 s on four threads), and records for each $K$ the histogram of the top 14 bits, direct Fourier sums, and the sums of Theorem 26.3. [`ballot_equidist_lab.py`](ballot_equidist_lab.py) reads [`ballot_equidist_data.txt`](ballot_equidist_data.txt) and asserts the checks. This part was written and run by a programming agent; the numbers below are its report, spot-checked here only through $|S_K|$ for $K \le 24$ and the recursion of Theorem 26.3.

| $K$ | $|S_K|$ | $\max_{l \le 256} |\hat\mu_K(l)|$ | $\times \sqrt{|S_K|}$ | $\chi^2/\text{dof}$ at $2^{-8}$ | $D^* \sqrt{|S_K|}$ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 20 | 27,328 | $2.43 \cdot 10^{-2}$ | 4.02 | 0.19 | 0.36 |
| 28 | 3,524,586 | $2.34 \cdot 10^{-3}$ | 4.39 | 0.28 | 0.18 |
| 36 | 527,682,754 | $7.98 \cdot 10^{-5}$ | 1.83 | 0.08 | 0.10 |
| 40 | 6,402,835,000 | $1.97 \cdot 10^{-5}$ | 1.58 | 0.07 | 0.16 |
| 44 | 83,401,400,116 | $4.97 \cdot 10^{-6}$ | 1.43 | 0.08 | 0.14 |

- **Rate.** $\log_2 \max|\hat\mu_K|$ falls by $0.499$ per unit of $K$ over $K = 20..44$; the square-root prediction from $|S_K|$ is $0.450$. The product $\max|\hat\mu| \sqrt{|S_K|}$ stays between 1.3 and 6.0 and does not grow.
- **No bias.** No bin, frequency or sign persists across $K$. At fine scales the set is *more* regular than a random set of the same size ($\chi^2/\text{dof}$ well below 1, star discrepancy times $\sqrt N$ around 0.1–0.4 against about 0.87 for a random set). That is what the lifting structure predicts: lifting is the inverse doubling map and only the deaths inject noise.
- **The lowest class.** It is empty for 12 of the 33 lengths (then $S_{K+1} = S_K \cup (S_K + 2^K)$ and every odd coefficient at $K+1$ is exactly 0). When non-empty, its sign-twisted sums of Theorem 26.3 are at or below the random-sign level.
- **Validation.** Exact agreement with a brute force over all $r < 2^{22}$ (counts, histograms), with $|S_K|$ from `survival_hist_36.txt` for $K \le 36$, and with the recursion of Theorem 26.3 to $10^{-14}$.
- **Not verified.** One implementation above $K = 22$. The star discrepancy is measured on a $2^{-14}$ grid. Consecutive $K$ are strongly dependent, so the sign counts are not independent trials.

In the language of Section 4 the data are consistent with $H(\gamma)$ at $\gamma$ close to $(1-\eta)/2$, the exponent $0.905$. Theorem 26.6 proves a mean-square bound of size $X^{-0.129}$ where the data show $|S_K|^{-1} \approx 2^{-0.95 K}$.

## 7. Why Tao's proof does not transfer

A reading agent read the TeX source of arXiv:1909.03562 (Sections 1.2–1.4, 2, 5, 6, 7) and reported with line references; the first bullet was derived here independently before that report arrived. A second reader then checked every claim below against version 7 of the paper (numbering as in v7) and ran its own computations; its corrections are incorporated and listed in Section 10.

- **The ballot set is at the critical drift.** Tao's Section 7 reduces the Fourier decay to a two-dimensional renewal process, the walk $(j, b_1 + \dots + b_j)$ of pair sums $b_j = a_{2j-1} + a_{2j}$ observed at the times with $b_j = 3$ (holding time of mean $(4, 16)$, his Lemma 7.6), which must meet many "white" points. The "black" points form triangles whose slanted side has slope $\log_2 9$ and which are separated by at least $\tfrac{1}{10}\log(1/\varepsilon)$ (his Lemma 7.4). Under Tao's law the process advances by $E(a_1 + a_2) = 4 > \log_2 9 = 3.17$ per step and tends to leave a triangle through its top. The measure for which ballot words are typical has gaps of mean $\log_2 3$, so the process advances by exactly $\log_2 9$: it moves **parallel** to the slanted side, with no drift across it. The same happens for Tao's own law conditioned on the total $K \approx n \log_2 3$, which is the same measure.
- **Three steps use the strict inequality.** Case 2 of his Proposition 7.8 and his Lemma 7.10 use $\tfrac14 \log 9 < \log 2$; Case 3 uses its quantitative form $\tfrac14 \log_2 9 = 0.7925 < 0.8$. Case 2 can be repaired at zero drift (stop at the first exit from the triangle through any side; that point is within $O(1)$ of the triangle, hence white). Case 3 cannot be repaired as written: a walk started at depth $\sigma \gg \sqrt m$ below the slanted side of a triangle that reaches the end of the strip stays black for all but about $\sigma/\log 9$ of the remaining $m$ columns, and the weight in his induction then loses a factor up to $(m/\sigma)^A$, which boundedly many further white points cannot repay. Such triangles occur in every column over a period of the second coordinate, because 2 is a primitive root modulo powers of 3 (a deduction made here, not a statement of Tao's), and his induction takes a supremum over that coordinate.
- **What fails is the majorant, uniformly in the frequency.** The second reader's Monte Carlo on Tao's majorant (his (7.5), absolute values taken after pairing) at the frequency $\xi = 2^{l_0 - 1}$ with $l_0 \approx n \log_2 3 - 2\sqrt n$, which puts one near-maximal triangle along the critical path: at the critical tilt the majorant is about $0.155$, $0.094$, $0.072$ at $n = 60, 120, 240$ (with about 2 to 3 white points met), against $1.7 \cdot 10^{-7}$ under Tao's law at $n = 240$ and $1.3 \cdot 10^{-17}$ at the critical tilt for $\xi = 1$. At most 4000 samples, $n \le 240$: evidence, not proof. This is the same mechanism as Proposition 26.19 (a frequency that is a power of 2 near the critical line), found independently. It shows that *this proof* fails, not that the decay is false.
- **What survives.** The reduction to pairs and the triangle structure (both deterministic), and the cancellation at white points. Conditioning on the total keeps the split of each pair uniform and independent. Conditioning on the ballot event keeps it independent but truncates it at barrier visits, where the cancellation gives nothing (Lemma 26.D(c); this is why Theorem 26.9 counts barrier visits).
- **Independent confirmation.** Gonçalves–Greenfeld–Madrid (arXiv:2111.06170, Theorem 1.6) abstract Tao's argument into a renewal theorem whose hypothesis (iii) is "walk slope greater than triangle slope"; in their family of maps this is the condition $q < p^{p/(p-1)}$, and the critical case cannot occur for coprime integers $p, q$.
- **What a proof would need.** For the fixed frequencies used in this stage, the traps are Diophantine accidents along the band the ballot path visits, and the input needed is control of the near-coincidences of $h 2^{-B}$ modulo $3^k$: Statement T (Section 5.7) for a rate, Ridout's theorem for the qualitative result of Section 5.10. Linear forms in logarithms (Baker's theorem, which Tao mentions in his Remark 7.5 and does not use) exclude only near-maximal coincidences. Sections 5.8 and 5.10 are adaptations of Tao's pairing in which arithmetic replaces the drift.
- **Literature search.** Restricted to the arXiv listing (the web search was unavailable): nothing found on improved decay for Syracuse characteristic functions, on tilted Syracuse variables, on improvements of the $X^{1-\eta}$ bound, or on the archimedean position of residues with long stopping time. "Not found", not "does not exist". Found later by the second reader and not read in full here: a 2026 preprint of Toguchi with exact computations of the extremal Fourier coefficient of the Syracuse variable under Tao's law to $n = 21$ (a fit $n^{-2.1}$, extremal frequency a power of 2); its value at $n = 16$ agrees with the table below.

[`tilted_syracuse_lab.py`](tilted_syracuse_lab.py) (programming agent; exact law of $F_n$ on $\mathbb{Z}/3^n$ to $n = 16$, validated against direct enumeration for $n \le 6$) adds three facts for independent gaps with $P(b = k) = \theta (1-\theta)^{k-1}$.

| at $n = 16$ | $\theta = 1/2$ (Tao) | $\theta^* = \log_3 2$ (critical) | $\theta = 0.75$ |
| :--- | ---: | ---: | ---: |
| $\sup_{3 \nmid \xi} |\varphi_n(\xi)|$, fitted rate per level | $1.44 \cdot 10^{-2}$, 0.853 | $9.38 \cdot 10^{-2}$, 0.919 | $2.92 \cdot 10^{-1}$, 0.962 |
| $\mathrm{Osc}_{n-1,n}$, last ratio | 0.112, 0.929 | 0.429, 0.984 | 0.780, 0.998 |
| star discrepancy of $F_n/3^n$, fitted rate | $1.3 \cdot 10^{-4}$, 0.62 | $2.0 \cdot 10^{-3}$, 0.71 | $1.7 \cdot 10^{-2}$, 0.78 |

- The supremum of the characteristic function still decays at the critical tilt, more slowly than for Tao's law, and its rate is still drifting at $n = 16$. "Fitted rate per level" is a ratio over $n \le 16$ and is not evidence of exponential decay: under Tao's law the data to $n = 21$ fit a power law equally well.
- The archimedean law of $F_n/3^n$ converges to Lebesgue measure for all three $\theta$.
- **Fine-scale mixing in $L^1$ fails at the critical tilt,** at the 3-adic scales $m < \eta n - O(1)$ (Tao's Proposition 1.14 asks for every $1 \le m \le n$). The entropy of one gap is $h(\theta) = H(\theta)/\theta$, which is below $\ln 3$ exactly when $\theta > 0.609$. At $\theta^*$, $h/\ln 3 = H_2(\theta^*) = 1 - \eta = 0.94996$: the tilted Syracuse variable is concentrated on about $3^{(1-\eta) n}$ of the $3^n$ residues. This is the same $\eta$ as in the exceptional-set bound, seen from the 3-adic side, and it is why no argument that passes through total-variation mixing (Tao's route from his Proposition 1.17 to 1.14) can work for the ballot set. Fourier decay at single frequencies, and the archimedean equidistribution that Sections 4–5 need, are not excluded by it.

## 8. Where it stops

- **Proved:** the carry beyond the bit length is an equidistribution question for Syracuse residues (26.1, 26.2); its Fourier form splits over concatenation into prefix and suffix sums (26.5); on average over the length the equidistribution holds with a power saving (26.6, 26.7): mean-square Fourier coefficient $\ll X^{-0.129} (\log X)^4$, mean discrepancy $\ll X^{-0.06}$, numerically non-trivial only for $X$ beyond about $10^{17}$.
- **Observed:** it holds for every $K \le 44$ at the square-root level.
- **Not proved:** a rate for every $K$ (Hypothesis $H$ of Section 4, even in its logarithmic form). One route, via (5.1), is a bound on $\Phi_{s,\alpha}(\xi)$ at the single frequency $\xi = h 2^{-(K-s)}$ for some usable $s$; averaging over $K$ is what Theorem 26.6 uses instead. The prefix sums are of order 1 at some unit frequencies (Section 5.4, computed to $s = 23$), so a proof along this route must use the arithmetic of that particular frequency, or find cancellation in the suffix sums $\Psi_\alpha$ or across $\alpha$, which nothing here touches. The known technique for a single frequency is Tao's, and Section 7 shows it degenerates at exactly the drift the ballot set has.
- **Proved at every length, without a rate** (Section 5.10): each Fourier coefficient of the ballot set tends to 0 along all $K$, by Ridout's theorem in place of Statement T. Ineffective; the lengths at which it can fail lie in boundedly many windows of unknown position (Section 5.11).
- **At every length, effectively, with a weak rate** (Section 5.13; proved given a published 3-adic bound quoted at second hand, refereed once): linear forms in 3-adic logarithms bound the ratio of the last to the first column of a triangle, and the early columns of the path then meet about $\log K/\log\log K$ triangles. This gives $E(X) \ll X^{1-\eta} (\log X)^{-3/2 - c/\log\log\log X}$ with computable constants.
- **The every-length problem with a strong rate** (Sections 5.6–5.8): cancellation of the next-step parity against the address inside the lowest class, quantitatively. A power of $\log X$ follows from control of the near-coincidences of $2^{-B} \bmod 3^k$ (Statement T, by Theorem 26.9, at frequencies up to $K^A$). That arithmetic is not available, and some Diophantine input is necessary (Section 5.12).
- **Not touched:** any single integer. Everything here is an average over the $2^{(1-\eta)K}$ ballot residues. The Global Carry for one $n$ remains the statement that its residues $u$ shrink like $n/2^{K}$ for every $K$, which no equidistribution result can decide.

## 9. Reproduce

```
python3 topology-lab/averaged_carry_lab.py            # Sections 1-5, fourteen experiments, about 55 s (--quick: 4 s)
python3 topology-lab/tilted_syracuse_lab.py --max-n 15  # Section 7, about 3 s, 1.2 GB
python3 topology-lab/ballot_equidist_lab.py           # Section 6 from the stored data, about 2 s
cc -O3 -Wall -DKMAX=44 -o ballot_equidist topology-lab/ballot_equidist.c -lpthread && ./ballot_equidist > topology-lab/ballot_equidist_data.txt   # 21 min on 4 threads
```

## 10. Review

Sections 1–5 were refereed by an independent agent that did not use this lab's code (its own brute-force enumeration to $K = 22$, a second lifting enumeration to $K = 30$, and its own implementation of $A_e(s)$).

- **Verdicts.** 26.1, 26.2, 26.3, 26.5, Lemmas 26.A and 26.C: correct as written. 26.4, Lemma 26.B, 26.6, 26.7: correct after the corrections below, which are now in the text.
- **Gaps closed.**
  - Lemma 26.B was false as first stated for $\alpha_0$ with $3^{\alpha_0} < 2^s$ (690 counterexamples for $s \le 8$, none with $3^{\alpha_0} > 2^s$). The hypothesis is now explicit; the theorem only ever used such $\alpha_0$.
  - Step 5 of 26.6 used an entropy inequality in the wrong direction; the comparison class is now $\lfloor \beta^* s \rfloor$, for which it points the right way.
  - Step 3 of 26.6 did not justify the case $\alpha \le e$; one sentence added.
  - The second statement of 26.4 chose $j$ too small to give $(\log X)^{-A}$; now applied with $A' = (A+1)/\eta$.
- **Checks it ran.** $|\hat\nu_K(h)|^2 \le \sum_\alpha \pi_K(\alpha) f_\alpha(L)^2$ and $\pi_K(\alpha) \le |B(s,\alpha)| \omega_s(\alpha)$ pointwise for $s \le 14$, $K \le 30$, 11 values of $h$: no violation. Window means for $s \le 3$ and 11 values of $h$: no violation, but this range is vacuous ($A_e(s) \ge 1$ for $s \le 8$; the first non-trivial window needs $K > 13{,}000$). Its values of $A(s)$ agree with Section 5.3.
- **Where the slack is** (its computation, $s = 9$): the bound is $A = 0.991$; with the exact period mean in Step 3 it would be $0.617$; the true window mean of the right-hand side of Step 1 is $0.225$; the true $|\hat\nu_K|^2$ is about $1/|S_K|$. So almost all of the loss is in Step 1, which discards the suffix. The factor $3^e$ is pure loss. In fact $\max_\alpha \omega_s(\alpha) \approx 2 \cdot 2^{-cs}$ and $A(s) \approx s\, 2^{-cs}$, so the $s^4$ is loose.
- **Prose corrected on its advice.** The claim that this is "the first proved statement about parities beyond the bit length" was false: Tao's theorem (almost every orbit attains almost bounded values) concerns stretches of trajectory far longer than the bit length. The claim is now restricted to the count $W(K,j)$. The statements about the coin model and about $E(X)$ were cut back to what is proved.
- **Second review (Sections 5.5–5.8),** by another independent agent with its own code (brute force to $K = 20$, its own dynamic programme to $K = 3000$, a scan of Statement T's window to $K = 2000$).
  - *Verdicts.* 26.5′, 26.8, Lemmas 26.D, 26.E, 26.F: correct. Theorem 26.9: every line checked, no mathematical error found, seven presentation gaps (now closed: the conditioning includes $k_0$; the declared-white convention is in the definition of $Y_i$; $c_{i+1} \le c_i + 2$ and the stopping-time induction are written out; $K_0$ is said to be huge). Corollary 26.10: correct after aligning the hypothesis ($3^e \le K^A$).
  - *Claims cut back on its advice.* "Equivalent to cancellation in the lowest class" was exact only at odd frequencies. "A few percent at every length" was a computed range, not a theorem. "Trivial for small $j$" was numerically false beyond $j \approx 5$. The measurement of T used a narrower window than T's; its scan of the full window is now in Section 5.7. The unconditional baseline $(\log X)^{-3/2}$ is now acknowledged.
  - *Its assessment.* Not circular and not trivial, but close to Tao's pairing and renewal argument with arithmetic input replacing the drift.
- **Third review (Section 5.9),** by another independent agent with its own code (brute force to $K = 18$, exact recursion to $K = 3000$).
  - *Verdicts.* Theorem 26.11: correct; the identity was stated correctly but cited from memory, so the referee supplied the self-contained proof now in the text, which was then checked line by line here. Corollary 26.12: correct; three small gaps closed (uniformity of the Stirling step, evaluating the formal identity at a point, the two-line deduction of (b)).
  - *Claims cut back on its advice.* "The walk is non-lattice" was wrong (lattice, non-arithmetic). Non-convergence of the normalised count is numerical, not proved. The threshold in the last bullet of Section 5.9 is about 88 with the global constants.
  - *Literature.* Its search found the result in none of the sources it could read; several primary sources were not readable.
- **Fourth review (Section 5.10),** by another independent agent, briefed to look for a fatal error, with its own code (labels on 6,152 pairs of black points, the weighted identity to $t = 800$, exact class sums to $t = 260$, exact uniform sampling).
  - *Verdicts.* Ridout's theorem: quoted correctly; confirmed against the zbMATH review of the 1957 paper (rational $\xi$ allowed, no coprimality), not against the paper. Lemmas 26.G, 26.H, 26.I: correct. Theorem 26.13: every step checked, no error found; the device of Step 2 loses only a constant. Corollary 26.14: correct; part (c) rests on Theorem R of Stage 24, which this review did not re-examine.
  - *Corrections made.* The citation; positive $h$ with conjugation for negative frequencies; $n \le t + 3$ in Lemma 26.I; the definition of a conditional probability in Step 2; the count of odd letters in Step 5.
  - *Not verified by it.* Ridout's original paper; Mahler's use of $\xi = 1$; the literature (it knows of no earlier result of this kind but did not search).
- **Fifth review (Section 5.10, second reading),** by another independent agent, briefed to attack the statement before reading the proof, with its own code (a C enumeration of $S_K$ for every $K \le 40$, $6.4 \cdot 10^9$ residues at $K = 40$; exact dynamic programmes for $t \le 2999$).
  - *The conclusion, computed.* $\max_{l \le 7} |\hat\mu_K(l)|$ falls from $4.1 \cdot 10^{-3}$ at $K = 20$ to $3.8 \cdot 10^{-6}$ at $K = 40$ and stays below $1.15/\sqrt{|S_K|}$; the dyadic discrepancy at scales $1/4$ and $1/8$ is $1.6 \cdot 10^{-6}$ at $K = 40$; no residual pattern in $\{K \log_3 2\}$. The residues $2^K - 1$, $2^K - 5$, $2^K - 17$ (the negative cycles) are in $S_K$ for every $K$ checked, but are three points.
  - *The mechanism.* It could not construct a counter-scenario. The constant of inequality (5.3), computed exactly, is between $2.11$ and $2.13$ for ten values of $t$ from 200 to 2999, and the ratio $P(A \mid \mathcal{B})/\sup P(A \mid \mathcal{F}_{t_1})$ for four families of test events never exceeded $1.42$. The gain at a white candidate held in 30,284 sampled cases.
  - *Judgement.* "Proved, but two things must be fixed": the wording of the count in Step 4, and the dependence of the term $K^{14.3}$ on a form of Rhin's bound not checked at the source (now stated after Corollary 26.12; the conclusions do not depend on the exponent).
  - *Literature.* Not found in Lagarias's survey, Kontorovich–Sinai, Tao 2019 (which never uses Ridout or Mahler's method), the two annotated bibliographies (no occurrence of "Ridout" or "Roth"), or Winkler's papers. Not searched: the full texts of Terras, Everett, Korec, Applegate–Lagarias, Kontorovich–Lagarias. So "not found", not "new".
- **Source check (after the fifth review),** by a research agent: what the cited theorems say at the sources it could read.
  - *Ridout.* The 1957 paper is behind a paywall and was not read. Mahler's quotation of it in the same journal issue (read from the page scan) allows any non-zero algebraic target, separate prime lists for numerator and denominator, and no coprimality; Mahler himself uses the target 1. Kanado–Saito quote the same statement; Adamczewski, Bilu and Waldschmidt state the product form, the last two explicitly for rational targets. The deduction of Lemma 26.G is covered by each.
  - *Rhin.* The paper was not read. Simons–de Weger use its Proposition in the form $> H^{-13.3}$; range and constant unconfirmed (see the note after Corollary 26.12).
  - *Literature.* Search was partial (a rate limit cut it short). No 3x+1 paper using Ridout, the $p$-adic Roth theorem or the Subspace theorem was found in the arXiv index or in Lagarias's bibliographies. Closest: R. Stephan, arXiv 2607.11648, uses Ridout with $S = \{2, 3\}$ and rational targets for powers of $3/2$, without mention of the 3x+1 map.
- **Sixth review (Section 5.11),** an adversarial reading with its own scripts (exact checks of the three local computations on 41,978 integers, a reproduction of the depth scan, Lemma 26.J on 9,822 pairs) and a reading of pages 225–229 of Evertse's paper. Verdict: Lemma 26.J and Corollary 26.16 correct; Proposition 26.15, Proposition 26.17 and Corollary 26.18 correct after fixes. Corrections made:
  - the quotation of Evertse had the wrong height ($\max(|p|,|q|)$ instead of the Euclidean one) and omitted that $S$ must contain the infinite place; the proof of Proposition 26.17 was redone with the right height (constant $9.6\,h'$, still below the threshold $27h'$);
  - $K_1$ in Proposition 26.15 depends on $e$ as well as $\eta$;
  - "$w < \Delta_K/3.17$" replaced by $w < \Delta_K/(2\log_2 3)$;
  - the "trivial bound $1.2K$" was wrong (it is $0.6K + 1$), and the sentence about Baker's method had no basis and is removed;
  - the comparison with Corollary 26.7 was misstated and is rewritten;
  - "computable" means computable in principle: the constants behind $z(\eta)$ were never evaluated.
- **Second reading of Section 7,** by an independent reader against version 7 of Tao's paper and arXiv:2111.06170, with its own scripts. Verdict: the account of Tao's paper is mostly accurate and the obstruction is real, but stated too loosely in three places and inconsistent with Sections 5.7–5.10. Corrections made:
  - three steps, not two, use the strict inequality (Case 2 as well; it can be repaired, Case 3 cannot as written);
  - "leaves each triangle through its top" and "stays inside for the whole remaining range" were overstated and are replaced by the precise statements;
  - the cancellation at white points is not uniform under the ballot conditioning (truncation at barrier visits);
  - "Baker-type bounds … new input, not an adaptation" contradicted Sections 5.8 and 5.10 and is rewritten: for fixed frequencies the missing input is Statement T or Ridout's theorem;
  - added: the failure sits in Tao's majorant, uniformly in the frequency (the reader's Monte Carlo, $n \le 240$), and the "fitted rate per level" is not evidence of exponential decay.
  - Not checked by the reader: the rest of the table of Section 7 beyond one entry, the journal version of Tao's paper, and several 2026 follow-ups it found but did not read.
- **Source check for Section 5.13.** A reading agent could not obtain Bugeaud–Laurent (1996) and read three papers that quote its two-logarithm theorem (Bennett–Bugeaud, Theorem 2.1; Pink–Ziegler, Theorem 2; arXiv 2606.18500, Theorem 2.3), which differ in the general case and agree when $D = f = 1$, and two quotations of Yu's 2007 bound. It carried out the specialisation that gives (P) with $C_P = 5430$ and tested it on 7,914 triples in exact arithmetic (no violation). Its literature search for earlier uses of $p$-adic linear forms on the $3x+1$ problem found none and was partial.
- **Seventh review (Section 5.13),** an adversarial reading with its own scripts, taking (P) as given. *Verdicts:* Lemmas 26.K, 26.L, 26.M, every step of Theorem 26.20 and all three parts of Corollary 26.21 correct; every step proved under the product law in Theorem 26.13 is either re-proved under $Q$ or evaluated under $P(\cdot \mid \mathcal{B})$; no contradiction with Section 5.12 (a frequency $m 2^t$ cannot be written as $h 2^s$ with $h \le K^A$, $|s| \le \sqrt K$, by (P) itself). *Its own computations:* Lemma 26.L(a),(b) and the monotonicity of $s$ by an exact dynamic programme that does not use the coupling, on every reachable state for five prefix lengths and four values of $\theta$ (no failure; the least value of $Q(g = 3)$ at height above 1 is $0.288$ against the bound $0.104$); Experiment 14's label count and largest ratio reproduced (1,446 and $7.000$); the constants $q$, $(4q)^{40}$, the Chernoff margin, $C_P$ (tight at $B = 3$: $5429.98$). *Corrections applied:* "without an unproved hypothesis" qualified; the description of the mechanism narrowed to what Lemma 26.L proves; the factor spanned by the columns; the one-line bound and the condition $j \ge 4$ in Lemma 26.M; the event on which "height above 1 outside $V$" is used; $c_* = 4 \cdot 10^{-9}$ in place of $5 \cdot 10^{-9}$; pointers from Sections 0, 5.10 and 5.11, which called the every-length result ineffective. *Not checked by it:* (P) at its sources, and the inputs it took from earlier reviews (the constants of Lemma 26.I, the bound for $\Omega$, Theorem R).
- **Not reviewed:** Section 5.12 (written after the sixth review; its mechanism agrees with the second reader's independent trap frequency) and Section 6 beyond $K = 40$ (the fifth review's own enumeration reproduces square-root cancellation of $\hat\mu_K$ for every $K \le 40$; the range $41 \le K \le 44$ and the other statistics of Section 6 have one implementation). Theorem 26.13 has had two independent readings, Theorem 26.9 one. Ridout's 1957 paper itself remains unread; its statement is confirmed at Mahler's quotation and four later sources (source check above).

