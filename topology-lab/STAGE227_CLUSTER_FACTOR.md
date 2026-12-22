# Stage 227: The Cluster Factor, Root-of-Unity Probes, and the Liouville Gap

**Neither the Collatz conjecture nor Erdős's ternary conjecture is proved here.**
Lab: [`stage227_cluster_factor_lab.py`](stage227_cluster_factor_lab.py), pure Python, `exit 0`, `total_errors=0`, 29 checks, about 5 s. It imports four helpers from the Stage 226 lab. No Lean this stage.

Notation: $P(z) = \sum_j a_j z^j$ with $a_j \in \{0,1\}$, $a_0 = a_D = 1$, $s = P(1)$. The base is $g$ ($g = \pm 3$ for Erdős), $p$ is a prime not dividing $g$, the roots $\alpha_k$ are taken in $\mathbb{C}_p$, and $v_k = v_p(g - \alpha_k)$. $C$ is the set of integers with ternary digits in $\{0,1\}$.

## 0. Verdicts

| Question | Result | G1 | G2 | G3 |
|---|---|---|---|---|
| E1: does height 1 give any gain below the Liouville exponent $\log_2 3$ at $\pm 3$? | **no, by this family of arguments** (§1, §2): the only points where every 0/1 polynomial is small are roots of unity, and the closest one to $g$ is at depth $t_p = v_p(g^{p-1}-1)$. A gain $\varepsilon$ is the same statement as "the odd part of $P(3)$ is at least $3^{\varepsilon D}$" | fails for the reformulation: it restates the conjecture | fails: §1 holds at every prime | fails |
| Correction to Stage 226 | its concentration theorem is **not special to $p = 2$**: with the root of unity $\omega(g) \in \mathbb{Z}_p$ as probe it holds at every prime (§1) | | so G2 fails outright, not "weak" | |
| E2: is the cluster factor of a near-record word special? | **no** (§3): 147 near-record words, $L \le 38$; the cluster is one root in $\mathbb{Q}_2$ plus, about half the time in base 3, the exact root $-1$; small-scale anatomy and rational approximations match the controls | — | — | — |
| Siblings | the census is richer than "5 and 7": $11^n \in C$ for $n = 0, 2, 6$ and $13^n, 271^n \in C$ for $n = 0, 1, 3$ (§4). Their third solutions are cubes, and cubes that stay in $C$ form proved infinite families (§5); $256 = 4^4$ is the only fourth power found | | new test bed | |

The $\mathbb{C}_2$ root-clustering line is closed at walls W3 and W4.

## 1. The probe theorem at every prime (proved)

**Probe lemma.** For any $\beta \in \mathbb{C}_p$ with $v_p(g - \beta) = t$ and any $P \in \mathbb{Z}[z]$ with leading coefficient $a_D$:
$$\sum_k \min(v_k, t) \le v_p(P(\beta)) - v_p(a_D).$$
*Proof.* $P(\beta) = a_D \prod_k (\beta - \alpha_k)$ and $v_p(\beta - \alpha_k) \ge \min(t, v_k)$. ∎

**The probe $\omega(g)$.** Let $\omega = \lim g^{p^m} \in \mathbb{Z}_p$ ($p$ odd), the root of unity of order $e = \mathrm{ord}_p(g)$ congruent to $g$; for $p = 2$ let $\omega = \pm 1 \equiv g \pmod 4$. Its depth is
$$t_p = v_p(g - \omega) = v_p(g^{p-1} - 1) \quad (p \text{ odd}), \qquad t_2 = \max(v_2(g-1), v_2(g+1)).$$
(E-B1: 13 pairs $(g,p)$.)

**Theorem 1.** Let $P$ have non-negative integer coefficients and $P(\zeta_e) \ne 0$. Then
$$\sum_k \min(v_k, t_p) \;\le\; v_p(P(\omega)) - v_p(a_D) \;\le\; v_p\bigl(N_{\mathbb{Q}(\zeta_e)/\mathbb{Q}} P(\zeta_e)\bigr) \;\le\; \varphi(e)\,\log_p P(1).$$
*Proof.* The first step is the probe lemma. $\omega$ is the image of $\zeta_e$ under one embedding $\mathbb{Q}(\zeta_e) \to \mathbb{Q}_p$, and every other embedding gives a non-negative valuation, so $v_p(P(\omega)) \le v_p(N)$. $N$ is a non-zero integer and $|P(\zeta)| \le P(1)$ at each of the $\varphi(e)$ complex embeddings. ∎

For a 0/1 polynomial the right side is at most $\varphi(e)\log_p(D+1)$. So if $P(g) = \pm p^n m$ with $p \nmid m$, all of $n$ except $\varphi(e)\log_p(D+1)$ sits on at most $\varphi(e)\log_p(D+1)/t_p$ roots.

- $p = 2$, $g = 3$: $\omega = -1$, $t_2 = 2$, $\varphi = 1$. This is Stage 226's bound at $-1$; its bound at $+1$ is the twist $-\omega$ at depth 1.
- $p = 5$: $e = 4$, bound $2\log_5(D+1)$. $p = 7$: $e = 6$, bound $2\log_7(D+1)$. $p = 13$: $e = 3$.
- $p = 11$: $3^5 = 243 = 2 \cdot 11^2 + 1$, so $t_{11} = 2$: the pair $(3, 11)$ is a Wieferich pair and has the same depth as $(3, 2)$.

E-B2 checks all three inequalities on 26,439 cases (every 0/1 polynomial of degree $\le 12$ at seven pairs $(g,p)$, zero violations; $P(\zeta_e) = 0$ in 2,226 further cases, which the theorem excludes). Largest mass $\sum_k \min(v_k, t_p)$ at degrees 4, 8, 12 against the bound, over the cases with $P(\zeta_e) \ne 0$:

| $(g, p)$ | $t_p$ | largest mass | bound $\varphi(e)\log_p(D+1)$ |
|---|---|---|---|
| $(3, 2)$ | 2 | 1, 2, 2 | 2.32, 3.17, 3.70 |
| $(3, 5)$ | 1 | 1, 1, 1 | 2.00, 2.73, 3.19 |
| $(3, 7)$ | 1 | 0, 1, 1 | 1.65, 2.26, 2.64 |
| $(3, 11)$ | 2 | 0, 1, 1 | 2.68, 3.67, 4.28 |
| $(3, 13)$ | 1 | 0, 0, 1 | 1.25, 1.71, 2.00 |

The bound is never attained at these degrees. Larger masses occur only when $\Phi_e \mid P$, that is, when the probe is itself a root (§4).

**Correction to Stage 226 §2.** That section said the argument "needs an integer in the residue disc" and so "forces $p = 2$", leaving $5^n$ and $7^n$ with a bound linear in $D$. That is wrong: the probe need not be an integer. With $\omega(3) \in \mathbb{Z}_5$ (a square root of $-1$) the same theorem holds for $5^n$, and likewise for every prime. Concentration is a property of 0/1 polynomials at every prime, so it cannot separate $2^n$ from its siblings. E-B5 also supplies the base-5 check that Stage 226 left open (4,372 polynomials with digits $\{0,1,2\}$, zero violations).

## 2. Why the method stops at depth $t_p$ (proved)

**Proposition 2 (probes are roots of unity).** Let $\beta \ne 0$ be an algebraic integer all of whose complex conjugates lie in the closed unit disc, embedded in $\mathbb{C}_p$ with $v_p(g - \beta) > 0$. Then $\beta = \omega\varepsilon$ with $\varepsilon$ a root of unity of order $p^j$, and
$$v_p(g - \beta) = t_p \ \ (j = 0), \qquad v_p(g - \beta) = \frac{1}{p^{j-1}(p-1)} \ \ (j \ge 1).$$
*Proof.* Kronecker's theorem makes $\beta$ a root of unity. Reduction modulo $p$ is injective on roots of unity of order prime to $p$, so the prime-to-$p$ part of $\beta$ is $\omega$. For $\varepsilon$ of order $p^j$, $v_p(1 - \varepsilon) = 1/\varphi(p^j) < t_p$, and $g - \omega\varepsilon = (g - \omega) + \omega(1 - \varepsilon)$. ∎ (E-B3: $v_p(\Phi_m(g)) > 0$ only for $m = e p^j$, with value $t_p$ at $j = 0$ and 1 at $j \ge 1$; eight pairs, $m \le 240$.)

A probe with a conjugate $\beta'$ outside the closed unit disc is not uniformly small: $|1 + \beta'^D| \ge |\beta'|^D - 1$. So the points at which the whole class of 0/1 polynomials is polynomially bounded are $0$ and the roots of unity, and the probe lemma sees depth at most $t_p$. For $g = \pm 3$, $p = 2$ that is depth 2. The depth of the method is the Wieferich exponent of the pair $(g, p)$.

**Proposition 3 (the Liouville gap is the conjecture).** For monic $P$ with $P(g) \ne 0$: $\max_k v_k \le v_p(P(g)) \le \log_p |P(g)|$, with equality on the right iff $|P(g)|$ is a power of $p$. For 0/1 polynomials at $g = 3$, $\log_2 P(3) = D\log_2 3 + O(1)$. So
$$v_2(P(3)) \le (\log_2 3 - \varepsilon) D + O(1) \iff \log_2(\text{odd part of } P(3)) \ge \varepsilon D - O(1).$$
A gain $\varepsilon > 0$ below the Liouville exponent is axiom VC of Stage 222, stated about the odd part. It is strictly stronger than Erdős's conjecture and is not approached here.

**Why the cluster factor carries no Archimedean size.** $P_{\mathrm{cl}} = \prod_{v_k > 1}(z - \alpha_k)$ lies in $\mathbb{Z}_2[z]$, not in $\mathbb{Q}[z]$. When $P$ is irreducible over $\mathbb{Q}$ the deep root is conjugate to the other $D - 1$ roots, and the only relation between its 2-adic size and the complex sizes is the product formula for $3 - \alpha$ in $\mathbb{Q}(\alpha)$, which is the Liouville bound. In that field $\alpha$ is a unit ($P$ is monic with $P(0) = 1$) and $3 - \alpha$ is a unit away from 2, so a solution is a solution of $x + y = 3$ in units and $\{2\}$-units of a field of degree $D$. That is wall W3.

## 3. Anatomy of near-record words (E2, measured)

Sample: for each $3 \le L \le 38$ and each base, the up to four words with exactly $L$ digits, low and top digit 1, whose $v_2(P(g))$ is within 1 of the best for that $L$: 147 words.

| | base 3 ($L \ge 12$, 72 words) | base $-3$ ($L \ge 12$, 42 words) |
|---|---|---|
| deepest root alone at its depth (so in $\mathbb{Q}_2$) | 72 of 72 | 42 of 42 |
| share of $v_2(P(g))$ on that root | $0.896 \pm 0.014$ | $0.966 \pm 0.008$ |
| cluster size (roots with $v_k > 1$) | 1: 30, 2: 33, 3: 9 | 1: 39, 2: 3 |
| largest $v_2(P(g))$ off the deepest root | 9 | 6 |

- **The second cluster root is usually $-1$.** In base 3, $P(3) \equiv P(-1) \pmod 4$, so a deep word has $4 \mid P(-1)$ and about 60% have $P(-1) = 0$. In all 35 factored words with $P(-1) = 0$ the cluster contains the exact root $-1$ at depth 2 (E-A3). This is the factor $1 + z$ of Stage 226 §3, here seen as the probe itself being a root.
- **Explicit factorization.** For 107 words with simple rational cluster roots, $P = P_{\mathrm{cl}} R$ is computed modulo $2^{160}$ by Newton iteration on each root; $v_2(R(g)) = v_2(P(g)) - v_2(P_{\mathrm{cl}}(g)) \le v_2(s) - \deg P_{\mathrm{cl}}$ in every case. Seven words have a repeated or fractional slope and are not factored.
- **No bias against controls.** Words within 2 of the best (201 in base 3, 88 in base $-3$) against 810 random words per base with $2^6 \mid P(g)$: the means of $v_2(P(1))$, cluster size, the rate of $P(-1) = 0$, $v_2(P'(g))$ and the number of roots in the residue disc agree within 1.8 standard errors (ten comparisons). With the smaller sample of 114 words one comparison stood at 2.5 standard errors; it did not survive the larger sample.
- **Rational approximations.** The Newton step $g - P(g)/P'(g)$ agrees with the deep root to depth $2v_{\mathrm{top}} - v_{\mathrm{second}}$ (107 words), which is the generic exponent 2 for a rational of that height. Beyond depth $2v_{\mathrm{top}}$ the lattice $\{(a,b) : a \equiv b\alpha \bmod 2^K\}$ has $K/2 - \log_2\lambda_1 = 0.641 \pm 0.036$ for the deep roots against $0.758 \pm 0.043$ for random units at the same depth ($z = -2.1$, 309 values). The only abnormally good rational approximation of the deep root is 3.
- **Distance from the ceiling.** $\log_2(\text{odd part})/L$ for the best word: 0 at $L = 6$ (256), then 0.58, 0.68, 0.68, 0.32 at $L = 12, 20, 30, 38$ in base 3.

Verdict: the cluster of a near-record word is what conditioning a random word on $2^n \mid P(g)$ produces. W4.

## 4. Solutions whose deep root is the probe, and a larger sibling census

When $P = \Phi_e$ the probe is a root of $P$ and Theorem 1 does not apply; these are the solutions:
$$4 = \Phi_2(3), \qquad 13 = \Phi_3(3) = 111_3, \qquad 121 = 11^2 = \Phi_5(3) = 11111_3, \qquad 1093 = \Phi_7(3).$$
For $121$ the four roots lie in $\mathbb{Z}_{11}$ and the whole valuation 2 sits on $\omega(3)$, at depth $t_{11} = 2$ (E-B4). $64 = W(3)$, $W = 1 + z^2 - z^3 + z^4$, is different: one root at depth 6 and no root of unity of order $\le 30$ is a root.

Census of $p^n \in C$ for primes $p < 400$, $n \le 1500$ (E-B4). I predicted $\{0, 2\}$ for 11 and $\{0, 1\}$ for 13; the lab found more.

| $p$ | $n$ with $p^n \in C$ |
|---|---|
| 2 | 0, 2, 8 |
| 11 | 0, 2, 6 |
| 13 | 0, 1, 3 |
| 271 | 0, 1, 3 |
| 19, 29, 83, 163 | 0, 2 |
| 31, 37, 109, 283, 337 | 0, 1 |
| 5, 7 and every other prime below 400 | 0 |

$13^3 = 10000101_3$, $11^6 = 10100000010101_3$, $256 = 4^4 = 100111_3$: in each family with a third solution it is a power (cube or fourth power) of the previous one. A proof that $2^n \notin C$ for $n > 8$ must fail for $11^6$, $13^3$ and $271^3$; these are sharper siblings than $5^n$ and $7^n$.

## 5. Powers of 0/1 words (proved, small)

Let $u \in C$, $u > 1$, $3 \nmid u$, so $u = 1 + 3^k w$ with $k \ge 1$ and $w \equiv 1 \pmod 3$.

**Lemma 4.** Digit $k$ of $u^m$ is $m \bmod 3$. So $u^m \notin C$ for $m \equiv 2 \pmod 3$; in particular no square of such a word is in $C$.
*Proof.* $u^m \equiv 1 + m 3^k \pmod{3^{k+1}}$. ∎

**Proposition 5 (cubes).** (a) $(1 + 3^k)^3 = 1 + 3^{k+1} + 3^{2k+1} + 3^{3k} \in C$ for every $k \ge 2$; at $k = 1$ two terms collide ($27 + 27$) and $4^3 = 64 \notin C$. (b) For odd $r$ the cube of the repunit $\rho_r = (3^r - 1)/2 = 1\cdots1_3$ is in $C$:
$$\rho_r^3 = \sum_{i < (r+1)/2} 9^i \;+\; 3^{2r+1}\sum_{i < (r-1)/2} 9^i .$$
*Proof.* (a) The binomial coefficients $1, 3, 3, 1$ are powers of 3 and the four exponents are distinct for $k \ge 2$. (b) $8\rho_r^3 = (3^{r+1} - 1) + 3^{2r+1}(3^{r-1} - 1)$ and $(9^j - 1)/8 = \sum_{i<j} 9^i$; the first sum has ones at even places below $r$, the second at odd places from $2r+1$. ∎

So $13^3$ ($r = 3$), $11^6 = 121^3$ ($r = 5$) and $1093^3$ ($r = 7$) are members of an infinite family, not accidents. For even $r \le 60$ the cube of $\rho_r$ is never in $C$ (E-B6); $\rho_2 = 4$.

**Census (E-B6).** 0/1 words of length $\le 12$ with low digit 1, exponents $2 \le m \le 10$: 23 words have their cube in $C$ (ten two-term words, five odd repunits, and $271$, $2269$, $6832$, $19927$, $65620$, $177877$, $196840$, $255892$); exactly one fourth power is in $C$, namely $4^4 = 256$; nothing for $m \ge 5$.

Reading for Erdős: $2^n = 4^{n/2}$ for even $n$, and $4 = \rho_2$ is the one repunit of even length that matters. Its cube fails by the collision in (a), and its fourth power succeeds: $256 = 4^4$ is the single fourth power in the range, so it is the one solution of the whole census not covered by a family. $64$ in base $-3$ (Stage 226) is the same collision resolved by a sign.

## 6. Closed

- **Height-1 or 0/1 input through evaluation at a point (probe lemma, resultants with cyclotomic polynomials, norms):** sees depth at most $t_p$, the Wieferich exponent (Proposition 2).
- **"Improve the Liouville exponent for the cluster root":** restates the conjecture in the stronger form VC (Proposition 3).
- **Archimedean size of $P_{\mathrm{cl}}$ or of the cofactor:** not defined; the factorization is over $\mathbb{Z}_2$ only.
- **Statistical anatomy of the cluster of near-record words, and rational approximations of the deep root:** no bias (§3).
- **Concentration as a way to separate $2^n$ from siblings:** it holds at every prime (§1).

## 7. What is left

1. Exponents. Lemma 4 removes $m \equiv 2 \pmod 3$ and the census finds nothing for $m \ge 5$. Is $u^m \notin C$ for every 0/1 word $u > 1$ prime to 3 and every $m \ge 5$? For $u = 4$ that is Erdős's conjecture for even $n$; for general $u$ it is a statement about multinomial carries, with the cube families of §5 as the boundary case. I do not know whether it is easier or harder than the conjecture.
2. A probe that is not a point: every argument here evaluates $P$ at one algebraic number. An input that uses the 0/1 constraint on all coefficients jointly (not a bound on $|P(\beta)|$) is what the depth-$t_p$ barrier leaves open.

## Sources

- [Borwein, Erdélyi, Kós, *Littlewood-type problems on [0,1]*](https://people.tamu.edu/~terdelyi/papers-online/PLMS.pdf): the Archimedean counterpart, at most $c\sqrt{n}$ zeros at 1 for height-1 polynomials.
- [Odlyzko, Poonen, *Zeros of polynomials with 0,1 coefficients*](https://www.cecm.sfu.ca/organics/papers/odlyzko/paper/html/paper.html): location of the complex roots.
- [Beresnevich, Dixon, *p-adic root separation and the discriminant of integer polynomials*](https://arxiv.org/pdf/2504.03851), [Pejković, *p-adic root separation for quadratic and cubic polynomials*](https://hrcak.srce.hr/file/244654), [Bugeaud, Mignotte, *On the distance between roots of integer polynomials*](https://resolve.cambridge.org/core/services/aop-cambridge-core/content/view/287DEA74F09429BD971C047A936FB8C0/S0013091503000257a.pdf/on-the-distance-between-roots-of-integer-polynomials.pdf): root separation for fixed degree; nothing found for a root close to a fixed integer with degree growing.
- [Dimitrov, Howe, *Powers of 3 with few nonzero bits and a conjecture of Erdős*](https://arxiv.org/pdf/2105.06440); [Lagarias, *Ternary expansions of powers of 2*](https://arxiv.org/pdf/math/0512006v2); [Dupuy, Weirich, slides on bits of $3^n$ and Wieferich primes](https://tdupu.github.io/notes/westcoast2013.pdf).
- Theorem 1 and Proposition 2 use standard tools (Newton polygons, Teichmüller representatives, Kronecker's theorem). A short search found no statement of them for digit polynomials; "not found" is weaker than "new".
