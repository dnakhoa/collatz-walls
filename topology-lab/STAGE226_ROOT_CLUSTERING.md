# Stage 226: 2-adic Root Clustering Around ±3, and the Second-Operator Audit

**Neither the Collatz conjecture nor Erdős's ternary conjecture is proved here.**
Lab: [`stage226_root_clustering_lab.py`](stage226_root_clustering_lab.py), pure Python, `exit 0`, `total_errors=0`, 29 checks, about 14 s. No Lean this stage.

Notation: $P(z) = \sum_j a_j z^j$ with $a_j \in \{0,1\}$, $a_0 = a_D = 1$; $s = P(1)$ is the number of ones and $a = P(-1)$ the alternating digit sum. The roots $\alpha_1, \dots, \alpha_D$ are taken in $\mathbb{C}_2$, $z_0 \in \{3, -3\}$ and $v_k = v_2(z_0 - \alpha_k)$.

## 0. Verdicts

| Idea | Result | G1 | G2 | G3 |
|---|---|---|---|---|
| C1: is $\limsup V(D+1)/D$ above, at or below $\log_2 3$? | measured slope is about 1 in both bases, below 1.585; nothing better than the trivial bound is proved | — | — | — |
| C2: does positivity restrict the Newton polygon of $P(z_0 + w)$? | **yes, proved**: all but $\log_2(D+1)$ of $v_2(P(z_0))$ sits on at most $\log_2(D+1)$ roots (§2) | passes in part: a real constraint on the polygon | weak: the proof needs $p = 2$, but it also holds in base 5 and small-degree data show no difference from $p = 5, 7$ | fails: no bound on $n$ |
| C2: do Archimedean bounds on $P^{(r)}(\pm 3)/r!$ interact with the polygon? | no; the only Archimedean inputs that bind are $P(1)$ and $P(-1)$ | | | |
| D: is there a second operator besides $1 + z$? | no closed family in the range searched; $64$ is the square of $9 - 1$ (§3) | — | — | fails |

Where C ends: $P(3) = 2^n$ says that a root of $P$ lies within $2^{-n + O(\log D)}$ of 3, with $2^n \approx 3^D$. That is equality in the Liouville bound (wall W3), and the residues of $P(\pm 3)$ modulo $2^k$ are equidistributed to within standard error (wall W4).

## 1. C1: the valuation ceiling in both bases

$V(L)$ is the largest $v_2$ of a nonzero sum of distinct $b^k$, $k < L$ (Stage 222 §2.4 for $b = 3$). Measured exactly for $L \le 38$:

| base | $V(L) - L$ | $V(L)$ reaches the size of an $L$-digit number at |
|---|---|---|
| $3$ | in $[-4, 9]$, mean $-0.55$ | $L = 1, 2, 6$ (the solutions 1, 4, 256) |
| $-3$ | in $[-3, 3]$, mean $-0.42$ | $L = 1, 2, 5$ (the solutions 1, $-2$, 64) |

$V(38) = 47$ in base 3, the record of Stage 222. So the measured slope is 1, the random-model value ($2^L$ words tested), against the ceiling $\log_2 3 \approx 1.585$. No upper bound below $1.585\,L$ is proved; such a bound is Stage 222's axiom VC and implies Erdős's conjecture.

## 2. C2: concentration

**Setup.** The Newton polygon of $Q(w) = P(z_0 + w) = \sum_r c_r w^r$ has slopes $v_k$, and $\sum_k v_k = v_2(P(z_0))$. The number of $v_k > 0$ is the multiplicity of $1 + z$ in $P \bmod 2$, which is the first $r$ with $c_r$ odd (E-C2, all 16,383 polynomials of degree $\le 14$, both $z_0$).

**Lemma (scale).** Let $z_1$ be an integer with $v_2(z_0 - z_1) = t$ and $P(z_1) \ne 0$. Then
$$\sum_k \min(v_k, t) \le v_2(P(z_1)).$$

*Proof.* $P$ is monic, so $P(z_1) = \prod_k (z_1 - \alpha_k)$, and $v_2(z_1 - \alpha_k) \ge \min(v_k, t)$. ∎

The lemma is useful only where $P(z_1)$ is small. A 0/1 polynomial is small at exactly two odd integers: $P(1) = s \le D + 1$ and $|P(-1)| \le (D+2)/2$. Write $N_t$ for the number of roots with $v_k > t$.

**Theorem 1 (concentration).**

- At $z_0 = 3$: $\;N_1 + \sum_{v_k \le 1} v_k \le v_2(s) \le \log_2(D+1)$. If $P(-1) \ne 0$ also $2N_2 + \sum_{v_k \le 2} v_k \le v_2(a) \le \log_2\frac{D+2}{2}$.
- At $z_0 = -3$: $\;2N_2 + \sum_{v_k \le 2} v_k \le v_2(s) \le \log_2(D+1)$. If $P(-1) \ne 0$ also $N_1 + \sum_{v_k \le 1} v_k \le v_2(a)$.

*Proof.* Take $z_1 = 1$ and $z_1 = -1$: $v_2(3 - 1) = 1$, $v_2(3 + 1) = 2$, $v_2(-3 - 1) = 2$, $v_2(-3 + 1) = 1$. ∎

**Corollary 2.** If $P(z_0) = \pm 2^n$ then at most $\log_2(D+1)$ roots carry all of $n$ except at most $\log_2(D+1)$. In base $-3$ the number of such roots is at most $\tfrac12 \log_2(D+1)$. In terms of the Taylor coefficients: some $c_r$ with $1 \le r \le \log_2(D+1)$ has $v_2(c_r) \le \log_2(D+1) - r$, while $v_2(c_0) = n \approx 1.585\,D$.

Data (largest $v_2(P(z_0))$ at each degree, with its largest root valuations):

| | $D = 5$ | $D = 11$ | $D = 14$ |
|---|---|---|---|
| base 3 | $n = 8$: $6, 2, 0$ | $n = 11$: $8, 2, \tfrac12$ | $n = 16$: $13, 2, \tfrac12$ |
| base $-3$ | $n = 4$: $4, 0, 0$ | $n = 11$: $10, 1, 0$ | $n = 17$: $16, \tfrac14, \tfrac14$ |

The solutions: $1 + z$ at 3 has $v = [2]$; 256 has $[6, 2, 0, 0, 0]$; $1 + z$ at $-3$ has $[1]$; 64 has $[6, 0, 0, 0]$. In 256 the root with $v = 2$ is $-1$ itself: $P(-1) = 0$ is the case $P = (1 + z) \cdot (\dots)$ of Stage 225, and then the bound from $P(-1)$ is not available.

**Why this does not bound $n$.** The theorem says where the valuation sits and nothing about how large it is. With one close root $\alpha \in \mathbb{Z}_2$, $P(3) = 2^n$ reads $|3 - \alpha|_2 = 2^{-n + O(\log D)}$ with $2^n = P(3)$, which is equality in the product formula. Erdős's conjecture amounts to saying that 3 is never that close to a root of a 0/1 polynomial of degree above 5.

**The Archimedean bounds at $\pm 3$.** $0 < c_r \le \binom{D}{r} P(3)/3^r$ gives $v_2(c_r) \le \log_2 c_r$, which is implied by $c_r$ being a positive integer and never binds: the polygon falls to $\log_2(D+1)$ within the first $\log_2(D+1)$ steps.

**Randomness (W4).** For 20-digit words the number with $2^k \mid P(\pm 3)$ is $2^{20-k}$ to within 1.8 standard errors for every $k \le 14$ (E-C4).

**Siblings (G2).**

> **Correction (Stage 227 §1).** The first bullet below is wrong. The probe need not be an integer: the root of unity $\omega(3) \in \mathbb{Z}_p$ congruent to 3 works at every prime, and gives $\sum_k \min(v_k, t_p) \le \varphi(e)\log_p(D+1)$ with $e = \mathrm{ord}_p(3)$. So the concentration theorem holds for $5^n$ and $7^n$ as well and does not separate the siblings. The third bullet's question is answered there too: for $p = 5$ the mass $\sum_k \min(v_k, 1)$ is at most $2\log_5(D+1)$ whenever $z^2 + 1$ does not divide $P$.

- The proof needs an integer in the residue disc of the base at which digit polynomials are polynomially small. Those integers are $\pm 1$, so the prime must divide $b - 1$ or $b + 1$: for base 3 that is $p = 2$ only. For $5^n$ and $7^n$ the lemma gives only a bound linear in $D$.
- It does not separate base 3 from base 5 with digits $\{0,1,2\}$: there $P(1) \le 2(D+1)$ and the same argument runs (not checked numerically).
- At degree $\le 12$ the data do not show the difference: the largest mass $\sum_k \min(v_k, 1)$ around 3 is $2, 3, 3$ for $p = 2$, $1, 2, 3$ for $p = 5$ and $1, 2, 2$ for $p = 7$ at degrees 4, 8, 12. I do not know whether the count of close roots for $p = 5$ can exceed $\log D$.

## 3. D: the second operator

**Operators are factorizations.** If $F \in \mathbb{Z}[z]$ sends a solution $P$ to a solution $FP$, then $F(z_0) = \pm 2^j$ and $F$ is a factor of a solution. Among all $F$ with coefficients in $\{-2, \dots, 2\}$, degree $\le 6$, constant term 1 and $F(z_0) = \pm 2^j$ (109 at each of $\pm 3$):

- at 3 the only cases are $1 + z$ on `1`, the word 256 on `1`, and $W = 1 + z^2 - z^3 + z^4$ on $1 + z$;
- at $-3$ only $1 + z$ on `1` and the word 64 on `1`.

$W$ has no integer factor of degree 1 or 2, so $256 = (1+z) W$ is the complete factorization. $W$ keeps a 0/1 word 0/1 on a thin set: 1, 2, 6, 16 words of length 4, 8, 12, 16 (against 3, 21, 144, 987 for $1 + z$).

**Signed words.** A multiplier with coefficients in $\{-1,0,1\}$ and value $\pm 2^a$ at 3 is the balanced ternary expansion $\mathrm{BT}(2^a)$, by uniqueness. So the question is when $\mathrm{BT}(2^a)\,\mathrm{BT}(2^b) = \mathrm{BT}(2^{a+b})$ as polynomials. For $1 \le a \le b \le 600$ the complete list is

$$(1,2),\ (1,3),\ (1,8),\ (2,3),\ (2,6),\ (2,9),\ (2,16),\ (3,6),\ (3,8),\ (5,6).$$

The products are the exponents $3, 4, 5, 8, 9, 11, 18$. For example $\mathrm{BT}(2^{11}) = (z-1)(z+1)^2 W$. Nothing appears beyond exponent 18, so no operator closes a family in this range.

**Where 64 comes from.** $W(z) = (z^2 - 1)^2 + z^2(3 - z)$. So $64 = (9 - 1)^2 = 81 - 18 + 1$, and the one carry $18 = 27 - 9$ gives $81 - 27 + 9 + 1$. The sporadic solution is the square of Catalan's $9 - 1 = 8$, the word $z^2 - 1$ that Stage 225 found in both bases.

Equivalently $(z-1)^6 - 1 = z\,(z-2)\,(z^2 - 3z + 3)\,\Phi_6(z)$, and at $z = 3$ the middle factors are $1$ and $z$. They take those values together only at $z = 3$.

**Cyclotomic search.** $\pm 2^j = 1 + z^k \Phi_m(z)$ at $z = \pm 3$ for $j \le 400$, $m \le 600$: only $8 = 1 + \Phi_6(3) = 1 + \Phi_3(-3)$ and $64 = 1 + 3^2 \Phi_6(3) = 1 + 3^2 \Phi_3(-3)$, plus the trivial $-1 = 1 + \Phi_2(-3)$. All use $7 = \Phi_3(2) = \Phi_6(3)$.

**Substitutions.** $z \mapsto -z$ is the twist of Stage 225. $z \mapsto z^2$ is base 9 (Stage 225, checked to $n \le 10^{18}$). $z \mapsto z^3$ is base 27: no power of two above 1 has base-27 digits in $\{0,1\}$ for $n \le 10^{18}$ (E-D4).

## 4. Closed by this stage

1. Archimedean bounds on the Taylor coefficients at $\pm 3$ as a constraint on the 2-adic Newton polygon.
2. Root clustering as a bound on $n$: it locates the valuation and lands on the Liouville bound.
3. A second multiplier of degree $\le 6$ with coefficients in $\{-2,\dots,2\}$; cyclotomic forms $1 + z^k \Phi_m(z)$; substitutions $z \mapsto z^2, z^3$.

## 5. What is left

All known solutions are now accounted for by three facts: $3 - 1 = 2$, $3 + 1 = 4$, and one carry in $(9 - 1)^2$. Corollary 2 turns the conjecture into a statement about one or two roots: no root of a 0/1 polynomial of degree $D > 5$ lies within $3^{-D}$, up to a factor polynomial in $D$, of 3 in $\mathbb{Q}_2$. Any proof has to beat the Liouville bound for this family by a constant factor in the exponent.

## Sources

- J. C. Lagarias, *Ternary expansions of powers of 2*, [arXiv:math/0512006](https://arxiv.org/abs/math/0512006)
