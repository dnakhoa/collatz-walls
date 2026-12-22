# Stage 24 — Second Round on the Global Carry

**Scripts:** `global_carry_stage24_lab.py` (six experiments, all assertions pass, under 1 s),
`core_incr_cert.c` (independent Core certificate; weight 11 in 230 s on six cores),
`core11_cert.txt` (its output).

**Outcome. The Global Carry is still not proved.** This round adds three small theorems about
what a counterexample would have to look like, a second implementation of the Core certificate
that extends it to weight 11, and a precise statement of how much a proof would have to deliver.

| Item | Result | Status |
| :--- | :--- | :--- |
| Theorem R (§1) | $\sigma_c(n)=t$ and $n \ge n^*(t)$ force $\sigma(n)=t$. $n^*(t) < 2^{68.2}$ for every $t \le 1.04\times10^{10}$. Consequence: $\sigma_c(n) \le \max(630{,}138{,}897,\ n^{1/15})$ for every $n \ge 2^{68}$ would prove the full Collatz conjecture (corrected 2026-12-12: without the maximum the hypothesis is false, see R2). | (i), (ii) proved; the consequence also uses Rhin's bound as quoted in the literature and the published verification below $2^{68}$. Known in spirit (Terras, Garner). |
| Theorem C (§2) | For orbit points $x_i \ne x_j$ the parity sequences from $i$ and from $j$ agree for exactly $v_2(x_i - x_j)$ steps. Hence the factor complexity of a non-periodic parity sequence of a rational satisfies $p(n) \ge$ (time for the orbit to reach $2^{n-1}/d$) $\ge 1.7095\,n - C$. | Proved. Three lines. No published version found. |
| Theorem E (§3) | If $\sigma_c(n)=\infty$ then $\#\{t\le s: 3^{a_t}/2^t \le M\} \le (4M^{2.7095}(n+s/2))^{0.95}$. The margin of a counterexample tends to infinity along a set of times of density 1. | Proved. |
| Certificate (§4) | Second, independent program reproduces all 1,930 cells of the Stage 23 histogram and $\Sigma(10)=818$. New: $\Sigma(11)=1010$ over 5,416,545,520 nodes; $\lvert\mathrm{Core}(12)\rvert = 123{,}033{,}578{,}677$. | Computed twice at $w\le10$, once at $w=11$. |
| Integers vs coin model (§5) | $N(B,B+j)$ for all $B\le36$ deviates from the 2-adic prediction by about one model standard deviation, with no consistent sign. | Measured. |

Notation is that of Stage 23: $T(x)=x/2$ for even $x$ and $(3x+1)/2$ for odd $x$; $a_t$ is the
number of odd steps among the first $t$; $\rho_t = 3^{a_t}/2^t$ is the *margin*;
$\sigma_c(n)=\min\{t\ge1:\rho_t<1\}$ and $\sigma(n)=\min\{t\ge1:T^t(n)<n\}$;
$S_\infty=\{\sigma_c=\infty\}$; $\eta = 1-H_2(\log_3 2) = 0.05004447$. The Global Carry is
$S_\infty\cap\mathbb{N}^+=\emptyset$.

Throughout, $k_0<k_1<\dots$ are the times of the odd steps, and

$$T^t(n) \;=\; \rho_t\,(n + c_t),\qquad c_t=\sum_{i<a_t}\frac{2^{k_i}}{3^{i+1}}=\frac12\sum_{i<a_t}\frac{1}{\rho_{k_i+1}}. \tag{1}$$

---

## 0. What changed since Stage 23

1. The caveat "the upper bound $\Sigma(10)\le818$ rests on one C program" is closed (§4).
2. The Sturmian corollary of Stage 23 §5 no longer depends on a statement taken from the
   abstract of Berthé–Holton–Zamboni. Theorem C gives it directly from the complexity
   $p(n)=n+1$ of Sturmian words (§2).
3. "0 coefficient mismatches" in Stages 18 and 23 is not an empirical finding. Garner (1981)
   proved $\sigma=\sigma_c$ for all $n\ge2$ with $\sigma_c(n)<105{,}000$ (as reported in Lagarias's
   annotated bibliography), and every Core node up to weight 11 has $\sigma_c\le1010$ (§1).
4. The bound $\#\{n\le x:\sigma(n)=\infty\}\le c\,x^{1-\eta}$ is Theorem **F** of Lagarias's 1985
   survey (Theorem D there is the density bound it is built on). The survey calls it the
   sharpest known result on the exceptional set, and the literature search found no later
   improvement of the exponent.

---

## 1. Theorem R — how much a proof must deliver

The Global Carry asks only for $\sigma_c(n)<\infty$. The Collatz conjecture is equivalent to
$\sigma(n)<\infty$ for every $n\ge2$ (strong induction). Since $\sigma_c\le\sigma$ always, the
Global Carry is the weaker statement. The gap between them is Terras's Coefficient Stopping Time
conjecture, $\sigma=\sigma_c$.

For $t\ge2$ let $a^*(t)=\lfloor t\log_3 2\rfloor$ be the largest $a$ with $3^a<2^t$, and

$$n^*(t)\;=\;\frac{a^*(t)/2}{2^t/3^{a^*(t)}-1},\qquad n^*(1)=0.$$

**Theorem R.**
(i) If $\sigma_c(n)=t$ and $n\ge n^*(t)$, then $\sigma(n)=t$.
(ii) $n^*(t)<2^{28.7}$ for all $t\le30{,}000$, and $n^*(t)<2^{68.2}$ for all
$t\le 10{,}439{,}860{,}591$.
(iii) If $t\log2-a\log3\ge t^{-13.3}$ whenever this quantity is positive (Rhin's bound, see below),
then $n^*(t)<t^{14.3}/2$ for all $t$.

*Proof.* (i) For $s<t$ the margin $\rho_s>1$, so by (1) $T^s(n)>n$ and $\sigma(n)\ge t$. The
step at time $t$ is even: an odd step raises the margin, so $\rho_t<1$ after an odd step would give
$\rho_{t-1}<1$. Hence every odd step $k_i$ has $k_i+1<t$ and $\rho_{k_i+1}>1$, so each term of
$c_t$ in (1) is below $1/2$ and $c_t<a_t/2$. Now $T^t(n)<n$ iff $\rho_t c_t<n(1-\rho_t)$ iff
$n>c_t/(2^t/3^{a_t}-1)$. The right side is increasing in $a_t$ and in $c_t$, and
$a_t\le a^*(t)$, so $n\ge n^*(t)$ suffices.

(ii) The first claim is an exhaustive computation in exact integer arithmetic (Experiment 6). For
the second, let $t_K/a_K$ be a convergent of $\log_2 3$ with $t_K/a_K>\log_2 3$. Take any $t<t_K$ and $a=a^*(t)$. Then $a\le(t_K-1)\log_32<a_K$ (corrected 2026-12-12: $t_K\log_32$ itself exceeds $a_K$, by less than $\log_32$), and best approximation of the second
kind gives $|a\log_23-t|\ge|a_{K-1}\log_23-t_{K-1}|>t_K-a_K\log_23$ for every $0<a<a_K$ and
every $t$. So $2^t/3^a-1$ is at least its value at $(t_K,a_K)$ while $a<a_K$, and
$n^*(t)\le n^*(t_K)$ for all $t\le t_K$, not only at convergents. Experiment 6 evaluates $n^*$ at the convergents with
120-digit arithmetic: $\log_2n^*=68.140$ at $t=10{,}439{,}860{,}591$, and the next one,
$t=217{,}976{,}794{,}617$, gives $76.018$.

(iii) $2^t/3^a-1=e^{\Lambda}-1>\Lambda\ge t^{-13.3}$ with $\Lambda=t\log2-a\log3$, and $a<t$. $\square$

The records of $n^*(t)$ in Experiment 6 occur at the upper intermediate fractions of
$\log_23$, the largest at $t=485$ and $t=24727$; the list passes through $t=2593$, which is the
bound to which Terras proved the conjecture in 1976 ($\sigma=\sigma_c$ for $n\ge2$ with
$\sigma_c<2593$). Garner extended it to $\sigma_c<105{,}000$. Theorem R uses the same
inequality but is weaker in one respect: it gives $\sigma=\sigma_c$ only for $n\ge n^*(t)$,
whereas Terras and Garner also checked the small $n$ directly.

**Corollary R1.** Every $n\ge2$ with $\sigma_c(n)\le630{,}138{,}897$ has finite stopping time:
$n^*(t)<2^{60.8}$ for those $t$, so either $n\ge n^*(\sigma_c(n))$ and Theorem R(i) applies, or
$n<2^{61}$, which is inside the range where the conjecture has been verified by computation
($2^{68}$, Barina 2020). With the $2^{71}$ verification reported in 2025 the same holds for
$\sigma_c(n)\le1.04\times10^{10}$; that citation was not checked here.

**Corollary R2.** Assume Rhin's bound. If $\sigma_c(n)\le\max(630{,}138{,}897,\ n^{1/15})$ for every $n\ge2^{68}$, then
the Collatz conjecture is true.

*Correction (2026-12-12).* This corollary was first stated with the hypothesis $\sigma_c(n)\le n^{1/15}$
alone. That hypothesis is false, which made the statement empty: $n=2^{68}-1$ has $\sigma_c(n)=208$
and $n^{1/15}=23.2$ (every $n=2^k-1$ has $\sigma_c>k$, and $k>2^{k/15}$ up to $k\approx 100$). The proof
below never used the bound when $t\le630{,}138{,}897$, so it proves the statement with the maximum,
word for word.

*Proof.* For $n\ge2^{68}$ with $t=\sigma_c(n)$: if $t\le630{,}138{,}897$ then
$n^*(t)<2^{60.8}<n$. Otherwise $n^*(t)<t^{14.3}/2\le n^{14.3/15}/2<n$. Either way
$\sigma(n)=t<\infty$ by Theorem R(i). Below $2^{68}$ the conjecture is verified. So every
$n\ge2$ has finite stopping time. $\square$

The hypothesis is stated with constant 1 and from $2^{68}$ on. A bound $C\,n^{\varepsilon}$, or one
that holds only from some larger $N_0$, leaves a finite range of $n$ uncovered and proves the
conjecture only up to that finite check.

**What this means for the programme.** The random model predicts
$\sigma_c(n)\lesssim 20\log_2 n$. A proof of the Global Carry that comes with the bound $\sigma_c(n)\le\max(630{,}138{,}897,\ n^{1/15})$ for
$n\ge2^{68}$, far weaker than the prediction, is a proof of the Collatz conjecture, cycles
included. The bare statement
$\sigma_c<\infty$ is logically weaker, but no method is known that would prove finiteness without
a bound. This is the honest size of the target.

**Grade.** (i) and (ii) are proved here; (ii) rests on Experiment 6. (iii) and R2 use Rhin's
inequality in the form $|j\log2-q\log3|\ge j^{-13.3}$, which the literature search found quoted
in Rozier–Terracol (arXiv 2502.00948, Prop. 6.3, citing G. Rhin, *Progr. Math.* 71 (1987)); its
hypotheses were not read from the primary source. Another form in circulation carries a
constant, $\exp(-13.3(0.46057+\log a))$; with it $n^*(t)<229\,t^{14.3}$, and R2 is unaffected,
because $t>6.3\times10^{8}$ and $t\le n^{1/15}$ force $n>2^{438}$. Experiment 6 confirms the
constant-free form for all $t\le30{,}000$.
The implication "a quantitative bound on $\sigma_c$ gives Collatz" was not found stated in the
literature, but it is a short consequence of the Terras–Garner method and should be regarded as
folklore.

---

## 2. Theorem C — the prefix lemma and a complexity bound

Let $x=p/d$ be a rational with $d$ odd, $x_t=T^t(x)$, and $v$ its parity sequence ($v_t$ is the
parity of the numerator of $x_t$). Write $v_2$ for the 2-adic valuation.

**Lemma P (prefix lemma).** For $y,y'\in\mathbb{Z}_2$ and $n\ge0$: the parity sequences of $y$ and
$y'$ agree on their first $n$ terms iff $y\equiv y'\pmod{2^n}$. Consequently, if $x_i\ne x_j$, the
longest common prefix of $\sigma^iv$ and $\sigma^jv$ has length exactly $v_2(x_i-x_j)$.

*Proof.* Induction on $n$. If $y\equiv y'\pmod{2^n}$ with $n\ge1$ they have the same parity, and
$T(y)-T(y')$ is $(y-y')/2$ or $3(y-y')/2$, which is $\equiv0\pmod{2^{n-1}}$. Conversely, if the
parities agree and $T(y)\equiv T(y')\pmod{2^{n-1}}$, then $y-y'$ is $2(T(y)-T(y'))$ or
$\tfrac23(T(y)-T(y'))$, which is $\equiv0\pmod{2^n}$. $\square$

This is the classical bijection between residues mod $2^n$ and parity vectors of length $n$
(Terras, Everett), applied to two points of the same orbit.

**Theorem C.** Suppose $v$ is not eventually periodic. Let $p_v(n)$ be the number of distinct
factors of length $n$ of $v$, and $\tau_n=\min\{t:\ d\,|x_t|\ge2^{n-1}\}$. Then for every $n\ge1$

$$p_v(n)\;\ge\;\tau_n\;\ge\;\log_{3/2}(2)\cdot\bigl(n-1-\log_2(|p|+d)\bigr),\qquad \log_{3/2}2=1.7095.$$

For a positive integer $x$ one may take $\tau_n=\min\{t:x_t>2^n\}$.

*Proof.* Let $j$ be the least index such that $v[j,j+n)=v[i,i+n)$ for some $i<j$. The factors
starting at $0,\dots,j-1$ are pairwise distinct, so $p_v(n)\ge j$. If $x_i=x_j$ the sequence would
be periodic from $i$ on, so $x_i\ne x_j$, and by Lemma P $2^n$ divides $d(x_i-x_j)$. Hence
$2^n\le d(|x_i|+|x_j|)$, so one of $|x_i|,|x_j|$ is at least $2^{n-1}/d$ and $\tau_n\le j$. (If
$x>0$ then $|x_i-x_j|<\max(x_i,x_j)$, giving the sharper $\tau_n$.) For the second inequality,
$|T(y)|+1\le\tfrac32(|y|+1)$ for every $y$, so $|x_t|+1\le(3/2)^t(|x|+1)$. $\square$

**Corollaries.**

1. *Lemma S of Stage 23 is the special case* $i=0$, $j=b$ of the argument above, and the bound on
   the initial critical exponent follows from it.
2. *No rational with odd denominator has a parity sequence that is aperiodic with
   $p(n)\le c\,n$ for infinitely many $n$ and some $c<1.7095$.* In particular none has a
   Sturmian parity sequence ($p(n)=n+1$), nor any sequence of complexity $n+O(1)$. This is a
   partial result towards Lagarias's Periodicity Conjecture (the parity sequence of a rational is
   eventually periodic): the Morse–Hedlund bound $p(n)\ge n+1$ for aperiodic words is improved to
   $1.7095\,n-C$ for the words that come from rationals.
3. *A slowly diverging trajectory has a complex parity sequence.* If $x\in\mathbb{N}^+$ has a
   divergent trajectory, then $p_v(n)$ is at least the time the trajectory needs to exceed $2^n$.
   A hypothetical element of $S_\infty$ whose margin stays polynomial, $\rho_t\le t^{C}$, has
   $x_t\le t^{C}(x+t/2)$ by (1), so $p_v(n)\ge 2^{n/(C+1)-o(n)}$: exponential complexity.

**What it does not do.** A typical ballot sequence has repetitions of length $O(\log j)$ at
position $j$, far below the threshold. Theorem C removes structured counterexamples only.

**Experiments 2 and 3.** The equality in Lemma P is checked on 574,788 pairs of orbit points
(positive and negative integers, rationals with denominators 5 and 7; 0 violations). The
inequality $p(n)\ge\tau_n$ is checked on a trajectory that actually grows, the $5x+1$ orbit of 7:
for $n=8,\dots,512$ all factors starting before $\tau_n$ are distinct (for example $\tau_{512}=3336$).
This tests the analogue for the $5x+1$ map, for which Lemma P holds with the same proof; no
$3x+1$ orbit is known on which the theorem itself could be tested. The second inequality,
$\tau_n\ge1.7095(n-\log_2(x+1))$, is sharp for $x=2^k-1$ and $n\le1.58k$; whether
$p(n)\ge1.7095\,n-C$ is sharp is not known.

**Novelty.** The literature search found no published theorem restricting factor complexity or
repetitions in parity sequences of rationals. López and Stoll (*Integers* 9 (2009)) study the
conjugacy on Sturmian words and compute examples; Rozier (*Integers* 19 (2019)) does not treat
Sturmian words. The search was not exhaustive, and the proof is short enough that the result may
well be folklore.

---

## 3. Theorem E — a counterexample cannot hover

**Theorem E.** Let $n\in\mathbb{N}^+$ with $\sigma_c(n)=\infty$. For every real $M\ge1$ and
integer $s\ge0$,

$$A_M(s):=\#\{0\le t\le s:\ \rho_t\le M\}\;\le\;\bigl(4\,M^{\lambda}\,(n+s/2)\bigr)^{1-\eta},\qquad\lambda=\log_{3/2}3=2.7095.$$

*Proof.* Step 1: the $x_t$ are pairwise distinct. If $x_i=x_j$ with $i<j$, the orbit is a cycle
from $i$ on; a cycle of positive integers with period $q$ and $a$ odd steps has $2^q>3^a$
(from $x(2^q-3^a)=N>0$), so $\rho_{i+kq}\to0$, contradicting $\rho_t>1$.

Step 2: size. Since $\rho_u>1$ for all $u\ge1$, each term of $c_t$ in (1) is below $1/2$, so
$c_t\le t/2$ and $x_t=\rho_t(n+c_t)\le M(n+s/2)=:Y$ for every $t$ counted by $A_M(s)$.

Step 3: each counted $x_t$ is itself a survivor with a handicap. Its margins are
$\rho_u(x_t)=\rho_{t+u}/\rho_t>1/M$ for all $u\ge1$.

Step 4: count. Let $L=\lceil\log_2Y\rceil$. By Lemma P, distinct integers in $[1,2^L]$ have
distinct parity prefixes of length $L$. Each prefix $w$ arising here satisfies
$3^{a_u(w)}M>2^u$ for $1\le u\le L$. Let $r=\lceil\log_{3/2}M\rceil$. The word $1^rw$ is a ballot
word of length $r+L$: its margin is $(3/2)^u>1$ for $u\le r$, and $(3/2)^r\rho_{u-r}(w)>M\cdot M^{-1}$
after. The map $w\mapsto1^rw$ is injective, so $A_M(s)\le|S_{r+L}|\le2^{(1-\eta)(r+L)}$, the last
step being the entropy bound $\sum_{a\ge\theta K}\binom Ka\le2^{H_2(\theta)K}$ at
$\theta=\log_32>1/2$. Finally $2^L<2Y$ and $2^r<2M^{\log_{3/2}2}$. $\square$

**Corollaries.**

1. For each fixed $M$ and $n$, $A_M(s)=O(s^{0.95})=o(s)$. Since this holds for every $M$,
   *the margin of a counterexample tends to infinity along a set of times of density 1.* A trajectory that returns to bounded margin a
   positive fraction of the time is impossible.
2. Taking $M=s^{\kappa}$ with $\kappa<\eta/((1-\eta)\lambda)=0.0194$: for all but $o(s)$ of the
   times $t\le s$, $\rho_t>s^{\kappa}$.
3. $c_s=\tfrac12\sum_{k_i<s}1/\rho_{k_i+1}\le\tfrac12(A_M(s)+s/M)$, so $c_s=O(s^{0.986})$: the
   additive term in (1) is sublinear, and $T^s(n)=\rho_s\,(n+o(s))$.

**Why it stops there.** The proof counts integers by their first $\log_2 x_t$ parities only,
which is the first phase again. Once $\rho_t$ exceeds about $(n+c_t)^{0.26}$, a typical integer of
the size of $x_t$ already satisfies the handicapped ballot condition on its first
$\log_2x_t$ steps, and the count gives nothing. The pigeonhole baseline (distinct integers, no
survivor condition) gives only $\rho_t\gtrsim1$ for most $t$; Theorem E improves this to a small
power of $t$ and no further.

**Experiment 4** checks the counting inequality $W(L,M)\le|S_{L+r}|\le2^{(1-\eta)(L+r)}$ by
dynamic programming for $M\in\{1,2,5,16,100\}$ and $L\in\{20,40,80\}$.

---

## 4. The Core certificate, second implementation, weight 11

`core_incr_cert.c` shares no code with `core10_dfs_cert.c` and uses a different recurrence. The
old program re-traces every node from time 0. The new one uses

$$T^A(R+2^A)=T^A(R)+3^{a_A(R)}\qquad(A\ge\text{bit length of }R),$$

so a child is born at time $A$ with state $x_A(R)+3^{a_A}$ and is traced from birth to death
only. A node costs $\sigma_c(R)-\mathrm{bits}(R)$ steps (about 22 on average) instead of
$\sigma_c(R)$ (about 170 at weight 10).

| $w$ | $\lvert\mathrm{Core}(w)\rvert$ | $\Sigma(w)$ | mean $\sigma_c$ | $\lvert\mathrm{Core}(w+1)\rvert/\lvert\mathrm{Core}(w)\rvert$ |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 31,207 | 365 | 93.4 | 18.756 |
| 8 | 585,311 | 552 | 118.9 | 20.012 |
| 9 | 11,713,071 | 634 | 145.4 | 21.052 |
| 10 | 246,588,062 | 818 | 172.6 | 21.966 |
| 11 | 5,416,545,520 | **1010** | 200.5 | 22.714 |
| 12 | 123,033,578,677 | not traced | | |

**Checks (Experiment 1).**

- (a) All 1,930 cells (weight, top bit) of `core10_hist.txt` are reproduced; $\Sigma(w)$ and the
  witnesses agree for $w\le10$.
- (b) $\lvert\mathrm{Core}(11)\rvert=5{,}416{,}545{,}520$, the value Stage 23 obtained by counting
  children of weight-10 nodes, is now obtained by tracing every weight-11 node.
- (c) The identity $\lvert\mathrm{Core}(w+1)\rvert=\sum_{R\in\mathrm{Core}(w)}(\sigma_c(R)-\mathrm{bits}(R))$
  holds for $w=1,\dots,11$ (two separately accumulated totals).
- (d) For top bits $K\le22$ and all weights up to 12, the histogram equals a brute-force
  enumeration of the ballot sets $S_K$ by Hamming weight (242 cells), which is Theorem 1 of
  Stage 23 used as a third check.
- (e) The witness for each weight is re-traced in Python. The weight-11 witness is
  $2^0+2^1+2^2+2^6+2^{39}+2^{47}+2^{98}+2^{339}+2^{501}+2^{509}+2^{518}$, with $\sigma_c=1010$.
- Coefficient mismatches: 0 for $w\ge2$ (and the trivial one at $n=1$). Garner's theorem forces
  this; Theorem R(i) alone would leave the nodes below $n^*(\sigma_c)\le2^{17.2}$ to a direct check.

**Statement.** Every integer $n\ge2$ with at most 11 ones in binary has
$\sigma(n)=\sigma_c(n)\le1010$.

**Grade.** Weights up to 10: two independent implementations plus the brute-force check at small
$K$. Weight 11: one implementation (the new one), run as six worker processes whose outputs are
summed; checks (c) and (d) cover it, but the upper bound $\Sigma(11)\le1010$ has no second
implementation. Weight 12 is within reach of the same program (about 90 minutes on six cores)
and was not run.

As before, each $\Sigma(w)$ is a finite check that bounds nothing beyond its own weight. The
growth ratio is still rising (22.7 against the mean-field limit), consistent with the Stage 23
picture of a branching process with no extinction mechanism.

---

## 5. Integers against the coin model, just past the bit length

$N(B,B+j)$ is the number of odd $n<2^B$ with $\sigma_c(n)>B+j$. Each $v\in S_B$ keeps a fraction
$\delta(v)$ of its $2^j$ continuations, and the integer $n(v)<2^B$ realises exactly one of them.
If that one were uniformly distributed, $N(B,B+j)$ would be a sum of independent
Bernoulli($\delta$) variables with mean $|S_{B+j}|/2^j$ and variance $\sum\delta(1-\delta)$.
Experiment 5 computes both exactly and compares with `survival_hist_36.txt`.

- For $j\le8$ and $B=16,\dots,36$: 160 cells with positive variance, rms $z=0.67$, largest
  $|z|=1.96$. Eight cells are exact: in those windows no power of 3 lies between the relevant
  powers of 2, nobody can die, and $N$ equals the prediction identically.
- For $j=16$ and $32$: rms $z=2.0$. Small integers fall short of the prediction: at $B=20$,
  $j=32$ there are 2,950 survivors against 3,108 predicted (5 per cent fewer). The shortfall is
  under 0.5 per cent from $B=26$ and has changed sign by $B=30$ (1,721,887 against 1,721,297).
  The independent model understates the variance for long windows, because trajectories that
  merge survive together.

No bias grows with $B$, and there is no exact identity beyond the cells where nobody can die.
This agrees with Stage 23 §6.

---

## 6. Literature

Two searches were run; statements below were read from the page cited unless marked otherwise.

- **Coefficient Stopping Time conjecture.** Lagarias's survey (Theorem E there): for admissible
  vectors of length $k\ge k_0$, all elements of the residue class have stopping time $k$ except
  possibly the smallest, by Baker–Feldman. Terras proved $\sigma=\sigma_c$ for $\sigma_c<2593$,
  Garner for $\sigma_c<105{,}000$ (Lagarias's annotated bibliography, arXiv math/0309224).
- **Exceptional set.** Lagarias's Theorem F: $\#\{n\le x:\sigma(n)=\infty\}\le c_1x^{1-\eta}$,
  described as the sharpest known. No later improvement of the exponent was found.
- **Tao, Proposition 1.17.** The characteristic function of the Syracuse random variable on
  $\mathbb{Z}/3^n$ is $O_A(n^{-A})$ at frequencies not divisible by 3. Remark 1.15 says a random
  model predicts a stronger bound, which the paper does not attempt. No later improvement of the
  decay rate was found. An improvement of the exponent in Theorem F would need exponential decay
  of a ballot-conditioned version of this sum; that link is heuristic and is not proved here.
- **Sparse integers.** No published theorem of the form "every integer with a given binary
  shape has finite stopping time" was found for an infinite family that is not a residue class.
- **Mahler's Z-numbers.** Mahler's 1968 criterion concerns a different map of 3/2 type. No
  published theorem links Z-numbers to trajectories with $3^{a_t}>2^t$ for all $t$. This confirms
  the Stage 23 correction to Stage 18.
- **Not verified from a primary source:** the hypotheses of Rhin's inequality; the statement
  $\mathrm{ice}\ge2$ for all Sturmian words (no longer needed); the bodies of Colussi (2011),
  Hew (2016), Monks–Yazinski (2004).

---

## 7. Where the attempt stops

Six methods have now been run. Their common boundary is the same in each case.

- Everything provable so far uses only the first $\log_2 n$ parities of an integer of size $n$,
  where the correspondence between integers and parity vectors is an exact bijection. Theorem 1
  of Stage 23, Theorem F of Lagarias, Theorem C and Theorem E are all of this kind.
- The Global Carry is a statement about what happens after that. There the integer is a single
  point of a set of 2-adic measure $2^{-\eta T}$, and no tool is known that decides whether one
  point lies in such a set.
- By Theorem R the gap is not a technicality. A solution with any reasonable bound is a
  solution of the Collatz conjecture.

What a counterexample must now satisfy, in addition to the Stage 23 list:

1. its margin tends to infinity along a density-one set of times, at least like $t^{0.019}$
   (Theorem E);
2. its parity sequence has factor complexity at least the time it takes to reach $2^n$, in
   particular at least $1.7095\,n-C$ (Theorem C);
3. it has at least 12 ones in binary and is larger than $2^{68}$.

None of these is close to a contradiction. A typical ballot path, in the random model,
satisfies all three.
