# Stage 235 — The exact $\tau$ horizon and the constant-depth descent ceiling

CORE_AXES: x > 0 and c = 1 enter through the exact identity 2^{s_a}/3^a = (x_0/x_a) * prod(1 + 1/(3 x_i)); the sign of c decides whether a bounded orbit passes tau.
KILL_GATE_1_STAGE: Stage 235 — the tau boundary is dead as a cycle tool if it holds eventually on 3x+5 (which has nontrivial cycles) and fails on every seed of 3x-1; the depth-d ceiling is dead as a route if the closure density falls with L_0 at every fixed d.

> **Prior art, not claimed here.** The inverse parity-vector conjugacy $G_{a,b} = \Phi^{-1}|_{\Sigma_{a,b}}$ is
> **Bernstein & Lagarias (1996)**. The rate $\delta_3 = 0.079319$ and the horizon heuristic
> $a \approx 12.607\,L_0$ are **Lagarias & Weiss (1992)**. Densities of integers with stopping time $\le d$
> are Terras (1976) and Everett (1977). The seeds 27, 703, 10087, 35655 are the classical stopping-time
> records. What is new below is small: Lemma A, the three-tier split of "depth-$d$ certificate", and the
> exponent formula for the chain closure.

Lab: `python3 topology-lab/stage235_tau_horizon_depth_lab.py` — `total_errors=0`, about 2.3 s, exit 0,
Python 3.9.6 standard library.

## 0. Result

1. **A1.** $a_{\min}(L_0)$ is computed exactly for $L_0 = 4..18$ (all 131,072 odd seeds below $2^{18}$).
   It sits at 0.40 to 0.53 of the $12.607\,L_0$ heuristic, and it is the classical "last time the orbit is
   above its start" record curve. A proved bound on it for all $L_0$ is the same statement as "no
   divergent orbit" (Lemma A), so it shows no bottleneck that is not that conjecture.
2. **A2.** "Depth $d$" has three meanings and they behave differently. One drop within $d$ steps covers
   the exact density $F(d) < 1$ (classical). Certifying a seed all the way down with drops of length
   $\le d$ covers a fraction that **falls with $L_0$ like $2^{-(1-\alpha_d)L_0}$**, not a fraction that
   levels off. Full coverage of $[1, 2^{L_0})$ needs exactly $d = D^*(L_0)$, the stopping-time record.
   No depth compression appears.
3. **Kill gate.** $\tau$ holds eventually on every seed of $3x+5$ and fails forever on every seed of
   $3x-1$. So $\tau$ says nothing about cycles; it is a statement about divergence and about the sign of $c$.

## 1. What $\tau_a$ says

Write $x_{i+1} = (3x_i+1)/2^{k_i}$, $s_a = k_0 + \dots + k_{a-1}$, and
$\tau_a(x_0)$ for $s_a > \lfloor a \log_2 3 \rfloor$, that is $2^{s_a} > 3^a$. Multiplying the $a$ steps gives

$$\frac{2^{s_a}}{3^a} = \frac{x_0}{x_a}\,P_a, \qquad P_a = \prod_{i<a}\Bigl(1 + \frac{1}{3x_i}\Bigr),$$

checked exactly on 600 cases. So $\tau_a(x_0)$ holds iff $x_a < x_0 P_a$, and it fails only when $x_a > x_0$.

**Lemma A.** For odd $x_0 \ge 1$: $\tau_a(x_0)$ holds for all large $a$ iff the orbit of $x_0$ is
eventually periodic.

*Proof.* If the orbit enters a cycle of shape $(a', b')$, then $x_a$ is bounded, and $P_a$ is multiplied by
$2^{b'}/3^{a'} > 1$ each period, so $x_a < x_0 P_a$ from some point on. Conversely, if the orbit is not
eventually periodic its values are distinct odd integers, so
$P_a \le \exp\bigl(\tfrac13\sum_{m \le a} \tfrac{1}{2m-1}\bigr) \le C a^{1/6}$. If $\tau_a$ held for all
$a \ge A$, the $N - A$ distinct odd values $x_A, \dots, x_{N-1}$ would all lie below $C x_0 N^{1/6}$,
which is impossible for large $N$. $\blacksquare$

Two consequences. First, "$a_{\min}(L_0)$ is finite for every $L_0$" is exactly "no divergent orbit".
Second, a nontrivial cycle of $3x+1$, if one existed, would pass $\tau_a$ for all large $a$: the
$\tau$ family cannot see cycles. The same proof works for $3x+c$ with $1 \le c \le 5$ (the exponent
is $c/6 < 1$).

## 2. A1 — the horizon curve

The literal definition, the least $a$ at which every seed passes, is $a_{\text{first}}$. Because
$\tau_a(x_0)$ is not monotone in $a$, the horizon that matters is
$a_{\text{stable}}(L_0) = 1 + \max\{a : \tau_a(x_0)\ \text{fails for some odd}\ x_0 < 2^{L_0}\}$.
They differ at $L_0 = 15, 16, 17$.

| $L_0$ | $a_{\text{first}}$ | $a_{\text{stable}}$ | last blocking seed $x_0^*$ | $a_{\text{stable}}/L_0$ | vs 12.607 | $D^*(L_0)$ | record seed |
|---|---|---|---|---|---|---|---|
| 4 | 5 | 5 | 9 | 1.250 | 0.099 | 4 | 7 |
| 5 | 40 | 40 | 27 | 8.000 | 0.635 | 37 | 27 |
| 6 | 40 | 40 | 27 | 6.667 | 0.529 | 37 | 27 |
| 7 | 40 | 40 | 27 | 5.714 | 0.453 | 37 | 27 |
| 8 | 41 | 41 | 231 | 5.125 | 0.407 | 37 | 27 |
| 9 | 46 | 46 | 327 | 5.111 | 0.405 | 37 | 27 |
| 10 | 57 | 57 | 871 | 5.700 | 0.452 | 51 | 703 |
| 11 | 58 | 58 | 1161 | 5.273 | 0.418 | 51 | 703 |
| 12 | 68 | 68 | 2919 | 5.667 | 0.449 | 51 | 703 |
| 13 | 69 | 69 | 6919 | 5.308 | 0.421 | 51 | 703 |
| 14 | 70 | 70 | 9225 | 5.000 | 0.397 | 66 | 10087 |
| 15 | 70 | 79 | 32415 | 5.267 | 0.418 | 66 | 10087 |
| 16 | 96 | 101 | 60975 | 6.312 | 0.501 | 85 | 35655 |
| 17 | 98 | 101 | 60975 | 5.941 | 0.471 | 85 | 35655 |
| 18 | 111 | 111 | 142587 | 6.167 | 0.489 | 85 | 35655 |

$D^*(L_0)$ is the largest first-drop time (odd steps until $x_a < x_0$). $a_{\text{stable}} \ge D^*$
always, and it is larger because an orbit can climb back above its start after its first drop
(27 drops to 23 at step 37, then 35 and 53 put it above 27 again until step 39).

How the table was made exact: seeds are swept in increasing order; a seed stops as soon as its orbit
sits on a smaller seed whose whole forward orbit stays below $x_0$, since a failure needs $x_a > x_0$.
A slow recomputation with no shortcut agrees on every seed below $2^{10}$.

Reading. The ratio does not approach 12.607 on this range and nothing here says when it would. The
Stage 233 horizons (80, 105, 135, 160 for $L_0 = 6, 8, 10, 12$) are 2.0 to 2.6 times larger than needed.
The curve is a record table of a classical quantity; a bound on it that a theory proves for every
$L_0$ is a proof of no divergence, by Lemma A. I found no structure in it beyond that.

## 3. A2 — what a depth-$d$ certificate covers

**Tier (i), the literal $y_k$ generalization: reach 1 within $d$ odd steps.** Counted by the backward tree
from 1. At depth 1 it is exactly the family $y_k = (4^k-1)/3$. Sparse: at $d = 8$ the density falls
from 0.383 ($L_0 = 8$) to 0.0128 ($L_0 = 18$); the count below $2^{18}$ is
9, 36, 93, 208, 398, 684, 1136, 1678 for $d = 1..8$, of 131,072.

**Tier (ii), one drop within $d$ steps** ($x_j < x_0$ for some $j \le d$). The exact 2-adic density is

| $d$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| $F(d)$ | 1/2 | 5/8 | 3/4 | 51/64 | 109/128 | 7/8 | 911/1024 | 3729/4096 |

and the measured fractions below $2^{18}$ equal these to six decimals. This is the classical sieve
(Terras, Everett): it removes $F(d)$ of the seeds and leaves $\theta_d = 1 - F(d) > 0$. A drop by itself
certifies $\tau$ only together with an induction hypothesis on the smaller seed.

**Tier (iii), the closure $C_d$:** $1 \in C_d$, and $x_0 \in C_d$ when some $j \le d$ has $x_j < x_0$ and
$x_j \in C_d$. This is what constant depth certifies with no outside help. Fractions $\mu_d(L_0)$ of
odd seeds below $2^{L_0}$:

| $L_0$ | $d=1$ | $d=2$ | $d=3$ | $d=4$ | $d=5$ | $d=6$ | $d=7$ | $d=8$ |
|---|---|---|---|---|---|---|---|---|
| 6 | 0.2188 | 0.3750 | 0.6562 | 0.7812 | 0.8125 | 0.8125 | 0.8125 | 0.8125 |
| 10 | 0.0527 | 0.1562 | 0.4141 | 0.4609 | 0.5293 | 0.5508 | 0.5566 | 0.5879 |
| 14 | 0.0126 | 0.0721 | 0.2797 | 0.3438 | 0.4406 | 0.4709 | 0.4943 | 0.5400 |
| 18 | 0.0031 | 0.0324 | 0.1905 | 0.2624 | 0.3814 | 0.4280 | 0.4660 | 0.5209 |

Proved: $\mu_d(L_0) \le$ (one-drop fraction) $\to F(d) < 1$, so the ceiling is strictly below 1 at every
fixed $d$, and $\mu_d(L_0) = 1$ iff $d \ge D^*(L_0)$ (checked at every $L_0$).

Measured: $\mu_d(L_0)$ is strictly decreasing in $L_0$ for $L_0 \ge 8$ at every $d \le 8$. It does not
level off at $F(d)$.

**Exponent formula for the canonical chain.** Restrict to first drops: $x_0 \to y_1 \to \dots \to 1$ with
$y_{i+1}$ the first orbit value below $y_i$, and ask that every link has length $\le d$. A first-drop
word $w$ of length $j$ and shift $s$ maps its residue class onto an arithmetic progression of modulus
$3^j$ scaled by $\lambda_w = 3^j/2^s$. If the closure is spread evenly over residues modulo $3^j$
(a hypothesis, not proved), the count below $N$ satisfies
$c(N) = \sum_w 3^{-j_w}\, c(\lambda_w N)$, so $c(N) \sim N^{\alpha_d}$ with

$$\sum_{w:\ j_w \le d} 3^{-j_w(1-\alpha_d)}\, 2^{-s_w \alpha_d} = 1 .$$

At $\alpha = 1$ the left side is $F(d) < 1$, so $\alpha_d < 1$ and the chain closure has density
$2^{-(1-\alpha_d)L_0}$.

| $d$ | measured slope of $\log_2 \mu^{\text{chain}}_d$, $L_0 = 10..18$ | predicted $-(1-\alpha_d)$ | $\theta_d$ | any-drop closure slope |
|---|---|---|---|---|
| 1 | $-0.5175 \pm 0.0036$ | $-0.5073$ | 0.5000 | $-0.5175 \pm 0.0036$ |
| 2 | $-0.3602 \pm 0.0039$ | $-0.3672$ | 0.3750 | $-0.2877 \pm 0.0027$ |
| 3 | $-0.2520 \pm 0.0027$ | $-0.2488$ | 0.2500 | $-0.1420 \pm 0.0016$ |
| 4 | $-0.2010 \pm 0.0012$ | $-0.2007$ | 0.2031 | $-0.1021 \pm 0.0011$ |
| 5 | $-0.1502 \pm 0.0015$ | $-0.1486$ | 0.1484 | $-0.0606 \pm 0.0023$ |
| 6 | $-0.1297 \pm 0.0010$ | $-0.1250$ | 0.1250 | $-0.0451 \pm 0.0029$ |
| 7 | $-0.1114 \pm 0.0011$ | $-0.1099$ | 0.1104 | $-0.0303 \pm 0.0028$ |
| 8 | $-0.0905 \pm 0.0015$ | $-0.0893$ | 0.0896 | $-0.0197 \pm 0.0023$ |

The $\pm$ is the standard error of a 9-point least-squares fit; the points are nested counts, not
independent samples, so read it as a fit residual. Scale check at $d = 1$ (strictly descending orbits,
built backwards to $2^{36}$, 191,369 seeds): local exponents 0.4986, 0.4922, 0.4930, 0.4921 against
$\alpha_1 = 0.4927$. To first order $1 - \alpha_d \approx \theta_d / E_d$ with $E_d$ the mean log drop,
which is why the predicted column tracks $\theta_d$.

The any-drop closure is larger (later drops are allowed), decays more slowly, and I have no formula for
it. Its decay is measured, not proved.

Larger depths on the chain: $\mu_{12}(18) = 0.467$, $\mu_{16}(18) = 0.552$, $\mu_{24}(18) = 0.625$,
$\mu_{36}(18) = 0.970$, $\mu_{85}(18) = 1$.

**Answer to A2.** The ceiling is strictly below 1 at every constant depth, and it is not a plateau: it
drifts down as $L_0$ grows. Covering a fixed fraction needs $\theta_d \lesssim 1/L_0$, so $d$ growing with
$L_0$; covering everything needs $d = D^*(L_0)$. The reason is unbounded excursion depth: each link of the
descent chain independently risks a long excursion, and the chain has about $L_0$ links. There is no
algebraic compression, and no positive-density set that constant depth certifies unaided.

## 4. Sibling gate

Seeds below $2^8$ coprime to $c$; "late" means a failure in the last quarter of the horizon; "periodic"
means the point reached at the horizon recurs.

| map | horizon | seeds | periodic | periodic failing late | not periodic, failing late | $a_{\text{stable}}$ of the rest |
|---|---|---|---|---|---|---|
| $3x+1$ | 400 | 128 | 128 | 0 | 0 | 41 |
| $3x+5$ | 6000 | 102 | 102 | 0 | 0 | 1355 |
| $3x-1$ | 400 | 128 | 128 | 128 | 0 | — |
| $5x+1$ | 1200 | 128 | 26 | 0 | 102 | 349 |

$3x+5$ has four nontrivial primitive cycles (19, 23, 187, 347) and passes $\tau$ on every seed; its
horizon is long (1355) because the cycles at shape $(17, 27)$ have $2^{27}/3^{17} = 1.039$, so $P_a$ grows
slowly. $3x-1$ fails on every seed because its cycles have $2^b < 3^a$. On $5x+1$ the 26 seeds that
reach a cycle pass and the other 102 are still failing at $a = 1200$. This is Lemma A on each map: $\tau$
separates bounded from unbounded orbits when $c > 0$, and nothing else.

## 5. Two corrections to the Stage 233 framing

These are my reading; they should be checked by whoever picks this up.

1. **$\tau_{a,L_0}$ as written has no variables.** It is a conjunction of $2^{L_0-1}$ closed instances,
   each settled by running $a$ steps, so its size is exponential in $L_0$ and its proof is evaluation.
   Krajíček's $\tau$-formulas for a map $g$ and a string $y$ outside its range have the input bits of $g$
   as variables and say $g(x) \ne y$. The Stage 233 formula is not of that kind, and its hardness as a
   propositional formula is not the hardness of non-divergence; the latter lives in the quantifier over
   $L_0$.
2. **The range of $G_{a,b}$ is decidable by forward simulation.** That is why $y_k \notin \mathrm{Im}(G_{a,b})$
   is immediate, and it is also why $G_{a,b}$ is not a candidate hard generator: $G(x) \ne y$ follows from
   running the inverse on $y$. "`PV_1` proves `dWPHP`$(G_{a,b})$" is true and carries no information about
   Collatz. I have not written the `PV_1` derivation out.

## 6. Status

- Exact: the horizon table, $F(d)$, the closure table, $\mu_d = 1 \iff d \ge D^*$, the identity, the sibling table.
- Proved: Lemma A; $\mu_d(L_0) \le F(d) + o(1) < 1$.
- Derived under a stated hypothesis and matched by data: the exponent $\alpha_d$ for the chain closure.
- Measured only: decay of the any-drop closure.
- Not done: nothing above $2^{18}$ except the $d = 1$ tree; no Lean.
- Kill gate outcome: fired on both clauses. $\tau$ is not a cycle tool, and constant depth has no
  positive-density ceiling to offer.
