# Stage 236 — Attack on `Axiom Kt-W3`: the zero set is the cycle set, and zero-finding is polynomial

CORE_AXES: x > 0 and c = 1 enter through the zero-set identity (D | W(v) iff W(v)/D is a positive integer cycle point) and the cycle product bound x_min <= c / (q (rho^{1/a} - 1)), rho = 2^b / q^a.
KILL_GATE_1_STAGE: Stage 236 — Axiom Kt-W3 is dead as an axiom with content if (i) a complete zero-finder runs in poly(a) seeds at every critical shape and (ii) the same axiom form holds on 3x-1, 3x+5 and 5x+1 with only the threshold a_0 changing.

> **Prior art, not claimed here.** Rational cycles $x(\mathbf v) = W(\mathbf v)/D$ and the integrality
> criterion are Böhm & Sontacchi (1978) and Lagarias (1990). The inverse parity-vector conjugacy
> is **Bernstein & Lagarias (1996)**; the rate $0.079319$ is **Lagarias & Weiss (1992)**. The product
> bound on the least cycle element is Crandall (1978) and Eliahou (1993). Nothing in §1 or §2 is new
> mathematics. What is new is the conclusion about Stages 230 and 233 in §3, and the census
> correction in §5.

Lab: `python3 topology-lab/stage236_kt_w3_attack_lab.py` — `total_errors=0`, about 5 s, exit 0,
Python 3.9.6 standard library.

## 0. Verdict

**Kill gate fired on both clauses.** No counterexample to `Axiom Kt-W3` was found, and none can be
found short of an actual Collatz cycle. What the attack shows is that the axiom has no content of
its own:

1. Every solution of $W(\mathbf v) \equiv 0 \pmod{2^b - 3^a}$ is an integer cycle, read off from the seed
   $x = W(\mathbf v)/D$. The solutions do not carry $1.585a$ bits; they carry $\log_2 x_{\min} + \log_2 a$.
2. A complete zero-finder needs at most $1/(3(\rho^{1/a}-1))$ odd seeds, $\rho = 2^b/3^a$: between 3 and 194
   seeds for every critical shape $12 \le a \le 32$, against $2^{16}$ to $2^{45}$ compositions. With the same
   Baker–Yu bound Stage 230 uses, that is at most $a^{14.3}$ seeds of $a$ steps each at every $a$.
   Zero-finding is polynomial time, so there is no one-way search for the axiom to rest on.
3. Given the Stage 230 upper bound $Kt_3 \le 15.3\log_2 a + C_0$, `Axiom Kt-W3` with threshold $a_0$ is
   **equivalent** to "no primitive cycle has length $\ge a_0$". The five-line proof in Stage 230 assumes
   its conclusion (fails G1).
4. The same axiom form holds on every sibling tested, with $a_0$ set just above that sibling's longest
   cycle (fails G2). The sibling $3x+29$ has two cycles of length 41 at the critical shape $(41, 65)$.

## 1. The zero set

For $\mathbf v = (k_0, \dots, k_{a-1})$ with sum $b$, $s_i = k_0 + \dots + k_{i-1}$,
$W(\mathbf v) = \sum_{i<a} 3^{a-1-i} 2^{s_i}$ and $D = 2^b - 3^a$.

**Rotation identity.** $2^{k_0}\, W(\sigma \mathbf v) = 3\,W(\mathbf v) + D$, where $\sigma$ rotates $\mathbf v$
left by one. (Shift the index in the sum; the new last term is $2^b$ and the lost first term is $3^a$.)

**Proposition 1 (classical).** $D \mid W(\mathbf v)$ iff $x_0 = W(\mathbf v)/D$ is an odd integer whose
first $a$ steps under $x \mapsto (3x+1)/2^{v_2(3x+1)}$ have valuations exactly $\mathbf v$ and return to $x_0$.

*Proof.* Let $x_0 = W(\mathbf v)/D \in \mathbb Z$ and $x_1 = W(\sigma\mathbf v)/D$. The identity gives
$2^{k_0} x_1 = 3x_0 + 1$. The denominator of $x_1$ divides $D$, which is odd, and it divides $2^{k_0}$,
so $x_1$ is an integer. $W(\sigma\mathbf v)$ is odd (its first term is $3^{a-1}$, the rest are even), so
$x_1$ is odd and $v_2(3x_0+1) = k_0$ exactly. Repeat $a$ times. The converse is the cycle equation. $\blacksquare$

Checked with no exception on all 48,972 compositions of the shapes $a \le 7$, $b < \min(2a+4, 15)$ for
$3x \pm 1$, $3x+5$, $3x \pm 7$ and $5x+1$: 185 zeros, each one an integer cycle point realising its word.

**Proposition 2 (classical).** On a cycle of $qx+c$ with $c > 0$, $\prod (q + c/x_i) = 2^b$, so
$x_{\min} \le c \,/\, \bigl(q\,(\rho^{1/a} - 1)\bigr)$ with $\rho = 2^b/q^a$; for $c < 0$ the same with
$1 - \rho^{1/a}$. The exact integer form $(q x_{\min} + c)^a \ge 2^b x_{\min}^a$ holds on all 68 census cycles.

So the zeros at shape $(a,b)$ are the rotations of the cycles whose least element is an odd seed below
the Proposition 2 bound. That list is complete by proof, not by search.

## 2. B1 — four complete zero-finders

- **M0** brute force over all $\binom{b-1}{a-1}$ compositions.
- **M1** meet in the middle: $W = 3^{a-h} W_{\text{left}} + 2^{t} W_{\text{right}}$, hash the left halves.
- **M2** lifting from the seed side: every zero has $x(\mathbf v) \le W_{\max}/D$ and $\mathbf v$ is the
  orbit word of $x(\mathbf v)$ (Bernstein–Lagarias), so test every odd $x$ up to that bound for closure.
- **M3** the product bound: odd seeds up to $1/(3(\rho^{1/a}-1))$, abandoned when the orbit dips below the seed.

Critical shapes $b = \lceil a\log_2 3\rceil$ (all 21 values $a = 12..32$ were run; M0 at $a = 12, 14$,
M1 at $a = 12, 14, 16, 18, 20$, M2 at $a \le 24$, M3 everywhere; rows shown are $a = 12, 16, \dots, 32$ plus the worst case):

| $a$ | $b$ | $\log_2$ compositions | M1 table ($\log_2$) | M2 seeds | M3 seeds | zeros found |
|---|---|---|---|---|---|---|
| 12 | 20 | 16.2 | 11.6 | 87 | 3 | 0 (M0, M1, M2, M3) |
| 16 | 26 | 21.6 | 15.4 | 610 | 6 | 0 (M1, M2, M3) |
| 20 | 32 | 27.1 | 19.3 | 5,889 | 16 | 0 (M1, M2, M3) |
| 24 | 39 | 33.8 | — | 11,539 | 6 | 0 (M2, M3) |
| 28 | 45 | 39.3 | — | — | 11 | 0 (M3) |
| 29 | 46 | 40.0 | — | — | 194 | 0 (M3) |
| 32 | 51 | 44.8 | — | — | 28 | 0 (M3) |

Time for the whole range: M0 0.2 s (two shapes), M1 0.7 s (five shapes), M2 0.6 s (thirteen shapes),
M3 0.001 s (all 21 shapes). Wherever two methods ran they agree. For $a \ge 25$ completeness rests on
Proposition 2 and not on an exhaustive count.

The agreement is not vacuous. On shapes that do carry zeros the three independent counts match, and
equal the sum of the cycle periods:

| map | shape | compositions | M1 = M2 = M3 | cycles (least element) |
|---|---|---|---|---|
| $3x+1$ | (12, 24) | 1,352,078 | 1 | 1 |
| $3x-1$ | (7, 11) | 210 | 7 | 17 |
| $3x-1$ | (14, 22) | 203,490 | 7 | 17, run twice |
| $3x+5$ | (12, 20) | 75,582 | 6 | 19, 23, each run four times |
| $3x+5$ | (17, 27) | 5,311,735 | 34 | 187, 347 |
| $5x+1$ | (3, 7) | 15 | 6 | 13, 17 |
| $5x+1$ | (6, 14) | 1,287 | 6 | 13, 17, run twice |

**Answer to B1.** A structure does crack $D = 2^b - 3^a$, and it is the oldest one: the zero is a small
integer, so search over the integer. The cost is polynomial in $a$ wherever $\rho - 1 \ge a^{-\kappa}$,
which the Baker–Yu bound gives at every $a$.

### What the other attacks give

**gcd gains.** For $d \mid D$: $d \mid W(\mathbf v)$ iff $\mathbf v$ is a cycle word of $3x + D/d$ with
$x = W(\mathbf v)/d$. So the table of $\gcd(W(\mathbf v), D)$ is a census of sibling cycles at one shape,
and by the rotation identity each set $\{\mathbf v : d \mid W(\mathbf v)\}$ is closed under rotation, so
counts move in blocks of $a$. With $n$ compositions and $z = (\text{count} - n/d)/\sqrt{a\,n/d}$:

| shape | $d$ | count | $n/d$ | $z$ |
|---|---|---|---|---|
| (14, 23) | 79 | 6,342 | 6,296.5 | $+0.15$ |
| (14, 23) | 45,641 | 28 | 10.9 | $+1.38$ |
| (17, 27) | 5 | 1,042,899 | 1,062,347 | $-4.58$ |
| (17, 27) | 71 | 72,420 | 74,813.2 | $-2.12$ |
| (17, 27) | 14,303 | 391 | 371.4 | $+0.25$ |
| (17, 27) | 1,015,513 $= D/5$ | 34 | 5.2 | $+3.05$ |
| (19, 31) | 19 | 4,552,438 | 4,552,275 | $+0.02$ |
| (19, 31) | 23 | 3,764,223 | 3,760,575 | $+0.43$ |
| (19, 31) | 2,254,513 | 19 | 38.4 | $-0.72$ |

Two things stand out and both are explained. At the tiny modulus $d = 5$ the count is off by $-1.8\%$
at $(17,27)$ and $+6.0\%$ at $(12,20)$: $W \bmod 5$ depends only on exponents modulo 4, a constant-factor
bias. The 34 hits at $D/5$ are the two $3x+5$ cycles 187 and 347. For $d > 16$ no count is beyond
$4\sigma$ in rotation-block units. This is wall W4 again and I did not pursue it.

**Cyclic symmetry.** Rotation reduces any search by the factor $a$ and no more. Power words give
$W(\mathbf u^m)\,(2^{b'} - 3^{a'}) = W(\mathbf u)\,(2^{mb'} - 3^{ma'})$ (600 cases, exact), so
$D_m \mid W(\mathbf u^m)$ iff $D_1 \mid W(\mathbf u)$: the symmetric ansatz returns the same problem at the
smaller shape. At $(12, 20)$, $D = 5 \cdot 59 \cdot 1753$ with $1753 = 2^{10} + 3^6$, and all 126 square
words $\mathbf{uu}$ have $1753 \mid W$ because $W(\mathbf{uu}) = (3^6 + 2^{10})\,W(\mathbf u)$. That is 10.8 of
19 bits of $D$ for free, and it never reaches the last factor.

## 3. What this does to `Axiom Kt-W3`

Let $B(a) = 15.3\log_2 a + C_0$ be the Stage 230 bound, valid for the word of every primitive cycle of
length $a$ (Baker–Yu plus forward simulation).

**Theorem 3.** Let $a_0$ be such that $(\log_2 a)^2 > B(a)$ for all $a \ge a_0$. Then `Axiom Kt-W3`
(weak form, degree 3) with threshold $a_0$ holds iff no primitive cycle of $3x+1$ has length $a \ge a_0$.

*Proof.* If there is no such cycle, Proposition 1 says there is no primitive $\mathbf v$ of length
$\ge a_0$ with $D \mid W(\mathbf v)$, and the axiom is vacuous. If there is such a cycle, its word is a
primitive zero with $Kt_3 \le B(a) < (\log_2 a)^2$, which the axiom forbids. $\blacksquare$

The same holds for the strong form $Kt_3 \ge \eta a$. Three consequences.

- Stage 230 §3 derives "no nontrivial cycle" from a statement equivalent to "no cycle of length
  $\ge a_0$" plus the $2^{71}$ lower bound $a \ge 2.056 \times 10^{20}$. Any predicate that fails on
  cycle words would serve in place of $Kt$; time-bounded complexity does no work.
- The "$1.585a$ bits against $O(\log a)$ bits" gap of Stages 230 and 233 compares two different sets. The
  $1.585a$ bits describe an arbitrary composition; a zero is never arbitrary, by Proposition 1.
- The 60,506 low-$Kt$ words tested in Stage 230 could not have produced a hit. A hit is a Collatz
  cycle, and at the lengths tested ($a \le 66$) Proposition 2 puts its least element far below the
  verified range. That experiment had no power to test the axiom.

`Axiom Kt-W3` should be retired as an axiom. What it restates is the finite-cycles conjecture for
$3x+1$ with an explicit threshold.

## 4. Scale (G3)

| $a$ | $b$ | $\log_2$ seed bound | $\log_2$ compositions | M3 |
|---|---|---|---|---|
| 41 | 65 | 10.22 | 58 | run: no cycle |
| 306 | 485 | 16.61 | 455 | run: no cycle, 0.1 s |
| 15,601 | 24,727 | 28.09 | 23,481 | not run (below $2^{71}$) |
| 79,335 | 125,743 | 32.75 | 119,441 | not run (below $2^{71}$) |

These are the convergent denominators of $\log_2 3$ with $2^b > 3^a$, the worst cases. Over all critical
shapes $12 \le a \le 3000$ the seed bound is at most $a^{2.011}$ (attained at $a = 306$). At
$a = 2.056 \times 10^{20}$ the proved bound is $a^{15.3} = 2^{1032}$ steps against $2^{3.1 \times 10^{20}}$
compositions. This is the Crandall–Eliahou argument that produced the Stage 213 bound, read as an
algorithm. Nothing changes with scale: the zero-finder stays polynomial, and whether it returns
anything is the open problem.

## 5. B2 — sibling discrimination

**Census correction.** Stage 230's "62 primitive $3x+c$ cycles, longest $a = 26$" is a window count
(least element below 4000 and no element above 2,000,000). Dropping the cap and widening the window to
least element below 8000 gives **65**. The three missed:

| $c$ | $x_{\min}$ | $(a, b)$ | largest element |
|---|---|---|---|
| $-23$ | 4819 | (12, 19) | 12,137 |
| $+29$ | 3811 | (41, 65) | 2,277,097 |
| $+29$ | 7055 | (41, 65) | 1,051,393 |

The lab reproduces 62 with the old window and 65 with the new one. A separate one-off run (19 s, not
part of the lab) with least element below 400,000 and length up to 3000 found the same 65 and no more.
So the longest known cycle in $|c| \le 49$ has $a = 41$, not 26, and the claim
that low-$Kt$ zeros occur only at $a \le 26$ is false.

**The critical shape $(41, 65)$.** $65/41$ is a convergent, $\log_2 D = 58.5$, $2^{58}$ compositions,
and $29 \mid D$.

| map | complete search | result |
|---|---|---|
| $3x+29$ | 17,286 seeds | two cycles, 3811 and 7055: 82 zeros of $W(\mathbf v) \equiv 0 \pmod{D/29}$ |
| $3x+1$ | 597 seeds | none |

The two maps differ in which small seeds close up, and in nothing else. Each of the 82 zeros is
described by about 23 bits.

**All 68 cycles** (65 of $3x+c$, 3 of $5x+1$) are zeros $c\,W(\mathbf v) = x_{\min} D$ exactly; M3 run at
each one's own shape finds it and finds nothing outside the census (65,618 seeds in total). Every zero
has description length $\log_2 x_{\min} + \log_2|c| + \log_2 a \le 23.0$ bits. There is no sibling zero that
is not low-$Kt$, and there cannot be one, by Proposition 1.

**The axiom form on siblings.** By Theorem 3 applied to $3x+c$, the axiom holds on a sibling iff $a_0$
exceeds its longest cycle. Longest known cycle per $c$:

`-49:4 -31:6 -29:8 -25:22 -23:12 -19:11 -17:4 -11:3 -1:7 +1:1 +5:17 +7:2 +11:8 +13:15 +17:18 +19:5 +23:26 +25:8 +29:41 +31:12 +35:4 +37:3 +41:8 +43:3 +47:16 +49:22`

The form is the same on $3x+1$, $3x-1$, $3x+5$ and $5x+1$. The only thing that changes is the
threshold, and the threshold is the answer. $3x+1$ is the row where the entry is 1.

**Planted zeros at every length.** Take the Sturmian word $\mathbf v$ of slope $b/a$ (description
$O(\log a)$) and put $c_{\text{red}} = D/\gcd(W(\mathbf v), D)$. Then $3x + c_{\text{red}}$ has a primitive
cycle with word $\mathbf v$, verified by forward simulation at $a = 41, 57, 100, 200$, with
$\log_2 c_{\text{red}}$ = 58.5, 89.5, 157.2, 309.4 against $\log_2 D$ = 58.5, 89.5, 157.2, 309.4. So the
congruence has low-$Kt$ solutions at every length once $c$ is free. The whole difficulty is that
$c_{\text{red}}$ must equal 1, which is a size condition on $\gcd(W, D)$: wall W3 and W4, both closed.

## 6. Status

- Proved (classical): Propositions 1 and 2. Proved here: Theorem 3, the power-word identity, the
  rotation closure of divisor hits.
- Exact and exhaustive: zero counts at the shapes in §2; the census at the stated windows.
- Conditional: Theorem 3 uses Stage 230's $B(a)$, which rests on the effective Baker–Yu bound
  ($\kappa = 14.3$). The census is complete only inside its window; "longest cycle per $c$" means
  longest known.
- Not done: M1 beyond $a = 20$ (table too large for 10 s of Python); no Lean; the tiny-modulus bias at
  $d = 5$ is reported, not analysed.
- Not shown: that `Axiom Kt-W3` is false. It is true iff the finite-cycles statement is.
