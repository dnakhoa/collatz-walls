# Stage 23 — A Direct Proof Attempt on the Global Carry

> **Scripts:** [`global_carry_attempt_lab.py`](global_carry_attempt_lab.py) (`9.7s`, exit `0`),
> [`core10_dfs_cert.c`](core10_dfs_cert.c) (`cc -O3 -DMAX_W=10`, exit `0`, `283s` single thread),
> [`survival_hist.c`](survival_hist.c) (`cc -O3 -DBMAX=36`, exit `0`, `348s` single thread).

**Outcome: the Global Carry is not proved here.** Four independent methods were run to the point
where each one stops, and a literature check was made for a fifth.

| Method | What it gives | Where it stops |
| :--- | :--- | :--- |
| 1. Hamming-weight induction (§1–4) | Core = Ballot; $\Sigma(10) = 818$ | closing the induction is equivalent to the statement |
| 2. Periodic shadowing (§5) | no rational has an aperiodic parity sequence with initial critical exponent $> \log_2 3$; none is Sturmian | removes only sequences with long initial repetitions |
| 3. Integers against Haar measure (§6) | all $3.4 \times 10^{10}$ odd $n < 2^{36}$ survive at the 2-adic rate, ratio `1.0000` | there is no finite-size bias to exploit |
| 4. Second-phase structure (§7) | the carry is the binary expansion of a 3-adic residue | $L^2$ bounds are weaker than the trivial bound |
| Literature (§8) | nothing published closes the gap or pre-empts §1–7 | |

---

## 0. The statement

For $x \in \mathbb{N}^+$ let $T(x) = x/2$ ($x$ even), $(3x+1)/2$ ($x$ odd), let $a_t(x)$ be the
number of odd steps among the first $t$, and

$$\sigma_c(x) = \min\{t \ge 1 : 2^t > 3^{a_t(x)}\}, \qquad
\mathcal{S}_K = \{r \bmod 2^K : 3^{a_t(r)} > 2^t \text{ for } 1 \le t \le K\}.$$

**Global Carry (GC):** $\sigma_c(n) < \infty$ for every $n \in \mathbb{N}^+$, i.e.
$\mathcal{S}_\infty \cap \mathbb{N}^+ = \emptyset$.

How GC sits next to the Collatz conjecture:

- **Collatz $\Rightarrow$ GC.** If $n \in \mathcal{S}_\infty$ then
  $T^t(n) = (3^{a_t} n + N_t)/2^t > n$ for all $t \ge 1$, so $n$ never reaches $1$ (and
  $1 \notin \mathcal{S}_2$).
- **GC $\Rightarrow$ no divergent orbit needs one more input.** By Stage 17 (Theorem A2) a forward
  minimum $n$ of a divergent orbit, or the minimum of a nontrivial cycle, lies in the Core below.
  GC gives it a finite $\sigma_c(n) = t$, but a drop at time $t$ additionally needs
  $n > N_t/(2^t - 3^{a_t})$. That is Terras's coefficient-stopping-time conjecture
  ($\sigma = \sigma_c$), open in general and certified here on every Core node of weight
  $\le 10$. A violation forces $\sigma_c(n) \ge n^{c}$ for a fixed $c > 0$ (Rhin), the same
  polynomial-glide exclusion as Stage 9.3.

---

## 1. Theorem 1 (Core = Ballot)

Write an odd $R$ as $R = \sum_{i=1}^{w} 2^{e_i}$, $0 = e_1 < \dots < e_w$, with prefixes
$R_i = \sum_{l \le i} 2^{e_l}$. Stage 15 calls $R$ *firewall-free* (in $\mathrm{Core}(w)$) when
$\sigma_c(R_i) > e_{i+1}$ for every $i < w$.

**Theorem 1.** $R$ is firewall-free if and only if $R - 2^{e_w} \in \mathcal{S}_{e_w}$. Hence

$$\mathrm{Core} = \{1\} \cup \{2^K + r : K \ge 1,\ r \in \mathcal{S}_K\}, \qquad
\#\{R \in \mathrm{Core}(w) : \text{top bit } K\} = \#\{r \in \mathcal{S}_K : W(r) = w - 1\}.$$

*Proof.* The first $k$ parities of $x$ depend only on $x \bmod 2^k$. Since
$R \equiv R_i \pmod{2^{e_{i+1}}}$, the condition $\sigma_c(R_i) > e_{i+1}$ says exactly that the
ballot inequalities $3^{a_t} > 2^t$ hold for $R$ at $t = 1, \dots, e_{i+1}$. The conditions for
$i < w$ are nested, so together they say the inequalities hold at $t = 1, \dots, e_w$, which is
$R \bmod 2^{e_w} \in \mathcal{S}_{e_w}$. $\blacksquare$

This is Terras's periodicity theorem in the lab's vocabulary, not a new fact. What it buys:

1. **Exact count by bit-length.** The number of firewall-free odd integers with exactly $K + 1$
   bits is $|\mathcal{S}_K|$, the ballot number of Stage 3. `0` mismatches against the Stage 15
   definition over all `32,767` odd integers below $2^{16}$, and all seven published `FreeCnt`
   values (`32, 89, 281, 874, 2903, 9245, 31730`) equal $\sum_{K < B} |\mathcal{S}_K|$.
2. **A checksum for the DFS certificates.** The weight-by-weight DFS and a length-by-length
   enumeration of $\mathcal{S}_K$ are different algorithms for the same table. They agree on every
   cell: Python $w \le 7$, $K \le 22$ (`0` disagreements), and the C histogram for
   $w \le 10$ against the same enumeration (`106` cells, `0` disagreements).
3. **Bits of $r$ are deviations.** With $g_k(r)$ the $k$-th parity of the truncation
   $r \bmod 2^k$, the bit $r_k$ equals $p_k \oplus g_k$. So $W(r)$ counts how often a ballot word
   leaves the continuation its own prefix would have taken, and a positive integer is a word
   that eventually never leaves it.

---

## 2. Equivalent forms, and why the weight induction cannot close

Let $\Sigma_c(w) = \sup\{\sigma_c(x) : W(x) \le w\}$ and
$m(K) = \min\{W(r) : r \in \mathcal{S}_K\}$.

**Proposition 2.** The following are equivalent:

1. GC.
2. $\mathrm{Core}(w)$ is finite for every $w$.
3. $\Sigma_c(w) < \infty$ for every $w$.
4. $m(K) \to \infty$.
5. The Core tree (children of $R$: $R + 2^A$, $\mathrm{bits}(R) \le A < \sigma_c(R)$) is locally
   finite.

*Proof.* A node $R$ has $\sigma_c(R) - \mathrm{bits}(R)$ children, so (5) says that $\sigma_c$
is finite on the Core. Then (1) $\Rightarrow$ (5) is immediate and (5) $\Rightarrow$ (2) follows
by induction from $\mathrm{Core}(1) = \{1\}$. If
$n \in \mathcal{S}_\infty \cap \mathbb{N}^+$ has weight $w$, Theorem 1 puts $n$ in
$\mathrm{Core}(w)$ and $n + 2^A$ in $\mathrm{Core}(w+1)$ for every $A \ge \mathrm{bits}(n)$, so
(2) fails; thus (2) $\Rightarrow$ (1). Every $x$ of weight $w$ is in $\mathrm{Core}(w)$ or has
$\sigma_c(x) = \sigma_c(R_i)$ for a proper prefix, so $\Sigma_c(w)$ is a maximum over
$\bigcup_{j \le w} \mathrm{Core}(j)$, giving (2) $\Leftrightarrow$ (3). Finally
$m(K) > j \iff K \ge \Sigma_c(j)$, so $m$ is the inverse function of $\Sigma_c$ and
(3) $\Leftrightarrow$ (4). $\blacksquare$

Consequences for the Stage 15–18 programme:

- The step from weight $w$ to $w + 1$ needs $\sigma_c < \infty$ on $\mathrm{Core}(w)$. Since every
  integer is a Core node or inherits $\sigma_c$ from one, "finite on the Core" *is* GC. Each
  certified $\Sigma(w)$ is a finite check that happened to terminate; nothing in it bounds the
  next one.
- Form (4) is the cleanest target: *ballot survivors cannot stay sparse.* Any unbounded lower
  bound on the Hamming weight of elements of $\mathcal{S}_K$ proves GC, at any rate of growth.
  Certified: $m(K) \ge 11$ for $K \ge 818$ (Section 4).
- König's lemma locates the two kinds of survivor in one picture: infinite paths of the Core
  tree are the elements of $\mathcal{S}_\infty$ with infinitely many one-bits (for example $-1$,
  $-5$, $-17$); a node of infinite degree would be an element of
  $\mathcal{S}_\infty \cap \mathbb{N}^+$.

---

## 3. Is there structure in the Core that a proof could use?

If sparse integers died faster, or slower, than the ballot statistics predict, the gap would be a
lead. Two measurements say there is none.

### 3.1 First moment

If the parities an integer takes after its last deviation behaved like fair coin flips, the
expected number of weight-$j$ residues in $\mathcal{S}_K$ would be
$\binom{K-1}{j-1} |\mathcal{S}_K| / 2^{K-1}$, and

$$\mathrm{MF}(w) = \sum_{K \ge 1} \binom{K-1}{w-2} \frac{|\mathcal{S}_K|}{2^{K-1}}, \qquad
\frac{\mathrm{MF}(w+1)}{\mathrm{MF}(w)} \to \frac{\lambda}{1 - \lambda} = \frac{1}{2^{\eta} - 1} = 28.3311,$$

with $\eta = 1 - H_2(\log_3 2) = 0.05004447$ and $\lambda = 2^{-\eta}$ (Stage 14).

| $w$ | exact $\|\mathrm{Core}(w)\|$ | $\mathrm{MF}(w)$ | exact / MF | growth, exact | growth, MF | first-moment ceiling | $\Sigma(w)$ |
| :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `4` | `5` | `6.717e2` | `0.00744` | `2.500` | `14.688` | `275` | `59` |
| `5` | `103` | `1.202e4` | `0.00857` | `20.600` | `17.902` | `431` | `137` |
| `6` | `1,786` | `2.397e5` | `0.00745` | `17.340` | `19.935` | `592` | `214` |
| `7` | `31,207` | `5.109e6` | `0.00611` | `17.473` | `21.313` | `757` | `365` |
| `8` | `585,311` | `1.139e8` | `0.00514` | `18.756` | `22.300` | `924` | `552` |
| `9` | `11,713,071` | `2.625e9` | `0.00446` | `20.012` | `23.044` | `1,092` | `634` |
| `10` | `246,588,062` | `6.203e10` | `0.00398` | `21.052` | `23.626` | `1,261` | `818` |
| `11` | `5,416,545,520` | `1.494e12` | `0.00362` | `21.966` | `24.092` | `1,432` | — |

- The growth factor of the Core is the mean number of children, and it tracks the fair-coin
  value from below: `0.82` of the model's growth at $w = 7$, `0.91` at $w = 11$. Whether the exact growth reaches `28.33` is not established.
- `exact/MF` is small. This is consistent with a founder effect: the first nodes are
  deterministic and short-lived ($1$ dies at $t = 2$, $3$ at $t = 4$, $7$ at $t = 7$), which
  shifts the whole population to shorter bit-lengths (mean top bit `149.6` exact against `225.8`
  in the model at $w = 10$).
- The largest $K$ at which the model still expects one weight-$w$ survivor is a ceiling for
  $\Sigma(w)$. Every certified value sits below it, at `0.21` to `0.65` of the ceiling for
  $w \ge 4$.

### 3.2 Local reproduction law

Each Core node is born at its top bit $K$ with margin $m = a_K \log_2 3 - K$ and then lives
$\sigma_c(R) - K$ more steps. Compared with the first-passage time below $0$ of a walk with fair
steps $+(\log_2 3 - 1)$ and $-1$ started at $m$ (`32,993` nodes of weight $6$ and $7$):

| Birth margin $m$ | Nodes | Mean life exact / walk | $P(L > 20)$ exact / walk | $P(L > 50)$ exact / walk |
| :---: | ---: | :---: | :---: | :---: |
| `[0.0, 0.5)` | `1,399` | `3.99 / 4.02` | `0.0329 / 0.0325` | `0.0043 / 0.0043` |
| `[1.0, 1.5)` | `2,646` | `8.31 / 8.55` | `0.0877 / 0.0972` | `0.0140 / 0.0130` |
| `[2.0, 3.0)` | `5,814` | `13.77 / 13.99` | `0.1870 / 0.1967` | `0.0256 / 0.0297` |
| `[4.0, 6.0)` | `7,501` | `25.44 / 25.74` | `0.4845 / 0.4857` | `0.0957 / 0.0989` |
| `[6.0, 8.0)` | `3,681` | `35.62 / 35.26` | `0.7291 / 0.7175` | `0.1923 / 0.1898` |
| `[8.0, 12.0)` | `1,571` | `46.57 / 46.38` | `0.8918 / 0.8907` | `0.3335 / 0.3372` |
| all | `32,993` | `19.686 / 19.659` | | |

The first step a node takes on its own is odd with frequency `0.4927` ($w = 6$) and `0.5041`
($w = 7$). Within sampling error a sparse node lives exactly as long as a fair walk from the same
margin. The Core is a supercritical branching tree with random-walk lifetimes: it explodes in
size, and each individual node dies with probability one in the model. GC is the statement that
"with probability one" is "always", and the weight direction offers no bias that would turn one
into the other.

---

## 4. Weight 10

[`core10_dfs_cert.c`](core10_dfs_cert.c) is the Stage 18 DFS with the weight limit as a
parameter. With `MAX_W=10` it traces all **`246,588,062`** nodes of $\mathrm{Core}(10)$ (the
count Stage 18 announced as the next horizon) with **`0`** coefficient mismatches:

| $w$ | $\|\mathrm{Core}(w)\|$ | $\Sigma(w)$ | `MaxBitLen` | `CoeffMismatches` | Extremal witness |
| :---: | ---: | ---: | ---: | ---: | :--- |
| `9` | `11,713,071` | `634` | `441` | `0` | `2^0+2^1+2^2+2^6+2^39+2^47+2^98+2^339+2^440` |
| `10` | `246,588,062` | `818` | `593` | `0` | `2^0+2^1+2^2+2^6+2^39+2^47+2^98+2^339+2^530+2^592` |

**Statement.** Every odd integer of Hamming weight $w \le 10$ has $\sigma = \sigma_c \le 818$.
No such integer is the minimum of a divergent orbit or of a nontrivial cycle. The next class has
$|\mathrm{Core}(11)| = 5{,}416{,}545{,}520$ nodes.

Both numbers were bracketed before the run: the growth trend of Section 3.1 gave
$|\mathrm{Core}(11)| \approx 5.38$–$5.42 \times 10^9$ (factor `21.8`–`22.0`; observed `21.966`),
and the first-moment ceiling gave $\Sigma(10) \le 1261$.

Grade of support: the lower bound $\Sigma(10) \ge 818$ is re-verified in Python (the witness is
firewall-free and has $\sigma = \sigma_c = 818$). The upper bound rests on one C program, the
same code path as Stage 18. Its independent checks are the checksum of Section 1 (bit-lengths
$\le 23$ only), the per-weight totals, and the identity
$|\mathrm{Core}(11)| = \sum_{R \in \mathrm{Core}(10)} (\sigma(R) - \mathrm{bits}(R))$. A second
implementation, as in Stage 22, has not been written. The witness for $w = 10$ is not an
extension of the $w = 9$ witness (bit `440` gives way to `530`), so $\Sigma(w)$ cannot be found
by greedy extension.

---

## 5. Method 2 — periodic shadowing

Positive integers are the 2-adic integers that are far from every periodic point: an integer can
follow a periodic parity pattern only for about as many steps as it has bits.

**Lemma S.** Let $u$ be a parity word of length $b$ with $a$ ones, and
$q_u = N_u/(2^b - 3^a)$ the rational whose parity sequence is $u^\infty$. If $x \in \mathbb{N}^+$,
$x \ne q_u$, and the parity sequence of $x$ agrees with $u^\infty$ on its first $L$ terms, then

$$L < b + (\log_2 3 - 1)\,a + \log_2(x + 1).$$

For a rational $x = p/d$ with $d$ odd the same argument gives
$L < b \log_2 3 + \log_2(|p| + d)$.

*Proof.* Two 2-adic integers share their first $L$ parities iff they are congruent mod $2^L$, so
$2^L$ divides the nonzero integer $(2^b - 3^a)\,p - N_u d$. With
$N_u \le 2^{b-a}(3^a - 2^a)$ its absolute value is below $2^{b}(3/2)^a(x + 1)$ when $d = 1$,
$x > 0$, and below $3^b(|p| + d)$ in general. $\blacksquare$

**Theorem B.** Let $x$ be a rational with odd denominator whose parity sequence $v$ is not
eventually periodic. Every prefix of every tail of $v$ of the form $u^e$ ($e \ge 1$ real) has
$e < \log_2 3 + O(1/|u|)$. Hence the initial critical exponent of every tail is at most
$\log_2 3 = 1.585$, and at most $1 + (\log_2 3 - 1)\bar\theta$ for a positive integer whose
odd steps have upper density $\bar\theta$.

**Corollary.** No rational with odd denominator, in particular no integer, has a Sturmian or
eventually Sturmian parity sequence: every Sturmian sequence has initial critical exponent
$\ge 2$ (Berthé–Holton–Zamboni, *Acta Arith.* 122 (2006), as stated in the abstract; the paper
itself was not read here).

Check: `1,264,600` pairs (integer, period) in the lab and `8,702,448` in a longer run, `0`
violations, largest `L - bound` $= -0.727$, so the lemma is within one step of sharp.

Reach: the lowest path of $\mathcal{S}_\infty$ is a Sturmian word of slope $\log_3 2$, so the
boundary of the ballot set contains no rational. But a typical element of $\mathcal{S}_\infty$
has no long initial repetitions at all, and the theorem says nothing about it. The congruence
behind Lemma S is classical; the statement as a bound on the initial critical exponent, and the
Sturmian corollary, were not found in the survey of §8.

---

## 6. Method 3 — integers against Haar measure, past the bit-length

For $T \le B$ the count $N(B,T) = \#\{\text{odd } n < 2^B : \sigma_c(n) > T\}$ equals
$2^{B-T}|\mathcal{S}_T|$ exactly. For $T > B$ nothing is known, and this is where a finite
integer could differ from a typical 2-adic one. [`survival_hist.c`](survival_hist.c) computes
$\sigma_c$ for all $3.4 \times 10^{10}$ odd $n < 2^{36}$:

| $T/B$ ($B = 36$) | $N(B,T)$ | Haar prediction $2^B \mu(\mathcal{S}_T)$ | ratio |
| :---: | ---: | ---: | ---: |
| `1.5` | `168,001,304` | `167,991,772.6` | `1.0001` |
| `2` | `67,674,455` | `67,675,979.7` | `1.0000` |
| `3` | `11,443,819` | `11,444,998.5` | `0.9999` |
| `4` | `2,384,935` | `2,385,858.3` | `0.9996` |
| `5` | `508,126` | `505,831.8` | `1.0045` |
| `6` | `108,892` | `108,688.9` | `1.0019` |
| `8` | `6,282` | `6,178.9` | `1.0167` |
| `10` | `358` | `363.2` | `0.9856` |

Integers below $2^{36}$ survive at exactly the 2-adic rate out to ten times their bit-length;
the deviations are the size of the counting noise (orbits merge, so the noise is somewhat above
Poisson). At $B = 16$ and $20$ the same table shows ratios of `0.39`–`0.80` at $T \ge 5B$, on
expected counts of `1`–`250`; at $B = 28$ the ratios there are above one. Stage 17 read the
$B = 16$ column as finite integers "plunging" below the $\mathbb{Z}_2$ rate and going extinct.
That was small-number noise: the expected count at $T = 160$ was `1.13`.

Consequence: there is no finite-size effect that makes integers die faster than Haar-typical
points. The carry after the bit-length is statistically invisible in the generic direction,
just as §3 found in the sparse direction.

---

## 7. Method 4 — what the second phase is

For $n < 2^B$ with parity word $v$ ($a$ ones), the value after the free coordinates run out is

$$T^B(n) = \bigl(2^{-B} N(v) \bmod 3^{a}\bigr), \quad \text{the least non-negative residue}$$

(`0` failures over all `16,382` pairs $n < 2^B$, $B \le 13$). So the parities of $n$ at times
$B, B+1, \dots$ are the binary digits of a number defined by a congruence modulo a power of
$3$: the Global Carry is the independence of base-2 digits from base-3 residues along one
specific sequence.

Two ways to use this were tried on paper:

- **Fourier/Parseval.** Writing $N(B,T)$ as a sum over characters of $\mathbb{Z}/2^T$ and
  applying Cauchy–Schwarz with the exact identity
  $\sum_h |F(h)|^2 = 2^T |\mathcal{S}_T|$ gives
  $N(B,T) \le 2^{B-T}|\mathcal{S}_T| + (2^B |\mathcal{S}_T|)^{1/2}$, which is weaker than the
  trivial $N(B,T) \le |\mathcal{S}_B|$ for every $T \ge B$. This is the Stage 8 $L^2$ no-go
  again.
- **Tao's Fourier decay** for the 3-adic Syracuse distribution is the only known estimate that
  controls such digits. It is polynomial in the depth and holds on average over $n$, which is
  what yields "almost all" theorems. An emptiness statement needs the error to be smaller than
  a main term of size $2^{B - \eta T}$ with $T \approx 20B$, which no averaged estimate can
  supply.

---

## 8. Literature check

Two search passes, snippet-level except where a paper was opened.

- **Divergence, pointwise.** Divergent rational trajectories have $\liminf a_t/t \ge \log_3 2$
  (Lagarias 1985 for integers; Monks–Yazinski 2004 for rationals, both as cited by López–Stoll below). Tao (2019/2022): almost all
  orbits attain almost bounded values, in logarithmic density; no strengthening for the original
  map was found. Krasikov–Lagarias (2003): $\pi_a(x) \ge x^{0.84}$; an unverified 2026 snippet
  claims `0.90` (compare Stage 20).
- **Terras's coefficient-stopping-time conjecture** is still listed as open.
- **Explicit families.** No proof was found that $2^k - 1$ has finite stopping time for all $k$,
  nor any family that is not a finite union of residue classes. No refereed work on stopping
  times stratified by Hamming weight was found.
- **Sturmian parity vectors.** López–Stoll, arXiv 2101.12747 (unrefereed), study them over
  $\mathbb{R}$ and state as a theorem that a divergent rational trajectory must have
  $\liminf a_t/t = \log_3 2$ exactly. The argument (p. 7–8, opened here) passes from the real
  limit of the series $-\sum 2^{d_i}/3^{i+1}$ being irrational to its 2-adic limit being
  aperiodic; the two limits of a series of rationals are unrelated in general, so that theorem
  is not used here. If it were true, GC would reduce to orbits of zero exponential growth.
- **Other methods with rigorous output.** String-rewriting termination (Yolcu–Aaronson–Heule,
  2021/2023): equivalent to the conjecture, proved only for weakenings. The $\mathbb{F}_2[x]$
  analogue with multiplier $t + 1$ is a theorem (Hicks–Mullen–Yucas–Zavislak 2008). Conway and
  Kurtz–Simon: the generalized problem is undecidable, $\Pi^0_2$-complete. Verification stands
  at $2^{71}$ (Barina 2025). No proof-assistant or machine-found invariant result was found
  that survives scrutiny; several 2025–2026 "proofs" are unrefereed or publicly refuted.

Nothing in this list supplies a method that distinguishes $\mathbb{N}^+$ from the rest of
$\mathbb{Z}_2$ at the level of single integers.

---

## 9. Where the attempt stops

For $t \le \mathrm{bits}(n)$ the parities of $n$ are free coordinates: $n \mapsto$ parity word is
a bijection, and the survivors are counted exactly by $|\mathcal{S}_K|$. For
$t > \mathrm{bits}(n)$ the parities are a function of the first $\mathrm{bits}(n)$ of them. GC
says no word of $\mathcal{S}_\infty$ is the self-continuation of its own prefix, and it would
follow from any bound of the form

$$\exists F : \quad \text{no } B\text{-bit integer lies in } \mathcal{S}_{F(B)}.$$

No such $F$ is known for any growth rate. The fair-coin count of $B$-bit survivors at time $T$
is about $2^{B - \eta T}$, which drops below one at $T = B/\eta = 19.98\,B$ (Stage 14's
$\gamma_{\text{crit}}$); the largest ratios in the lab's tables are $11.8$ ($n = 27$) and $9.15$
($n = 1{,}027{,}431$). So GC asks for far less than equidistribution: an exponentially small
expected count has to be shown to be zero. Density arguments bound that count; none shows it
vanishes. And none of the exact laws in this lab (firewall lemma, carry conservation, base-6
automaton, $U$-bijection) has been turned into an inequality that holds on $\mathbb{N}^+$ and
fails at $-1, -5, -17 \in \mathcal{S}_\infty$, which any proof must do.

What would count as progress from here, in order of how much it would prove:

1. Any unbounded lower bound on $m(K)$ that does not come from enumerating the Core.
2. Any $F$ as above for a positive-density, or even infinite and explicitly described, family of
   bit-lengths and integers that is not a finite union of residue classes.
3. A statistic that separates integers from fair walks. Section 3 found none among sparse
   nodes of weight $6$–$7$, and Section 6 none among all odd $n < 2^{36}$. Repeating the test at weight $10$ needs birth margins added to the output of
   [`core10_dfs_cert.c`](core10_dfs_cert.c), which records top bits only.

---

## 10. Corrections to earlier stages

1. **Stage 16, item 4** (and the README line for `DUAL_CARRY_AMPLIFIER.md`). The firewall-free
   rate is not a power law $B^{-1.5}$. By Theorem 1 it is exactly
   $\bigl(\sum_{K<B} |\mathcal{S}_K|\bigr)/(2^{B-1} - 1)$, asymptotically
   $c\,B^{-3/2}\,2^{-\eta B}$. The table's "Exp Slope" column (`0.247` falling to `0.110`) is the
   local slope $\approx \eta + 1.5/(B \ln 2)$ on its way down to $\eta = 0.0500$; the average
   slope $-\log_2(|\mathcal{S}_K|/2^K)/K$ is still `0.0537` at $K = 4000$.
2. **Stage 18, closing sentence.** GC is not shown anywhere in the lab to be "mathematically
   equivalent to generalized Mahler $3/2$ equidistribution and Baker exponential Diophantine
   gaps". Stage 11 gives an exact reformulation in fractional-part language; the proved
   equivalents are the five forms of Proposition 2.
3. **`OPEN_BARRIER.md` §2, Beast B step 1.** "The minimum of a divergent orbit lies in
   $\mathcal{S}_\infty$" is not a theorem. What Stage 17 proves is that it lies in the Core; see
   Section 0.
4. **Stage 17, item 2.** The "finite-bit $U = 0$ extinction" is not an effect. With $B = 36$ in
   place of $K = 16$ the ratio to the $\mathbb{Z}_2$ prediction is `1.0000` at $T = 2B$ and
   `0.9856` at $T = 10B$ (Section 6).
