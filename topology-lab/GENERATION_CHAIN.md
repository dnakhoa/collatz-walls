# The generations chain: near-fair parities for about $J/d$ steps from a random start in any aligned dyadic block of $2^J$ integers, given joint fine-scale mixing

Companion to [`OPEN_BARRIER.md`](OPEN_BARRIER.md), Section 38, item 19 (the tenth and eleventh looks), item 17 (Hypothesis S, Proposition 38.6) and Section 36 (Proposition 36.3). The ledger holds summaries of these arguments; this note writes them out in full.

## 0. Status

- **Assumed.** One input: the Lean theorem `joint_fineScaleMixing_six` in [`lean/TwistedDecay/JointMixing.lean`](lean/TwistedDecay/JointMixing.lean), quoted in Section 2. It is Proposition 36.3 of the ledger at exponent $A = 6$. It is compiled from source with no `sorry` and standard axioms (ledger, Section 38, item 19, "What conditional on Proposition 36.3 means exactly"). That its definitions (the joint law, the offset, the oscillation) are the objects of Tao's paper and of this note is a **human reading**, not a machine check; Section 2 shows the definitions so that the reader can repeat that reading.
- **Size of the constant.** The constant is $C' = 2C \cdot 20^{6409} + 4 + 2^{481}$, with $C$ the Fourier constant of the downloaded development. So $C' > 2^{481}$, and it is of the order of $20^{6409}$ times $C$. Every bound below is of the form $C'm^{-6}$ or $C'(\log J)^{-5}$, so it says something only for $\log J$ beyond about $C'^{1/5}$. **Everything here is asymptotic only.** No bound in this note is useful at a computable size.
- **Also machine-checked and cited:** [`lean/CollatzCore/CollatzCore/Basic.lean`](lean/CollatzCore/CollatzCore/Basic.lean) (`affine`, `periodic`, `parity_periodic`, `parityVec_bijective`), [`Floor.lean`](lean/CollatzCore/CollatzCore/Floor.lean) (`iterate_lt_pow`, `floor_identity`), [`Digit.lean`](lean/CollatzCore/CollatzCore/Digit.lean) (`digit_identity`).
- **Proved here on paper, given the input:** the dictionary (Lemma 1.2); the tenth look (Lemmas 3.1 to 3.3, Proposition 3.4, Theorem 3.5); Lemmas L1 to L6 (Section 4); Theorem G\*, parts (a), (b) and (c) (Section 5; part (b) is proved in the thinning form with $(\log J)^{-5}$); Lemma L7 and Hypothesis S$(a, \beta)$ for all $0 < a < 1$, $\beta > 1 - a$ (Section 6). Section 7 adds Proposition 38.6 of the ledger, which is taken as given and is not re-proved here.
- **No step was found that could not be proved.** No GAP is marked. Section 8 lists the weakest points and the places where this text departs from the ledger's summaries.
- **Who checked what.** Written by an agent from the ledger's summaries and the Lean statement. The summaries were each read once by an independent adversarial reader (ledger, item 19). **This full text was then read once, line by line, by an independent adversarial reader (12 December 2026): correct after small repairs; the repairs that change wording are applied in this section and listed at the end of Section 8.** Nothing here is refereed.
- **Which S.** Hypothesis S is proved with $d$ read as the exact $1 - \tfrac12\log_2 3$; the ledger's item 17 writes $d = 0.2075$, and with that rounded value S is not what is proved here (Section 6). Proposition 38.6 is then applied with the exact $d$ and $g$.
- **Scope.** Random starts only, and (in Section 7) random labels. The statements are expected to hold for the map $3x - 1$ by reflection; Remark 6.3 gives a sketch, not a proof. **Nothing here concerns every orbit. This is not a proof of the Collatz conjecture.**

## 1. Notation and the dictionary

### 1.1 The map

$T(y) = y/2$ for even $y$ and $T(y) = (3y+1)/2$ for odd $y$, on $\mathbb{Z}_{\ge 0}$. For $N \ge 0$ write $\varepsilon_t = \varepsilon_t(N) = T^t(N) \bmod 2$ for the parities and $K_t = K_t(N) = \varepsilon_0 + \dots + \varepsilon_{t-1}$ for the number of odd steps among the first $t$. The *parity word* of $N$ of length $J$ is $(\varepsilon_0, \dots, \varepsilon_{J-1})$.

- **Affine formula** (`affine`). $2^t T^t(N) = 3^{K_t}N + c_t$ with
  $$c_t = \sum_{s < t,\ \varepsilon_s = 1} 3^{K_t - 1 - K_s}\,2^s \ \ge\ 0 .$$
  *Proof.* $c_0 = 0$ and $c_{t+1} = 3^{\varepsilon_t}c_t + \varepsilon_t 2^t$, from $2T(y) = 3^{\varepsilon}y + \varepsilon$. The closed form satisfies the same recursion, since $K_{s+1} = K_s + 1$ at an odd step. $\blacksquare$ (Lean's `carry n k` is $c_k$.)
- **Periodicity** (`periodic`, `parity_periodic`). For $h \ge 0$: $T^J(n + 2^J h) = T^J(n) + 3^{K_J(n)}h$, and $n + 2^J h$ has the same first $J$ parities as $n$.
- **Terras** (`parityVec_bijective`). $n \mapsto (\varepsilon_0(n), \dots, \varepsilon_{J-1}(n))$ is a bijection from $\{0, \dots, 2^J - 1\}$ onto $\{0,1\}^J$. With periodicity, the parity word of length $J$ of any $N$ is a bijective function of $N \bmod 2^J$.
- **Exactness** (`iterate_lt_pow`). If $0 \le n < 2^J$ then $0 \le T^J(n) < 3^{K_J(n)}$.

### 1.2 Words, the offset, and the measures of Section 36

A *word* is $b = (b_1, \dots, b_k)$ with integers $b_i \ge 1$; $|b| = k$, $A_i(b) = b_1 + \dots + b_i$, $A(b) = A_k(b)$ (the *total*). Its offset is
$$\sigma_b = \sum_{i=1}^{k} 3^{i-1}\,2^{-A_i(b)} \in \mathbb{Z}_3 ,$$
and $\sigma_\emptyset = 0$. A *random word of length $k$* has independent letters with $P(b_i = g) = 2^{-g}$, $g \ge 1$; so $P(b) = 2^{-A(b)}$. Write $P^{(k)}$, $E^{(k)}$ for its law and mean, and for $M \ge 0$
$$\mu_{k,M}(x, t) = P^{(k)}\big(\sigma_b \equiv x \bmod 3^M,\ A(b) = t\big), \qquad x \in \mathbb{Z}/3^M,\ t \in \mathbb{Z}_{\ge 0}.$$
In the notation of Section 36 of the ledger:
- $V_m(r, a) = 3^m \mu_{m,m}(r, a)$;
- $\nu_s(a) = P^{(s)}(A(b) = a) = \binom{a-1}{s-1}2^{-a}$ for $s \ge 1$, and $\nu_0 = \delta_0$;
- $(H * \nu)(z, a) = \sum_{a'} H(z, a')\nu(a - a')$, convolution in the total;
- $\|H\| = \sum_a \langle |H(\cdot, a)| \rangle$, with $\langle \cdot \rangle$ the mean over residues;
- $\pi$ is reduction to a smaller modulus, and $H \circ \pi$ is the lift.

Two facts about $\nu$ are used. (N1) $\sum_{s \ge 0}\nu_s(v) \le 1$ for every $v \ge 0$: the events "the $s$-th partial sum of the letters equals $v$" are disjoint in $s$, because the partial sums increase strictly. (Exactly: the sum is 1 at $v = 0$ and $\tfrac12$ for $v \ge 1$.) (N2) $\nu_s * \nu_{s'} = \nu_{s+s'}$.

**Fibre average.** For $m \le M$ and a function $\phi$ on $\mathbb{Z}/3^M$,
$$(\Pi^M_m \phi)(y) = 3^{-(M - m)}\sum_{y' \equiv y \ (3^m)} \phi(y') .$$
On functions of $(y, t)$ it acts in $y$ for each $t$ separately ("slice by slice in the total"). It is linear, idempotent and symmetric: $\sum_y (\Pi\phi)\psi = \sum_y \phi\,(\Pi\psi)$. The *oscillation* is $\mathrm{Osc}_{m,M}(\phi) = \sum_{y \in \mathbb{Z}/3^M}|\phi(y) - (\Pi^M_m\phi)(y)|$.

**Section 36's norm is the summed oscillation.** The residue $\sigma_b \bmod 3^m$ depends only on $b_1, \dots, b_m$, and the other letters add an independent total, so the mean of $V_n(\cdot, a)$ over the residues above $r \bmod 3^m$ is $(V_m * \nu_{n-m})(r, a)$ (the ledger's (J5)). Hence
$$\big\|V_n - (V_m * \nu_{n-m}) \circ \pi\big\| = \sum_a 3^{-n}\sum_r 3^n\big|\mu_{n,n}(r, a) - (\Pi^n_m \mu_{n,n})(r, a)\big| = \sum_a \mathrm{Osc}_{m,n}\big(\mu_{n,n}(\cdot, a)\big).$$

### 1.3 The 3-adic number $X$ and Tao's $F_k$

Fix $J$ and $0 \le n < 2^J$; let $k = K_J(n)$, $c = c_J(n)$, so $2^J T^J(n) = 3^k n + c$. Put
$$X = X_J(n) = c\,2^{-J} \in \mathbb{Z}_3 .$$
Let $t_0 < t_1 < \dots < t_{k-1}$ be the times of the odd steps, $z = t_0$ the number of leading even steps (with $z = J$ if $k = 0$). Then $K_{t_i} = i$ and $c = \sum_{i<k} 3^{k-1-i}2^{t_i}$.

**Tao's $F_k$.** For gaps $a_1, \dots, a_k \ge 1$ put $a_{[m,k]} = a_m + \dots + a_k$ and
$$F_k(a_1, \dots, a_k) = \sum_{m=1}^{k} 3^{k-m}\,2^{-a_{[m,k]}} \in \mathbb{Z}_3 ,$$
as an element of $\mathbb{Z}_3$, not reduced modulo $3^k$. Substituting $m = k + 1 - i$ shows $F_k(a_1, \dots, a_k) = \sigma_b$ for the reversed word $b = (a_k, a_{k-1}, \dots, a_1)$. Tao's $\mathrm{Syrac}(\mathbb{Z}/3^k)$ is the law of $F_k \bmod 3^k$ for i.i.d. geometric gaps, which is the law of $\sigma_b \bmod 3^k$ for a random word.

**Lemma 1.1 (the gap word of $n$; proved).** Let $k \ge 1$. Define the word $b = b(n)$ by $b_1 = J - t_{k-1}$ and $b_j = t_{k-j+1} - t_{k-j}$ for $2 \le j \le k$. Then $A_j(b) = J - t_{k-j}$, $A(b) = J - z$, and
$$X_J(n) = \sigma_{b(n)} \quad\text{in } \mathbb{Z}_3 .$$
In Tao's form, $X = F_k(a_1, \dots, a_k)$ with $a_i = t_i - t_{i-1}$ ($1 \le i \le k-1$) and $a_k = J - t_{k-1}$: the gaps in time order, $a_1$ the first. For $k = 0$, $X = 0 = \sigma_\emptyset$.

*Proof.* $A_j(b) = (J - t_{k-1}) + \sum_{i=2}^{j}(t_{k-i+1} - t_{k-i}) = J - t_{k-j}$ by telescoping. Then $X = \sum_{i<k}3^{k-1-i}2^{-(J - t_i)}$, and with $j = k - i$ this is $\sum_{j=1}^{k}3^{j-1}2^{-A_j(b)} = \sigma_b$. $\blacksquare$

**Consequence (exactness).** $T^J(n)$ is the least non-negative residue of $X$ modulo $3^k$: from the affine formula $T^J(n) \equiv c\,2^{-J} = X \pmod{3^k}$, and $0 \le T^J(n) < 3^k$ by `iterate_lt_pow`.

### 1.4 The dictionary between $n < 2^J$ and geometric gaps

A *weight* is a function $w : \mathbb{Z}_{\ge 0} \to [0, \infty)$ with $\sum_{k \ge 0}\sum_t w(t)\nu_k(t) = 1$. The *$w$-ensemble* is the probability on pairs $(k, b)$, $b$ a word of length $k$, given by
$$P_w(k, b) = w(A(b))\,2^{-A(b)} .$$
So for any bounded $\Phi$, $E_w\Phi(k, b) = \sum_k E^{(k)}[w(A(b))\,\Phi(k, b)]$, and the law of $(k,\ \sigma_b \bmod 3^M,\ A(b))$ under $P_w$ is $w(t)\mu_{k,M}(x, t)$.

**Lemma 1.2 (the dictionary; proved; checked exactly, Section 8).** Let $J \ge 1$.
- (a) If $n$ is uniform on $\{0, \dots, 2^J - 1\}$, then $(K_J(n), b(n))$ has the law of the $w_J$-ensemble, with
  $$w_J(t) = 2^{-(J - t)}\,\mathbf{1}[t \le J] .$$
  This includes $k = 0$ (the word $n = 0$, total 0, weight $2^{-J}$) and the leading even steps (the factor $2^{-z}$, $z = J - t$).
- (b) If $n$ is uniform on $R_e = \{0 \le n < 2^J : n \equiv e \bmod 2\}$, $e \in \{0, 1\}$, the law is the $w^{(e)}_J$-ensemble with $w^{(1)}_J(t) = 2\cdot\mathbf{1}[t = J]$ and $w^{(0)}_J(t) = 2^{-(J-1-t)}\mathbf{1}[t \le J - 1]$.
- (c) In all cases $\sup w \le 2$ and $\sum_t w(t) \le 2$; for $w_J$, $\sup w_J \le 1$.

So for every bounded $\Phi$ and $n$ uniform below $2^J$:
$$E\,\Phi\big(K_J(n),\ X_J(n) \bmod 3^M\big) = \sum_{k=0}^{J}\sum_t w_J(t)\sum_x \mu_{k,M}(x, t)\,\Phi(k, x) .$$

*Proof.* (a) By Terras, the parity word $\varepsilon$ of $n$ is uniform on $\{0,1\}^J$; each word has probability $2^{-J}$. A word with $k \ge 1$ ones is the same thing as a pair $(z, b)$ with $z \ge 0$, $b$ a word of length $k$, $z + A(b) = J$: from $\varepsilon$ read $z = t_0$ and $b$ as in Lemma 1.1; conversely $t_{k-j} = J - A_j(b)$ for $j = 1, \dots, k$ recovers the odd times, all in $[z, J - 1]$, and $t_0 = J - A(b) = z \ge 0$. So $P(K = k, b(n) = b) = 2^{-J} = 2^{-(J - A(b))}\cdot 2^{-A(b)}$ when $A(b) \le J$, and 0 otherwise. That is $w_J(A(b))P^{(k)}(b)$. For $k = 0$ the only word is $0^J$, with probability $2^{-J} = w_J(0)$, $X = 0$, and the empty word has $P^{(0)}(\emptyset) = 1$, total 0. The normalisation holds: $\sum_k\sum_t w_J(t)\nu_k(t) = 2^{-J}\big(1 + \sum_{t=1}^{J}\sum_{k \ge 1}\binom{t-1}{k-1}\big) = 2^{-J}(1 + 2^J - 1) = 1$. (b) Conditioning on $\varepsilon_0 = e$ doubles the probability of each word with first letter $e$. First letter 1 means $z = 0$, i.e. $A(b) = J$; first letter 0 means $z \ge 1$, i.e. $A(b) \le J - 1$ (or $k = 0$). (c) is read off. The displayed formula is (a) with $X = \sigma_{b(n)}$ (Lemma 1.1). $\blacksquare$

**Why this matters.** Every statement about $n$ uniform below $2^J$ that depends on $n$ only through $(K_J(n), X_J(n) \bmod 3^M)$ is a statement about the $w_J$-tilted law $\sum_t w_J(t)\mu_{k,M}(\cdot, t)$ at each level $k$. The weight depends on the total only. Since Proposition 36.3 controls each total slice separately, in $\ell^1$ summed over totals, any weight with $\sup w \le 2$ costs at most a factor 2.

## 2. The input

**The Lean statement** ([`lean/TwistedDecay/JointMixing.lean`](lean/TwistedDecay/JointMixing.lean), line 103; namespace `Erdos1135.ND.PositiveDensity`):

```lean
theorem joint_fineScaleMixing_six (n m : ℕ) (hm : 1 ≤ m) (hmn : m ≤ n) (s : Finset ℕ) :
    ∑ a ∈ s, taoZModPowOscillation m n (jointSlice n a) ≤
      jointMixingCoefficient / (m : ℝ) ^ 6
```

with, from the same folder and from the downloaded development (read in a local build copy, not in this repository):

```lean
noncomputable def jointLaw (n : ℕ) : PMF (ZMod (3 ^ n) × ℕ) :=
  (geom2PNatListPMF n).map (fun as => (taoSection7OffsetZMod n as, taoTupleWeight as))
noncomputable def jointSlice (n a : ℕ) (y : ZMod (3 ^ n)) : ℝ := (jointLaw n (y, a)).toReal
noncomputable def jointMixingCoefficient : ℝ := 2 * jointSliceConstant + 4 + 2 ^ 481
-- jointSliceConstant = explicitRenewalPrimitiveCoefficient * 20 ^ 6409
noncomputable def taoSection7OffsetZMod (n : ℕ) (as : List ℕ+) : ZMod (3 ^ n) :=
  ∑ i ∈ Finset.range n, (3 : ZMod (3 ^ n)) ^ i * (((2 : ZMod (3 ^ n)) ^ prefixWeight as (i + 1))⁻¹)
-- prefixWeight as k = taoTupleWeight (as.take k);  taoTupleWeight as = sum of the letters
-- geom2PNatListPMF n : n independent letters, P(letter = j) = 2^(-j), j ≥ 1
noncomputable def taoZModPowOscillation (m n : ℕ) (c : ZMod (3 ^ n) → ℝ) : ℝ :=
  ∑ y : ZMod (3 ^ n), |c y - zmodPowFiberAverageScale m n * zmodPowFiberSum m n c y|
-- zmodPowFiberAverageScale m n = 3^m / 3^n;  zmodPowFiberSum m n c y = ∑ over y' ≡ y (mod 3^m) of c y'
```

The theorem `joint_fineScaleMixing_six_tsum` (line 139) is the same bound for the sum over all totals.

**Restated (reading of the definitions; not machine-checked).** `taoSection7OffsetZMod n` of a list $b$ is $\sigma_b \bmod 3^n$, `taoTupleWeight` is $A(b)$, so `jointSlice n a` is $\mu_{n,n}(\cdot, a)$, and `taoZModPowOscillation m n` is $\mathrm{Osc}_{m,n}$. With $C' := $ `jointMixingCoefficient`:

> **Input (Proposition 36.3 at $A = 6$).** For all $1 \le m \le n$,
> $$\sum_{t \ge 0}\mathrm{Osc}_{m,n}\big(\mu_{n,n}(\cdot, t)\big) = \big\|V_n - (V_m * \nu_{n-m})\circ\pi\big\| \le C'\,m^{-6} .$$

One constant serves every level $n \ge m$. The bound is on the oscillation of each total slice, summed over totals; no slice is divided by its mass.

**The form used.** For $f$ bounded on $\mathbb{Z}/3^n \times \mathbb{Z}_{\ge 0}$, let $\bar f = \Pi^n_m f$ be its fibre average over $\mathbb{Z}/3^n \to \mathbb{Z}/3^m$, taken slice by slice in the total. Then for $1 \le m \le n$:
$$\big|E^{(n)}f(\sigma_b, A(b)) - E^{(n)}\bar f(\sigma_b, A(b))\big| \le C'm^{-6}\,\|f\|_\infty .$$
*Proof.* By symmetry of $\Pi$, $E^{(n)}\bar f = \sum_{x,t}(\Pi f)\mu_{n,n} = \sum_{x,t} f\,(\Pi\mu_{n,n})$. So the difference is $\sum_{x,t} f(x,t)\big(\mu_{n,n} - \Pi\mu_{n,n}\big)(x, t)$, at most $\|f\|_\infty\sum_t\mathrm{Osc}_{m,n}(\mu_{n,n}(\cdot, t))$. $\blacksquare$ Conversely, the supremum of the left side over $\|f\|_\infty \le 1$ equals $\sum_t\mathrm{Osc}_{m,n}(\mu_{n,n}(\cdot,t))$ (take $f$ the sign of $\mu - \Pi\mu$).

## 3. The tenth look: Hypothesis J for small modulus (proved, given the input)

### 3.1 The digit identity

**Lemma 3.1 (digit identity; proved; machine-checked as `digit_identity`; scripted as check 9 of [`syracuse_dual_check.py`](syracuse_dual_check.py)).** Let $0 \le n < 2^J$, $k = K_J(n)$, $a \ge 0$, and write $X \equiv y + 3^k u \pmod{3^{k+a}}$ with $0 \le y < 3^k$ and $0 \le u < 3^a$ (so $u$ is the block of ternary digits of $X$ in positions $k, \dots, k + a - 1$). Then $y = T^J(n)$ and
$$n \equiv -2^J u \pmod{3^a} .$$

*Proof.* $y = T^J(n)$ is exactness (Section 1.3). From $2^J X = c$ in $\mathbb{Z}_3$ and $2^J y = 3^k n + c$: $2^J(y + 3^k u) \equiv c = 2^J y - 3^k n \pmod{3^{k+a}}$, so $3^k(n + 2^J u) \equiv 0 \pmod{3^{k+a}}$, and $n + 2^J u \equiv 0 \pmod{3^a}$. $\blacksquare$ The Lean form states: if $2^J X \equiv c \pmod{3^{k+a}}$ and $X = T^J(n) + 3^k u$ then $n + 2^J u \equiv 0 \pmod{3^a}$, for all $n, J, a$.

**The bijection.** Fix $J$, $k$, $a$. The map $x \mapsto (y, u)$, $y$ the least residue of $x$ mod $3^k$ and $u = \lfloor x/3^k\rfloor$ for $0 \le x < 3^{k+a}$, is a bijection $\mathbb{Z}/3^{k+a} \to [0, 3^k) \times \mathbb{Z}/3^a$; and $u \mapsto \alpha = -2^J u \bmod 3^a$ is a bijection of $\mathbb{Z}/3^a$. By Lemma 3.1, for every $n < 2^J$ with $K_J(n) = k$,
$$\big(n \bmod 3^a,\ T^J(n)\big) = \beta_{J,k,a}\big(X_J(n) \bmod 3^{k+a}\big)$$
for this fixed bijection $\beta_{J,k,a}$. So the event $\{K = k,\ n \equiv \alpha,\ T^J n = y\}$ is the event $\{K = k,\ X \equiv \beta^{-1}(\alpha, y) \bmod 3^{k+a}\}$. And for $m_0 \le k$, $\{K = k,\ T^J n \equiv y \bmod 3^{m_0}\} = \{K = k,\ X \equiv y \bmod 3^{m_0}\}$.

So **Hypothesis J is a statement about one 3-adic number**: the residue of $n$ modulo $3^a$ is a block of digits of $X$ just above the $k$ digits that make up $T^J(n)$.

### 3.2 The one-gap step and the deconvolution

**Lemma 3.2 (one-gap step; proved; scripted, check 9).** For a word $b$ of length $k$ with total $t$ and a letter $\gamma \ge 1$, the word $b\gamma$ of length $k+1$ has total $t + \gamma$ and
$$\sigma_{b\gamma} = \sigma_b + 3^k\,2^{-(t + \gamma)} .$$
In Tao's form, $F_{k+1}(a_0, a_1, \dots, a_k) = F_k(a_1, \dots, a_k) + 3^k 2^{-(a_0 + t)}$, $t = a_1 + \dots + a_k$.

*Proof.* The term $i = k + 1$ of $\sigma_{b\gamma}$ is $3^k 2^{-A_{k+1}}$ with $A_{k+1} = t + \gamma$; the others are those of $\sigma_b$. $\blacksquare$

Since the letters are i.i.d., a random word of length $k+1$ is a random word $b$ of length $k$ followed by an independent letter $\gamma$.

Fix $k \ge 1$, $a \ge 1$, $1 \le m_0 \le k$, and write $\mathcal{M} = \mathbb{Z}/3^{k+a}$. For $f$ bounded on $\mathcal{M} \times \mathbb{Z}_{\ge 0}$ let
$$E_k f = E^{(k)}f(\sigma_b \bmod 3^{k+a},\ A(b)), \qquad E_{k+1} g = E^{(k+1)}g(\sigma_{b'} \bmod 3^{k+a},\ A(b')) .$$
Both use the same modulus $3^{k+a} = 3^{(k+1) + (a-1)}$. Let $\Pi = \Pi^{k+a}_{m_0}$, slice by slice.

**Lemma 3.3 (deconvolution, in the reader's repaired form; proved; checked exactly, Section 8).** Define, for $f$ bounded on $\mathcal{M} \times \mathbb{Z}_{\ge 0}$,
$$(Rf)(y', t') = 2f\big(y' - 3^k 2^{-t'},\ t' - 1\big) - f\big(y' - 3^k 2^{-t'},\ t'\big) \qquad (t' \ge 1),$$
and $(Rf)(y', 0) = 0$. Then:
- (i) $E_k f = E_{k+1}(Rf)$;
- (ii) $R\,\Pi f = \Pi R f$;
- (iii) $\|Rf\|_\infty \le 3\|f\|_\infty$.

*Proof.* (i) Let $b$ have total $t$ and $\gamma$ be the new letter. By Lemma 3.2, $\sigma_{b\gamma} - 3^k 2^{-(t+\gamma)} = \sigma_b$, so
$$E_{k+1}(Rf) = E^{(k)}\sum_{\gamma \ge 1}2^{-\gamma}\Big[2f(\sigma_b, t + \gamma - 1) - f(\sigma_b, t + \gamma)\Big] = E^{(k)}\Big[\sum_{j \ge 0}2^{-j}f(\sigma_b, t + j) - \sum_{j \ge 1}2^{-j}f(\sigma_b, t + j)\Big] = E_k f .$$
The series converge absolutely because $f$ is bounded; the total $t' = t + \gamma \ge 1$, so the value of $Rf$ at $t' = 0$ is never used. (ii) The shift $s = 3^k 2^{-t'}$ is divisible by $3^k$, hence by $3^{m_0}$. Translation by $s$ therefore maps each fibre $\{y'' : y'' \equiv y \bmod 3^{m_0}\}$ onto itself, so $(\Pi f)(y' - s, \tau) = 3^{-(k+a-m_0)}\sum_{y'' \equiv y'}f(y'' - s, \tau)$, and both sides of (ii) equal $3^{-(k+a-m_0)}\sum_{y'' \equiv y'}\big[2f(y'' - s, t'-1) - f(y'' - s, t')\big]$. (iii) $|Rf| \le 2\|f\| + \|f\|$. $\blacksquare$

The one-step inverse has norm exactly 3 (take $f(\cdot, t) = (-1)^t$). The loss $3^a$ below is real for this method.

### 3.3 The induction

For $1 \le m_0 \le k$ and $a \ge 0$ let
$$D_k(a) = \sum_{t \ge 0}\mathrm{Osc}_{m_0, k+a}\big(\mu_{k, k+a}(\cdot, t)\big) = \sup_{\|f\|_\infty \le 1}\big|E_k f - E_k \Pi f\big|,$$
the $\ell^1$ distance of the law of $(\sigma_b \bmod 3^{k+a}, A(b))$ at level $k$ from its fibre average over $3^{m_0}$, slice by slice. The second expression equals the first by the duality of Section 2.

**Proposition 3.4 (proved, given the input).** For $1 \le m_0 \le k$ and $a \ge 0$: $D_k(a) \le 3D_{k+1}(a - 1)$ for $a \ge 1$, and hence
$$D_k(a) \le 3^a\,C'\,m_0^{-6} .$$

*Proof.* For $\|f\|_\infty \le 1$, by Lemma 3.3 (i) and (ii),
$$E_k(f - \Pi f) = E_{k+1}(Rf - R\Pi f) = E_{k+1}(Rf - \Pi Rf),$$
and $\|Rf\|_\infty \le 3$ by (iii). At level $k+1$ the modulus is $3^{(k+1)+(a-1)}$ and $m_0 \le k + 1$, so $|E_{k+1}(Rf - \Pi Rf)| \le 3D_{k+1}(a-1)$. Taking the supremum gives the first claim. Iterating $a$ times, $D_k(a) \le 3^a D_{k+a}(0)$. Finally $D_{k+a}(0) = \sum_t\mathrm{Osc}_{m_0, k+a}(\mu_{k+a,k+a}(\cdot, t)) \le C'm_0^{-6}$ by the input at level $n = k + a \ge m_0 \ge 1$. $\blacksquare$

The summary in the ledger first ran this induction on characters and passed to total variation by summing $3^a$ characters, which gave $9^a$ and was not valid as written (block characters are not characters of $\mathbb{Z}/3^{k+a}$). The form above, on arbitrary bounded $f(y, t)$, is the reader's repair; it gives $3^a$.

### 3.4 What is proved for $n$ uniform below $2^J$

**Theorem 3.5 (Hypothesis J for small modulus; proved, given the input).** For all $J \ge 1$, $a \ge 0$, $1 \le m_0 \le k \le J$, and $n$ uniform below $2^J$ with $K = K_J(n)$:
$$\sum_{\alpha \bmod 3^a}\ \sum_{0 \le y < 3^k}\Big|P\big(K = k,\ n \equiv \alpha,\ T^J n = y\big) - 3^{-(a + k - m_0)}P\big(K = k,\ T^J n \equiv y \bmod 3^{m_0}\big)\Big| \le 3^a C' m_0^{-6} .$$
In particular, with $m_0 = k$ (Lemma **L2** of the eleventh look):
$$\sum_{\alpha}\sum_{y}\Big|P\big(K = k,\ n \equiv \alpha,\ T^J n = y\big) - 3^{-a}P\big(K = k,\ T^J n = y\big)\Big| \le 3^a C' k^{-6} :$$
jointly with $K = k$, the residue $n \bmod 3^a$ is nearly uniform and nearly independent of the whole of $T^J(n)$.

*Proof.* By the bijection of Section 3.1 the left side equals
$$\sum_{x \in \mathbb{Z}/3^{k+a}}\Big|P\big(K = k,\ X \equiv x \bmod 3^{k+a}\big) - 3^{-(k+a-m_0)}P\big(K = k,\ X \equiv x \bmod 3^{m_0}\big)\Big| ,$$
because $3^{-(k+a-m_0)}P(K = k, X \equiv x \bmod 3^{m_0})$ is the fibre average of $x \mapsto P(K = k, X \equiv x \bmod 3^{k+a})$. *Why the bijection is legitimate:* it is a fixed bijection depending on $(J, k, a)$ only, applied on the event $K = k$, and the $\ell^1$ sum is invariant under it; the second term is unchanged because $T^J n \equiv X \pmod{3^{k}}$ and $m_0 \le k$. By the dictionary (Lemma 1.2 (a)) the law of $(K, X \bmod 3^{k+a})$ at $K = k$ is $\sum_t w_J(t)\mu_{k,k+a}(\cdot, t)$, and the fibre average acts slice by slice, so the sum is at most $\sum_t w_J(t)\,\mathrm{Osc}_{m_0,k+a}(\mu_{k,k+a}(\cdot, t)) \le D_k(a)$, using $w_J \le 1$. *Why the weight is legitimate:* it depends on the total $t$ only, and the oscillation is taken slice by slice in $t$, so the weight passes through as a factor at most 1. Proposition 3.4 finishes. $\blacksquare$

*Range.* Summed over the central $k$ this gives an error $O(3^a\sqrt{J\log J}\,C'J^{-6})$, useful for $a \le (5 - \delta)\log_3 J$. In Lemma L3 the sum is taken over all $k \ge J/3$ instead, and gives $O(9^a C' J^{-5})$ after reweighting. The fifth look's $J(m')$, with $a$ a power of $J$, is **not** proved: there $3^a m_0^{-6}$ is useless. The chain below does not need it.

## 4. Lemmas L1 to L6 (proved, given the input)

Throughout, for $j \ge 1$ and a weight $w$, $\lambda_w$ denotes the law of $(K, Y)$, where $(K, b)$ follows the $w$-ensemble and $Y$ is the least residue of $\sigma_b$ mod $3^K$. By Lemma 1.2 and exactness, for $n$ uniform below $2^j$ the law of $(K_j(n), T^j(n))$ is $\lambda := \lambda_{w_j}$. For $m \ge 1$, $\Pi_m\lambda$ is the fibre average at each level:
$$(\Pi_m\lambda)(k, y) = 3^{-(k-m)}\lambda\big(K = k,\ Y \equiv y \bmod 3^m\big) \quad (k \ge m), \qquad (\Pi_m\lambda)(k, y) = \lambda(k, y) \quad (k < m).$$
$\Pi_m\lambda$ has the same law of $K$ as $\lambda$, and given $K = k \ge m$ and $Y \bmod 3^m$ it is uniform on the $3^{k-m}$ lifts in $[0, 3^k)$. Total variation is $d_{TV}(P, Q) = \tfrac12\|P - Q\|_1$.

**Hoeffding.** For $n$ uniform below $2^j$, $K_j(n)$ is binomial $(j, \tfrac12)$, so $P(|K - j/2| > x) \le 2e^{-2x^2/j}$. In particular $P(|K - j/2| > j^{3/4}) \le 2e^{-2\sqrt j}$ and $P(K < j/3) \le e^{-j/18}$. Under the weights $w^{(e)}_j$, $K - e$ is binomial $(j-1, \tfrac12)$, and $P(|K - j/2| > j^{3/4}) \le 2e^{-\sqrt j}$ for $j \ge 16$.

### L1 (sum over the level first; two bases)

**Lemma L1 (proved, given the input; the identity checked exactly, Section 8).**
- (a) *Exact identity for the low digits.* For every weight $w$, $0 \le M \le k$ and $x \in \mathbb{Z}/3^M$:
  $$\lambda_w\big(K = k,\ Y \equiv x \bmod 3^M\big) = \sum_t w(t)\sum_u \mu_{M,M}(x, u)\,\nu_{k-M}(t - u) .$$
- (b) Let $w$ be a weight with $\sup w \le W_\infty$ and $\sum_t w(t) \le W_1$. Let $j$ be large enough that $j/2 - j^{3/4} \ge \lceil\sqrt j\,\rceil =: M$, and let $1 \le m \le M$. Then
  $$E_w(j, m) := \sum_k\sum_{y < 3^k}\big|\lambda_w(k, y) - (\Pi_m\lambda_w)(k, y)\big| \le W_1 C' m^{-6} + 3W_\infty C' j^{-9/4} + 2\,\lambda_w\big(|K - j/2| > j^{3/4}\big).$$
  For $w = w_j$ ($W_\infty = 1$, $W_1 = 2$): $E(j, m) \le 2C'm^{-6} + 3C'j^{-9/4} + 4e^{-2\sqrt j}$. For $w = w^{(e)}_j$ ($W_\infty = W_1 = 2$): $E \le 2C'm^{-6} + 6C'j^{-9/4} + 4e^{-\sqrt j}$.

*Proof.* (a) $\sigma_b \bmod 3^M = \sum_{i \le M}3^{i-1}2^{-A_i(b)} \bmod 3^M$ depends only on $b_1, \dots, b_M$, whose total is $u = A_M(b)$; the remaining $k - M$ letters are independent of them and add a total with law $\nu_{k-M}$. So $\mu_{k,M}(x, t) = \sum_u\mu_{M,M}(x, u)\nu_{k-M}(t - u)$, and $\lambda_w(K = k, Y \equiv x \bmod 3^M) = \sum_t w(t)\mu_{k,M}(x, t)$, since $Y \equiv \sigma_b \pmod{3^k}$ and $M \le k$.

(b) Call $k$ *central* if $|k - j/2| \le j^{3/4}$. Non-central levels contribute at most $\sum_{k \text{ non-central}}\big(\|\lambda_w(k, \cdot)\|_1 + \|\Pi_m\lambda_w(k,\cdot)\|_1\big) = 2\lambda_w(K \text{ non-central})$. A central $k$ satisfies $k \ge M \ge m$. Since $\Pi_m = \Pi_m\Pi_M$ at level $k$,
$$\|\lambda_w(k) - \Pi_m\lambda_w(k)\|_1 \le \|\lambda_w(k) - \Pi_M\lambda_w(k)\|_1 + \|\Pi_M\lambda_w(k) - \Pi_m\Pi_M\lambda_w(k)\|_1 .$$
*First base ($M = \lceil\sqrt j\,\rceil$, per level).* $\lambda_w(k, \cdot) = \sum_t w(t)\mu_{k,k}(\cdot, t)$, and $\Pi_M$ acts slice by slice, so the first term is at most $\sum_t w(t)\mathrm{Osc}_{M,k}(\mu_{k,k}(\cdot,t)) \le W_\infty C'M^{-6} \le W_\infty C'j^{-3}$ by the input at level $k \ge M$. There are at most $2j^{3/4} + 1 \le 3j^{3/4}$ central levels: total at most $3W_\infty C'j^{-9/4}$.
*Second base ($m$, summed over all levels at once).* $\Pi_M\lambda_w(k)$ is the uniform lift of $\lambda_{w,M}(k, x) := \lambda_w(K = k, Y \equiv x \bmod 3^M)$, and a uniform lift preserves $\ell^1$ norms, so the second term is $\|\lambda_{w,M}(k) - \Pi^M_m\lambda_{w,M}(k)\|_1$. By (a), with $D(u) = \mathrm{Osc}_{m,M}(\mu_{M,M}(\cdot, u))$,
$$\|\lambda_{w,M}(k) - \Pi^M_m\lambda_{w,M}(k)\|_1 \le \sum_t w(t)\sum_u D(u)\,\nu_{k-M}(t - u) .$$
Summing over all $k \ge M$ and using (N1), $\sum_{k \ge M}\nu_{k-M}(t-u) \le 1$:
$$\sum_{k \ge M}(\cdots) \le \sum_u D(u)\sum_t w(t) \le W_1\sum_u D(u) \le W_1 C' m^{-6},$$
by the input at level $M \ge m$. Adding the three parts gives (b). The two special cases use the Hoeffding bounds above. $\blacksquare$

*Why two bases.* Applying the input level by level at base $m$ would cost the number of central levels, a factor of order $j^{3/4}$. The low $m$ digits depend only on the last $m$ gaps (in time), so the sum over levels can be taken first, exactly, at no cost: Section 36's remark that conditioning on the total costs nothing. The high base $M = \lceil\sqrt j\,\rceil$ absorbs the factor $j^{3/4}$ because $M^{-6} = j^{-3}$.

### L2

**Lemma L2.** Theorem 3.5 with $m_0 = k$.

### L3 (reweighting)

**Lemma L3 (proved, given the input).** Let $j \ge 15$, $a \ge 1$ with $3^a 2^{-j} \le \tfrac12$. Let $\phi : \mathbb{Z}/3^a \to [0, F]$ have mean 1 **with respect to $n$ uniform below $2^j$**: $E\,\phi(n \bmod 3^a) = 1$. Let $\lambda^\phi$ be the law of $(K_j(n), T^j(n))$ when $n < 2^j$ has probability $2^{-j}\phi(n \bmod 3^a)$. Then
$$\|\lambda^\phi - \lambda\|_1 \le F\Big(97.2\cdot 3^a C' j^{-5} + 2e^{-j/18} + 3^a 2^{-j}\Big).$$
For the indicator of one class, $\phi = \mathbf{1}[n \equiv \alpha_0]/p_{\alpha_0}$ with $p_\alpha = P(n \equiv \alpha \bmod 3^a)$, one has $F = 1/p_{\alpha_0} \le 3^a/(1 - 3^a 2^{-j}) \le 3^a(1 + 2\cdot 3^a 2^{-j})$, and
$$d_{TV}(\lambda^\phi, \lambda) \le 50\cdot 9^a C' j^{-5} + 2\cdot 3^a e^{-j/18} + 9^a 2^{-j}$$
as soon as $97.2\cdot 3^a 2^{-j} \le 1.4$ (the reader of this text corrected the threshold from 1.6, under which the constant would be 50.2; Lemma L4 uses L3 under this condition, which Lemma L6 supplies). (The function $\phi$ may exceed $3^a$, by the factor $1/(1 - 3^a 2^{-j})$: this is the reader's correction (3).)

*Proof.* Write $P_k(\alpha, y) = P(K = k, n \equiv \alpha, T^j n = y)$ and $P_k(y) = \sum_\alpha P_k(\alpha, y)$. Then
$$\lambda^\phi(k, y) - \lambda(k, y) = \sum_\alpha\phi(\alpha)\big(P_k(\alpha, y) - 3^{-a}P_k(y)\big) + P_k(y)\Big(3^{-a}\sum_\alpha\phi(\alpha) - 1\Big).$$
*Second term.* Each class has $\lfloor 2^j/3^a\rfloor$ or $\lceil 2^j/3^a\rceil$ elements, so $|p_\alpha - 3^{-a}| \le 2^{-j}$. Since $\sum_\alpha\phi(\alpha)p_\alpha = 1$, $|3^{-a}\sum\phi - 1| = |\sum_\alpha\phi(\alpha)(3^{-a} - p_\alpha)| \le F 3^a 2^{-j}$; summed against $P_k(y)$ this gives $F3^a2^{-j}$.
*First term.* Its $\ell^1$ norm is at most $F\sum_k\sum_\alpha\sum_y|P_k(\alpha, y) - 3^{-a}P_k(y)|$. For $k \ge k_* := \lceil j/3\rceil$ use L2: at most $3^a C' k^{-6}$. For $k < k_*$ use the trivial bound $\sum_{\alpha,y}P_k(\alpha, y) + \sum_{\alpha,y}3^{-a}P_k(y) = 2P(K = k)$, in total $2P(K < j/3) \le 2e^{-j/18}$. Finally, for $k_* \ge 5$, $\sum_{k \ge k_*}k^{-6} \le k_*^{-6} + k_*^{-5}/5 \le \tfrac25k_*^{-5} \le \tfrac25(3/j)^5 = 97.2\,j^{-5}$.
For the class indicator, $F = 1/p_{\alpha_0} \le 1/(3^{-a} - 2^{-j})$. Halve the $\ell^1$ bound: $\tfrac12 F\cdot 97.2\cdot 3^aC'j^{-5} \le 48.6(1 + 2\cdot 3^a 2^{-j})9^aC'j^{-5} \le 50\cdot 9^a C'j^{-5}$, and $\tfrac12F(2e^{-j/18} + 3^a2^{-j}) \le 3^a(2e^{-j/18} + 3^a 2^{-j})$ using $F \le 2\cdot 3^a$. $\blacksquare$

*The $\sqrt J$ loss does not return:* the per-level errors $k^{-6}$ are summable, and the sum starts at $k \ge j/3$. The factor $9^a$ is the price of conditioning on one class out of $3^a$.

### The class $\mathcal{Q}$ and L5

**Definition (the class $\mathcal{Q}(m, k_-)$).** Let $1 \le m \le k_-$. For $\theta = (k, y_0, H)$ with $k \ge k_-$, $0 \le y_0 < 3^m$ and $H \ge 0$, let $Q_\theta$ be the law of
$$N = y_0 + 3^m q + 3^k H, \qquad q \text{ uniform on } \{0, 1, \dots, 3^{k-m} - 1\}.$$
That is, $N = Y + 3^k H$ with $H$ fixed and $Y$ uniform on the fibre $\{0 \le y < 3^k : y \equiv y_0 \bmod 3^m\}$. Equivalently, $Q_\theta$ is uniform on $S_\theta = \{N \in [3^kH, 3^k(H+1)) : N \equiv y_0 \bmod 3^m\}$, a set of $3^{k-m}$ integers (because $3^k H \equiv 0 \bmod 3^m$). $\mathcal{Q}(m, k_-)$ is the set of countable mixtures $\sum_\theta\pi(\theta)Q_\theta$, i.e. laws of $N = Y + 3^k H$ where, given $(k, Y \bmod 3^m, H)$, $Y$ is uniform on its fibre. It is a set of probability laws on $\mathbb{Z}_{\ge 0}$, closed under mixtures.

**Lemma L5 (proved).** If $Q \in \mathcal{Q}(m, k_-)$ and $j \ge 1$, the law of $N \bmod 2^j$ under $Q$ is within total variation $2^j\,3^{m - k_-}/4$ of uniform on $\mathbb{Z}/2^j$. Hence the parity word of $N$ of length $j$ is within the same distance of uniform on $\{0,1\}^j$.

*Proof.* Fix $\theta$. Let $L = 3^{k-m} = u2^j + v$, $0 \le v < 2^j$. As $q$ runs over $2^j$ consecutive integers, $3^m q$ runs over all residues mod $2^j$ once ($3^m$ is a unit mod $2^j$). So each residue of $N$ mod $2^j$ is hit $u$ or $u + 1$ times, exactly $v$ of them $u + 1$ times. The distance from uniform is $\tfrac12\sum_x|(u + \delta_x)/L - 2^{-j}| = v(1 - v2^{-j})/L \le 2^j/(4L) \le 2^j 3^{m - k_-}/4$. Total variation is convex under mixtures. The parity word is a bijective function of $N \bmod 2^j$ (Terras, Section 1.1). $\blacksquare$

This is the ledger's L5 ("$N_g \bmod 2^{J_g}$ within $2^{-s}$ of uniform") once $2^{J_g} \le 2^{-s}3^{k_- - m}$, which the choice of block lengths in L6 guarantees.

### L4 (the generation step)

**Lemma L4 (proved, given the input).** Let $1 \le m \le k_-$, $j \ge 15$ with $3^m 2^{-j} \le \tfrac12$ and $2^j \le 2^{-s}3^{k_- - m}$ for some $s \ge 0$, and let $k'_- = \lceil j/2 - j^{3/4}\rceil$, assumed $\ge \lceil\sqrt j\,\rceil \ge m$. Let $\Psi(N) = T^j(N)$. For every $Q \in \mathcal{Q}(m, k_-)$ there is $Q' \in \mathcal{Q}(m, k'_-)$ with
$$d_{TV}(\Psi_\# Q, Q') \le \mathrm{err} := \underbrace{2^{1-s}3^{-m} + 2\cdot 3^{m - k_-}}_{\text{partial blocks}} + \underbrace{50\cdot 9^m C'j^{-5} + 2\cdot 3^m e^{-j/18} + 9^m 2^{-j}}_{\text{L3}} + \underbrace{C'm^{-6} + \tfrac32C'j^{-9/4} + 2e^{-2\sqrt j}}_{\text{L1}} + \underbrace{e^{-2\sqrt j}}_{K \ge k'_-} .$$
$Q'$ is a fixed mixture determined by $Q$; the bound does not depend on the high parts $H$.

*Proof.* Let $\lambda^* = \Pi_m\lambda(\cdot \mid K \ge k'_-)$, with $\lambda = \lambda_{w_j}$ the law of $(K_j(n), T^j(n))$ for $n$ uniform below $2^j$. For any $h' \ge 0$, the law of $Y' + 3^{K'}h'$ with $(K', Y') \sim \lambda^*$ is in $\mathcal{Q}(m, k'_-)$: it is the mixture over $(k', y_0')$, with weights $\lambda^*(K' = k', Y' \equiv y_0' \bmod 3^m)$, of $Q_{(k', y_0', h')}$, since under $\lambda^*$ the residue $Y'$ given $(K', Y' \bmod 3^m)$ is uniform on its fibre and $K' \ge k'_- \ge m$. Call this law $\Lambda_{h'}$.

Fix $\theta = (k, y_0, H)$, so $N$ is uniform on $S_\theta \subset [3^kH, 3^k(H+1))$. Split $N = n' + 2^j h'$ with $0 \le n' < 2^j$.
- *Interior blocks.* Call $h'$ interior if $[h'2^j, (h'+1)2^j) \subset [3^kH, 3^k(H+1))$. For interior $h'$, $S_\theta \cap [h'2^j, (h'+1)2^j) = \{h'2^j + n' : n' \equiv \alpha \bmod 3^m\}$ with $\alpha \equiv y_0 - h'2^j \pmod{3^m}$. So, given $(\theta, h')$, $n'$ is uniform on the class $C_\alpha = \{0 \le n' < 2^j : n' \equiv \alpha \bmod 3^m\}$, and by periodicity
  $$\Psi(N) = T^j(n') + 3^{K_j(n')}h' .$$
  Let $\lambda_\alpha$ be the law of $(K_j(n'), T^j(n'))$ for $n'$ uniform on $C_\alpha$. Then $\Psi(N)$ given $(\theta, h')$ is the image of $\lambda_\alpha$ under $(k', y') \mapsto y' + 3^{k'}h'$, and $\Lambda_{h'}$ is the image of $\lambda^*$ under the same map, so
  $$d_{TV}\big(\mathrm{law}(\Psi(N) \mid \theta, h'),\ \Lambda_{h'}\big) \le d_{TV}(\lambda_\alpha, \lambda^*) \le d_{TV}(\lambda_\alpha, \lambda) + d_{TV}(\lambda, \Pi_m\lambda) + d_{TV}(\Pi_m\lambda, \lambda^*) .$$
  The first is L3 with $a = m$ and $\phi$ the indicator of $C_\alpha$ divided by its probability. The second is $\tfrac12E(j, m)$, bounded by L1 for $w_j$. The third is $P(K < k'_-) \le e^{-2\sqrt j}$, because $\Pi_m\lambda$ has the law of $K$ of $\lambda$ and $\lambda^*$ is $\Pi_m\lambda$ conditioned on $K \ge k'_-$.
- *Partial blocks.* At most two blocks $[h'2^j, (h'+1)2^j)$ meet $[3^kH, 3^k(H+1))$ without lying inside it (the ones containing its two ends), since the interval is longer than a block ($2^j < 3^{k - m} \le 3^k$). Each contains at most $\lceil 2^j/3^m\rceil \le 2^j3^{-m} + 1$ points of $S_\theta$, out of $3^{k-m}$. So the partial blocks carry mass at most $2(2^j 3^{-m} + 1)3^{m-k} = 2\cdot 2^j3^{-k} + 2\cdot 3^{m-k} \le 2^{1-s}3^{-m} + 2\cdot 3^{m - k_-}$.

Define $Q'_\theta = \sum_{h' \text{ interior}}P(h' \mid \theta)\Lambda_{h'} + P(\text{partial} \mid \theta)\Lambda_0$ and $Q' = \sum_\theta\pi(\theta)Q'_\theta \in \mathcal{Q}(m, k'_-)$. Then $d_{TV}(\Psi_\#Q_\theta, Q'_\theta) \le P(\text{partial} \mid \theta) + \max_\alpha d_{TV}(\lambda_\alpha, \lambda^*)$, and convexity over $\theta$ gives the claim. $\blacksquare$

*The reader's point, checked here:* conditional on $(k, y_0, H, h')$ with $h'$ interior, $n'$ is uniform on one class mod $3^m$, so L3 applies to each condition separately; nothing requires $K'$ to be exactly binomial under the condition.

### L6 (parameters, block lengths, and the sum of the errors)

Fix $\delta \in (0, 1)$. Let $J_0$ be the first block length ($J_0 = J$, or $J + 1$ in Section 6). Put
$$s = \lceil 6\log_2\ln J_0\rceil, \qquad m = \lfloor 2\delta\log_3 J_0\rfloor ,$$
and for $g \ge 0$
$$k^-_{g+1} = \big\lceil J_g/2 - J_g^{3/4}\big\rceil, \qquad J_{g+1} = \big\lfloor (k^-_{g+1} - m)\log_2 3\big\rfloor - s .$$
Let $G$ be the least $g \ge 1$ with $J_g < J_0^\delta$. The blocks used are $g = 0, \dots, G-1$, all of length $\ge J_0^\delta$; the classes are $\mathcal{Q}_g = \mathcal{Q}(m, k^-_g)$ for $1 \le g \le G - 1$. Write $r = \tfrac12\log_2 3 = 0.79248\ldots$ and $d = 1 - r = 0.20752\ldots$.

*Departure from the ledger's summary.* The summary takes $m_g = \lfloor 2\log_3 J_g\rfloor$ and $J_{g+1}$ defined through $m_{g+1}$, which refers to $J_{g+1}$ in its own definition. A constant base $m = \lfloor 2\delta\log_3 J_0\rfloor$ removes the circularity. It still gives $9^m \le J_0^{4\delta} \le J_g^4$ for every block used, which is all L3 needs, and $m \ge \delta\log_3 J_0$, which is all the sum of errors needs.

**Lemma L6 (proved).** There is $J_*(\delta, C')$ such that for $J_0 \ge J_*$:
- (a) $2^{J_g} \le 2^{-s}3^{k^-_g - m}$ for $1 \le g \le G-1$, so L4 and L5 apply at every step; and $3^m 2^{-J_g} \le \tfrac12$, $k^-_{g+1} \ge \lceil\sqrt{J_g}\,\rceil \ge m$, $J_g \ge 15$.
- (b) $rJ_g - 2J_g^{3/4} \le J_{g+1} \le rJ_g$ for $g \le G - 1$; hence $J_g \le r^gJ_0$ and $G \le 1 + (1-\delta)\ln J_0/\ln(1/r) \le 5\ln J_0$.
- (c) Every step error satisfies $\mathrm{err}_g \le 2C'm^{-6} + 2^{-s}$, where $\mathrm{err}_g$ is the bound of L4 at the step from $g$ to $g+1$ ($1 \le g \le G-2$), and $\mathrm{err}_0 := \tfrac12E_{w}(J_0, m) + \lambda_w(K < k^-_1)$ for the first step.
- (d) $\sum_{g=0}^{G-2}\mathrm{err}_g + G\cdot 2^{-s}/4 \le 24\,\delta^{-6}C'(\ln J_0)^{-5}$.

*Proof.* (a) $J_g \le (k^-_g - m)\log_2 3 - s$ gives the first inequality. The others hold because $m, s = O(\log J_0)$ while $J_g \ge J_0^\delta$. (b) $J_{g+1} \le (J_g/2 - J_g^{3/4} + 1 - m)\log_2 3 - s \le rJ_g$. And $J_{g+1} \ge rJ_g - \log_2 3\,(J_g^{3/4} + m) - s - 1 \ge rJ_g - 2J_g^{3/4}$ as soon as $0.415\,J_g^{3/4} \ge 1.585\,m + s + 1$, true for $J_g \ge J_0^\delta$ and $J_0$ large. Then $J_0^\delta \le J_{G-1} \le r^{G-1}J_0$ bounds $G$; $1/\ln(1/r) = 4.30$. (c) In L4 at step $g \ge 1$ ($j = J_g$, $k_- = k^-_g$): the partial-block term is at most $2^{1-s}/3 + 2\cdot 3^{m - k^-_g} \le 2^{-s}$; the L3 term is at most $50C'J_g^{-1} + 2\cdot 3^m e^{-J_g/18} + 9^m2^{-J_g}$ since $9^m \le J_g^4$; the rest is $C'm^{-6} + \tfrac32C'J_g^{-9/4} + 3e^{-2\sqrt{J_g}}$. Everything except $C'm^{-6} + 2^{-s}$ is at most $52C'J_0^{-\delta} + O(e^{-J_0^{\delta/2}})$, which is below $C'm^{-6}$ for $J_0$ large, as $m^{-6}$ is a power of $1/\log J_0$. For $g = 0$, L1 with $W_\infty, W_1 \le 2$ gives $\mathrm{err}_0 \le C'm^{-6} + 3C'J_0^{-9/4} + 2e^{-\sqrt{J_0}} + 2e^{-\sqrt{J_0}} \le 2C'm^{-6}$. (d) $m \ge 2\delta\log_3J_0 - 1 \ge \delta\log_3J_0$, so $m^{-6} \le (\ln 3)^6\delta^{-6}(\ln J_0)^{-6} \le 1.76\,\delta^{-6}(\ln J_0)^{-6}$; $2^{-s} \le (\ln J_0)^{-6}$; $G \le 5\ln J_0$. So the sum is at most $5\ln J_0\,(3.52\,\delta^{-6}C' + 1.25)(\ln J_0)^{-6} \le 24\,\delta^{-6}C'(\ln J_0)^{-5}$, using $C' \ge 1$. $\blacksquare$

The ledger's summary bounds the sum through a linear fall of $\log J_g$ to $\delta\log J$; the cruder count $G \cdot \max_g$ gives the same order $O_\delta((\log J)^{-5})$.

**The total length.** With $x_g = J_g$: from (b), $x_g \ge r^gJ_0 - 2\sum_{i<g}r^{g-1-i}x_i^{3/4}$ and $x_i \le r^iJ_0$, so
$$x_g \ge r^gJ_0 - 2J_0^{3/4}r^{g-1}\sum_{i<g}r^{-i/4} \ge r^gJ_0 - 43\,(r^gJ_0)^{3/4},$$
using $\sum_{i<g}r^{-i/4} \le r^{-g/4}/(r^{-1/4} - 1) \le 16.7\,r^{-g/4}$. Summing over $g < G$, with $\sum_g r^{3g/4} \le 1/(1 - r^{3/4}) \le 6.25$:
$$\tau_G := \sum_{g=0}^{G-1}J_g \ \ge\ \frac{J_0 - r^GJ_0}{d} - 270\,J_0^{3/4} .$$
Let $y = r^GJ_0$. Since $J_G < J_0^\delta$ and $J_G \ge y - 43y^{3/4}$: if $y \ge 86^4$ then $43y^{3/4} \le y/2$ and $y < 2J_0^\delta$; otherwise $y < 86^4 < 5.5\cdot 10^7$. Hence
$$\tau_G \ \ge\ \frac{J_0}{d} - 270\,J_0^{3/4} - \frac{2J_0^\delta + 5.5\cdot 10^7}{d} = \frac{J_0}{d} - O\big(J_0^{3/4} + J_0^\delta\big),$$
and $\tau_G \le J_0\sum_g r^g \le J_0/d$. (The bound $x_g \ge \dots$ at $g = G$ uses the recursion from $x_{G-1} \ge J_0^\delta$ only.)

## 5. Theorem G\*

**Theorem G\* (proved, given the input).** Fix $\delta \in (0, 1)$. There is $J_*(\delta, C')$ such that the following holds for every $J_0 \ge J_*$, every $h \ge 0$ and every $R \in \big\{[0, 2^{J_0}),\ R_0,\ R_1\big\}$, $R_e = \{n < 2^{J_0} : n \equiv e \bmod 2\}$. Let $n$ be uniform on $R$ and $N_0 = n + 2^{J_0}h$. With the deterministic block lengths $J_0 > J_1 > \dots > J_{G-1} \ge J_0^\delta$ of L6 (depending only on $J_0$ and $\delta$), $\tau_g = J_0 + \dots + J_{g-1}$, and $C_\delta = 24\,\delta^{-6}$:
- (a) For each $g < G$ the parity word of block $g$, $(\varepsilon_{\tau_g}(N_0), \dots, \varepsilon_{\tau_g + J_g - 1}(N_0))$, is within total variation $C_\delta C'(\ln J_0)^{-5}$ of uniform on $\{0,1\}^{J_g}$ (for $g = 0$: equal to uniform on the words of $R$).
- (b) For every $\varepsilon > 0$ with $\varepsilon dJ_0^\delta \ge 4$:
  $$P\Big(\max_{t \le \tau_G}\big|K_t(N_0) - t/2\big| > \varepsilon J_0\Big) \le C_\delta C'(\ln J_0)^{-5} + 2G\,e^{-\varepsilon^2d^2J_0^\delta} .$$
- (c) $J_0/d \ge \tau_G \ge J_0/d - 270J_0^{3/4} - (2J_0^\delta + 5.5\cdot 10^7)/d$.

All bounds are uniform in $h$. The whole word of length $\tau_G$ is **not** claimed to be near fair, and cannot be: $2^{J_0}$ starts give at most $2^{J_0}$ words. For fixed $\varepsilon$ the second term in (b) is smaller than any power of $J_0$, so (b) is the ledger's "$P(\max_{t \le \tau_G}|K_t - t/2| > \varepsilon J) \le C(\log J)^{-5}$".

*Proof.* Let $N_{g+1} = \Psi_g(N_g) := T^{J_g}(N_g)$, so $N_g = T^{\tau_g}(N_0)$ and the word of block $g$ is the parity word of length $J_g$ of $N_g$, a function of $N_g \bmod 2^{J_g}$ (Section 1.1). Let $\mathcal{L}_g$ be the law of $N_g$. Let $\mathrm{err}_g$ be as in L6 (c).

*Generation 0.* Block 0 is the parity word of $n$ (periodicity), uniform on the words of $R$ by Terras. By periodicity $N_1 = T^{J_0}(n) + 3^{K}h$ with $(K, T^{J_0}(n))$ of law $\lambda_w$, $w \in \{w_{J_0}, w^{(0)}_{J_0}, w^{(1)}_{J_0}\}$ (Lemma 1.2). As in the proof of L4 (interior case, with $\lambda_w$ in place of $\lambda_\alpha$), the law $I_1$ of $Y' + 3^{K'}h$ with $(K', Y') \sim \lambda^*_w := \Pi_m\lambda_w(\cdot \mid K \ge k^-_1)$ lies in $\mathcal{Q}_1$, and $d_{TV}(\mathcal{L}_1, I_1) \le \tfrac12E_w(J_0, m) + \lambda_w(K < k^-_1) = \mathrm{err}_0$.

*Ideal laws.* Put $I_0 = \mathcal{L}_0$. For $1 \le g \le G-2$, given $I_g \in \mathcal{Q}_g$, L4 (with L6 (a)) gives $I_{g+1} \in \mathcal{Q}_{g+1}$ with $d_{TV}(\Psi_{g\#}I_g, I_{g+1}) \le \mathrm{err}_g$. So $d_{TV}(\Psi_{g\#}I_g, I_{g+1}) \le \mathrm{err}_g$ for $0 \le g \le G - 2$.

(a) Since $\mathcal{L}_{g+1} = \Psi_{g\#}\mathcal{L}_g$ and push-forward does not increase total variation, $d_{TV}(\mathcal{L}_{g+1}, I_{g+1}) \le d_{TV}(\mathcal{L}_g, I_g) + \mathrm{err}_g$, so $d_{TV}(\mathcal{L}_g, I_g) \le \sum_{i<g}\mathrm{err}_i$. Under $I_g$ ($g \ge 1$) the word of block $g$ is within $2^{J_g}3^{m - k^-_g}/4 \le 2^{-s}/4$ of uniform (L5, L6 (a)). Add, and use L6 (d).

(b) *The good event.* Let $B_g$ be the set of $N$ whose parity word $(\varepsilon_0, \dots, \varepsilon_{J_g - 1})$ of length $J_g$ satisfies $\max_{t \le J_g}|\varepsilon_0 + \dots + \varepsilon_{t-1} - t/2| > \varepsilon dJ_g$. If $N_g \notin B_g$ for all $g < G$, then for $t$ in block $g$, $|K_t(N_0) - t/2| \le \sum_{i \le g}\varepsilon dJ_i \le \varepsilon d\,J_0/d = \varepsilon J_0$, because $J_i \le r^iJ_0$ and $\sum_i r^i = 1/d$. So the event in (b) lies in $\bigcup_{g<G}\{N_g \in B_g\}$.

*The maximal inequality inside a block.* For independent fair bits, $S_t = \sum_{u<t}(\varepsilon_u - \tfrac12)$ is a martingale with increments in $[-\tfrac12, \tfrac12]$; $e^{\lambda S_t}$ is a submartingale, so by Doob's inequality and Hoeffding's lemma $P(\max_{t \le n}S_t \ge x) \le e^{-\lambda x}Ee^{\lambda S_n} \le e^{-\lambda x + \lambda^2n/8}$, which is $e^{-2x^2/n}$ at $\lambda = 4x/n$. With the symmetric bound, $P(\max_{t \le n}|S_t| \ge x) \le 2e^{-2x^2/n}$. For a uniform word, $P(B_g) \le 2e^{-2\varepsilon^2d^2J_g} \le 2e^{-\varepsilon^2d^2J_0^\delta}$. For the word of $R_e$ (first letter fixed, the rest fair) the deviation moves by at most $\tfrac12$, and $P(B_0) \le 2e^{-2(\varepsilon dJ_0 - 1)^2/J_0} \le 2e^{-\varepsilon^2d^2J_0}$ because $\varepsilon dJ_0 \ge 4$. Under $I_g$, $g \ge 1$, $I_g(B_g) \le 2e^{-\varepsilon^2d^2J_0^\delta} + 2^{-s}/4$ by L5.

*The thinning coupling.* Work on the finite probability space of $n$, with $P$ uniform on $R$; let $\Phi_g(n) = N_g$. We build functions $1 \ge \varphi_0 \ge \varphi_1 \ge \dots \ge \varphi_{G-1} \ge 0$ on that space with
$$\Phi_{g\#}(\varphi_g P) \le I_g \quad\text{(as measures)}, \qquad E\varphi_{g+1} \ge E\varphi_g - \mathrm{err}_g .$$
Start with $\varphi_0 = 1$: $\Phi_{0\#}P = \mathcal{L}_0 = I_0$. Given $\varphi_g$, let $\mu = \Phi_{g+1\#}(\varphi_gP) = \Psi_{g\#}\Phi_{g\#}(\varphi_gP)$; since push-forward is monotone, $\mu \le \Psi_{g\#}I_g$. Let $\nu = \min(\mu, I_{g+1})$ pointwise on $\mathbb{Z}_{\ge 0}$, $\rho = \nu/\mu$ where $\mu > 0$ and $\rho = 0$ elsewhere, and $\varphi_{g+1}(n) = \varphi_g(n)\rho(\Phi_{g+1}(n))$. Then $\varphi_{g+1} \le \varphi_g$, and $\Phi_{g+1\#}(\varphi_{g+1}P) = \rho\mu = \nu \le I_{g+1}$. Its mass is
$$\|\nu\| = \|\mu\| - \sum_x\big(\mu(x) - I_{g+1}(x)\big)_+ \ \ge\ \|\mu\| - \sum_x\big(\Psi_{g\#}I_g(x) - I_{g+1}(x)\big)_+ = E\varphi_g - d_{TV}(\Psi_{g\#}I_g, I_{g+1}) ,$$
the inequality because $\mu \le \Psi_{g\#}I_g$ pointwise, and the last equality because both $\Psi_{g\#}I_g$ and $I_{g+1}$ are probability measures. So $E\varphi_{g+1} \ge E\varphi_g - \mathrm{err}_g$ and $E\varphi_{G-1} \ge 1 - \sum_{g \le G-2}\mathrm{err}_g$. Now
$$P\Big(\bigcup_{g<G}\{N_g \in B_g\}\Big) \le E[1 - \varphi_{G-1}] + \sum_{g<G}E\big[\varphi_{G-1}\mathbf{1}_{B_g}(N_g)\big] \le \sum_{g \le G-2}\mathrm{err}_g + \sum_{g<G}E\big[\varphi_g\mathbf{1}_{B_g}(N_g)\big],$$
using $\varphi_{G-1} \le \varphi_g$. And $E[\varphi_g\mathbf{1}_{B_g}(N_g)] = \Phi_{g\#}(\varphi_gP)(B_g) \le I_g(B_g)$. With the bounds on $I_g(B_g)$ above and L6 (d):
$$P(\cdots) \le \sum_{g \le G-2}\mathrm{err}_g + G\cdot 2^{-s}/4 + 2Ge^{-\varepsilon^2d^2J_0^\delta} \le C_\delta C'(\ln J_0)^{-5} + 2Ge^{-\varepsilon^2d^2J_0^\delta} .$$

(c) is the length bound at the end of Section 4. $\blacksquare$

*Which form of (b) is proved.* The thinning form, with $(\ln J_0)^{-5}$, as the reader's correction (1) required. A plain union bound $\sum_g P(N_g \in B_g) \le \sum_g\big(d_{TV}(\mathcal{L}_g, I_g) + I_g(B_g)\big)$ would give only $G\sum_g\mathrm{err}_g = O((\ln J_0)^{-4})$, because the errors $d_{TV}(\mathcal{L}_g, I_g)$ are cumulative. The thinning charges each step error once.

*Relation to Proposition 38.8.* Generation 1 alone (block $J_1 \approx rJ_0$) is the content of the fourth look's Proposition 38.8; there the base was $m' = \lceil\sqrt J\,\rceil$ and the input was applied per level. L1 replaces that by the two-base argument.

## 6. L7 and Hypothesis S$(a, \beta)$

**Hypothesis S, quoted from the ledger (Section 38, item 17):**

> **Hypothesis S($a$, $\beta$)** (a hypothesis about the Collatz map; not claimed). There are $M_0$ and $\epsilon(v) \to 0$ such that for *every* $v \ge M_0$, with $L = \log_2 v$, $x_\beta = (1-\beta)/d$, and $N = v + 2u$ for $u$ uniform below $2^{\lfloor a \log_2 v \rfloor}$:
> $$P\Big( \sup_{x \le x_\beta} \big| \mathrm{len}(T^{xL} N) - L(1 - d\,x) \big| > \epsilon(v)\, L \Big) \le \epsilon(v).$$

*Reading.* $\mathrm{len}(y) = \lfloor\log_2 y\rfloor + 1$ is the bit length; $T^{xL}$ means $T^{\lfloor xL\rfloor}$; $x$ ranges over $[0, x_\beta]$. The ledger writes $d = 0.2075$. **This note reads $d$ as the exact drift $1 - \tfrac12\log_2 3 = 0.207519\ldots$**: with the rounded value taken literally, the profile $L(1 - dx)$ is off by $1.9\cdot 10^{-5}xL$, and S would be false as soon as $\epsilon(v)$ falls below about $1.9\cdot 10^{-5}x_\beta$ (given that the orbit follows the exact drift, which is what Theorem 6.1 proves). The rounding is evidently not intended.

**Theorem 6.1 (S in the density-type range; proved, given the input).** For every $0 < a < 1$ and every $\beta > 1 - a$, Hypothesis S($a$, $\beta$) holds, with $\epsilon(v) = C_aC'(\ln\log_2 v)^{-5}$ for $v \ge M_0(a, \beta, C')$ and $\epsilon(v) = 1$ below; $C_a$ is absolute given $a$. The proof also allows $u$ uniform below $2^{A}$ for any integer $A$ with $|A - a\log_2 v| \le 2$.

*Proof.* If $\beta \ge 1$ then $x_\beta \le 0$ and only $x = 0$ (if any) occurs, where $|\mathrm{len}(N) - L| \le 2$; so assume $1 - a < \beta < 1$. Fix $\delta = \tfrac12$. Let $v$ be large, $L = \log_2 v$, $A = \lfloor aL\rfloor$ (or any $A$ with $|A - aL| \le 2$),
$$s' = \lceil 5\log_2\ln L\rceil, \quad J = A - s', \quad J_0 = J + 1, \quad \varepsilon_1 = (\ln L)^{-5} .$$

*Step 1: the parity-class restriction and aligned dyadic blocks (Lemma L7, first half).* Write $v = e + 2v'$ with $e \in \{0, 1\}$. Then $N = e + 2M$ with $M = v' + u$ uniform on the interval $[v', v' + 2^A)$. The aligned blocks $[h2^J, (h+1)2^J)$ contained in that interval cover all of it except at most $2(2^J - 1)$ points at its two ends, so the boundary mass is below $2^{J+1}/2^A = 2^{1 - s'} \le 2(\ln L)^{-5}$. Given that $M$ lies in a full block $h$, $M = n + 2^Jh$ with $n$ uniform below $2^J$, and
$$N = (e + 2n) + 2^{J_0}h = n'' + 2^{J_0}h, \qquad n'' \text{ uniform on } R_e = \{n'' < 2^{J_0} : n'' \equiv e \bmod 2\}.$$
This is the setting of Theorem G\* with $R = R_e$.

*Step 2: the good event.* Let $\mathcal{G}$ be the event that $N$ lies in a full block and $\max_{t \le \tau_G}|K_t(N) - t/2| \le \varepsilon_1J_0$. By Step 1 and G\* (b) (with $\varepsilon_1dJ_0^{1/2} \ge 4$ for large $L$),
$$P(\mathcal{G}^c) \le 2(\ln L)^{-5} + 1536\,C'(\ln J_0)^{-5} + 2Ge^{-\varepsilon_1^2d^2J_0^{1/2}} .$$
Since $J_0 \ge aL - s' - 2 \ge \sqrt L$ for large $L$, $\ln J_0 \ge \tfrac12\ln L$, and the right side is at most $5\cdot 10^4\,C'(\ln L)^{-5}$ for large $L$.
By G\* (c), $\tau_G \ge J_0/d - O(J_0^{3/4} + J_0^{1/2}) \ge (aL - s' - 2)/d - O(L^{3/4})$. Since $a > 1 - \beta$, this exceeds $x_\beta L + 1 = (1 - \beta)L/d + 1$ once $L$ is large. So on $\mathcal{G}$, $|K_t - t/2| \le \varepsilon_1J_0 \le \varepsilon_1L$ for every $t \le x_\beta L + 1$ (note $J_0 \le aL + 3 \le L$).

*Step 3: the length on the good event (Lemma L7, second half: the $c_t \ge 0$ argument).* By the affine formula, $T^tN = 3^{K_t}N2^{-t}(1 + \eta_t)$ with
$$\eta_t = \frac{c_t}{3^{K_t}N} = \sum_{s<t,\ \varepsilon_s = 1}\frac{2^s}{3^{K_s + 1}N} \ \ge\ 0 .$$
In particular $T^tN \ge 3^{K_t}N/2^t$ for every $N$ and $t$, with no condition. On $\mathcal{G}$, for $s \le x_\beta L + 1$:
$$\log_2\frac{3^{K_s}N}{2^s} = \log_2 N - ds + (K_s - s/2)\log_2 3 \ \ge\ L - d(x_\beta L + 1) - 1.585\,\varepsilon_1L = \beta L - d - 1.585\,\varepsilon_1L \ \ge\ \beta L/2$$
for large $L$. Hence each term of $\eta_t$ is at most $\tfrac13 2^{-\beta L/2}$, and $\eta_t \le (x_\beta L + 1)2^{-\beta L/2} \le 1/L$ for large $L$ (note $x_\beta < 1/d < 5$). So, for $t \le x_\beta L + 1$,
$$\log_2 T^tN = \log_2 N - dt + (K_t - t/2)\log_2 3 + \log_2(1 + \eta_t), \qquad 0 \le \log_2(1 + \eta_t) \le 1.45/L .$$
Also $0 \le \log_2 N - L \le 1$ (since $N \le v + 2^{A+1} \le 2v$ for large $L$, because $A + 1 \le aL + 3 < L - 1$), and $0 < \mathrm{len}(y) - \log_2 y \le 1$. Therefore on $\mathcal{G}$, for $t \le x_\beta L + 1$,
$$\big|\mathrm{len}(T^tN) - (L - dt)\big| \le 1 + 1 + 1.585\,\varepsilon_1L + 1.45/L \le 3 + 1.585\,\varepsilon_1L .$$
For $x \in [0, x_\beta]$ and $t = \lfloor xL\rfloor$, $|(L - dt) - L(1 - dx)| < d$. So
$$\sup_{x \le x_\beta}\big|\mathrm{len}(T^{\lfloor xL\rfloor}N) - L(1 - dx)\big| \le 4 + 1.585\,\varepsilon_1L \le \big(4/L + 1.6(\ln L)^{-5}\big)L .$$

*Step 4: the rate.* Put $\epsilon(v) = 5\cdot 10^4\,C'(\ln\log_2 v)^{-5}$ for $v \ge M_0$, with $M_0$ so large that all "for large $L$" above hold and $\epsilon(v) \ge 4/L + 1.6(\ln L)^{-5}$; put $\epsilon(v) = 1$ for $v < M_0$ (then the inequality of S is trivial). Steps 2 and 3 give $P(\sup\cdots > \epsilon(v)L) \le P(\mathcal{G}^c) \le \epsilon(v)$. Nothing depends on $v$ except through $L$: the bounds are uniform in $e$ and in the block index $h$. $\blacksquare$

*Remark 6.2 (why only $\beta > 1 - a$).* The proof uses the random low part of $N$ for $\tau_G \approx J_0/d \approx aL/d$ steps, and the descent to $N^\beta$ takes $(1 - \beta)L/d$ steps. Below $\beta = 1 - a$ the orbit becomes shorter than the fixed high part $h$ before reaching $N^\beta$; the ledger (item 17, "S changes character at $\beta = 1 - a$") explains why S is then no longer of density type. The ledger's earlier ranges: Terras gives $\beta \ge 1 - da$; Proposition 38.8 gives $\beta \ge 1 - 1.79\,da$; the new range is $1 - a < \beta < 1 - 1.79\,da$ (roughly $1 - a < \beta < 1 - 0.371a$).

*Remark 6.3 (the map $3x - 1$; sketch, not written out).* $T'(y) = (3y - 1)/2$ on odd $y$ and $y/2$ on even $y$ satisfies $T'(y) = -T(-y)$. Parities of $y$ and $-y$ agree. The affine formula, periodicity and Lemma 1.1 hold for $T$ on all of $\mathbb{Z}$ (the Lean files prove them on $\mathbb{N}$; the proofs are the same), exactness becomes $-3^k < T^J(n) \le 0$ for $-2^J < n \le 0$, and the classes $\mathcal{Q}$ can be taken with $H$ of either sign. Theorem G\* then holds for $T$ on blocks of negative integers, hence for $T'$ on blocks of positive integers. In Step 3, $T'^tN = 3^{K_t}N2^{-t}(1 - \eta_t)$ with the same $\eta_t$, and the bound $\eta_t \le 1/L$ on the good event used only the parities. So Theorem 6.1 holds for $3x - 1$ with the same $d$. These adaptations were not written out line by line; they are recorded as a sketch. For $5x + 1$ the drift is positive and S is false (ledger, item 17, *Siblings*).

## 7. The corollary for Proposition 38.6

**Proposition 38.6, quoted from the ledger (Section 38, item 17):**

> **Proposition 38.6 (conditional).** Assume S($a$, $\beta$). Let the label probability be $c/\log_2 y$ with size uniform below $2^{\lfloor a \log_2 y \rfloor}$. If $\beta^{c/d} < d/(d+g) = 0.2619$, that is $c > 0.278/\ln(1/\beta)$, then almost surely every orbit of $G_\omega$ is eventually periodic. In particular, if S($a$, $\beta$) holds for every $\beta > 0$ with $a > 1 - \beta$ (the range in which S is of density type, see below), then every $c > 0$ suffices, with label exponent $a > 1 - e^{-0.278/c}$: as $c \to 0$ the labels must be nearly as large as the number.

Here $G_\omega(y) = T(y) + 2\omega(y)$, labels independent, $d = 0.2075$, $g = 0.585$ (item 17).

**The quantifiers match.** The "in particular" clause needs S($a$, $\beta$) for the pairs with $\beta > 0$ and $a > 1 - \beta$, with the label exponent $a < 1$. Theorem 6.1 gives S($a$, $\beta$) for every $0 < a < 1$ and every $\beta > 1 - a$, which is the same set of pairs. Given $c > 0$, let $\beta_c = (d/(d+g))^{d/c}$; the condition $\beta^{c/d} < d/(d+g)$ is $\beta < \beta_c$. For a label exponent $a$ with $1 - \beta_c < a < 1$, choose $\beta \in (1 - a, \beta_c)$. Then S($a$, $\beta$) holds by Theorem 6.1 and the condition of Proposition 38.6 holds, so its conclusion follows.

**Corollary 7.1 (conditional on the input, on everything proved above, and on Proposition 38.6 itself, which was derived by hand and read once; not re-proved here).** For every label rate $c > 0$ and every label exponent $a$ with $1 - (d/(d+g))^{d/c} < a < 1$, labels nonzero with probability $c/\log_2 y$ and of size uniform below $2^{\lfloor a\log_2 y\rfloor}$, almost surely every orbit of $G_\omega$ is eventually periodic. Numerically $(d/(d+g))^{d/c} \approx e^{-0.27806/c}$ (with $d = 0.2075$, $g = 0.585$: $d\ln((d+g)/d) = 0.278063$; with the exact values $d = 1 - \tfrac12\log_2 3$, $g = \log_2 3 - 1$: $0.278064$).

*Two small points.* (i) The ledger's clause writes $a > 1 - e^{-0.278/c}$; since $0.278 < 0.27806$, that range is wider than what the condition of 38.6 gives, by a sliver (the exponents differ by $6\cdot 10^{-5}/c$). The corollary above uses the unrounded constant. (ii) In S the range of $u$ is indexed by $v$, while in Proposition 38.6 the label size is indexed by the labelled point $y$, and $v = T(y)$ or similar; $\lfloor a\log_2 y\rfloor$ and $\lfloor a\log_2 v\rfloor$ differ by at most 1. Theorem 6.1 allows $|A - a\log_2 v| \le 2$, so this does not matter. How Proposition 38.6 uses S is part of its own proof, which is taken as given.

**So the unconditional threshold $c > 1.196$ of item 17 is removed, conditionally:** given the input (with its definitions being Tao's), the tenth look, the chain of this note, and Proposition 38.6. Nothing here concerns $\omega = 0$.

## 8. What is not proved, the weakest points, and the checks

### 8.1 Not proved here

- The match of the Lean definitions with Tao's objects and with the objects of this note (Section 2): by reading only.
- Proposition 38.6 (taken as given; read once in the ledger).
- The $3x - 1$ version (Remark 6.3): a sketch.
- Hypothesis $J(m')$ with $m'$ a power of $J$ (the fifth look's form): not proved and not needed.
- Anything about every orbit, about $\omega = 0$, or about the Collatz conjecture.
- No step of the chain is marked GAP: every step above was written out with its proof.

### 8.2 Weakest points

- **The input's provenance.** Proposition 36.3 was obtained by modifying Tao's proof; at $A = 6$ it is a Lean theorem on top of a downloaded development, compiled from source, with no whole-project kernel replay (ledger, item 19). All the rest is on paper.
- **Size.** $C' \ge 2^{481}$ and of the order $20^{6409}C$. The bound of G\* is below 1 only for $\ln J_0$ beyond about $(24\delta^{-6}C')^{1/5}$, and $J_*$ is larger still. No numerical test at accessible sizes can confirm or refute the chain (8.3, item 8).
- **Length of the argument.** Theorem G\* uses the tenth look at every generation, L1 at every generation, and a thinning coupling. Each was checked by hand once, by its writer, in this text. The independent reader of the ledger saw only the summaries.
- **Places where this text departs from the ledger's summaries** (none changes a conclusion):
  1. L6: the base $m_g = \lfloor 2\log_3 J_g\rfloor$ together with the formula for $J_{g+1}$ through $m_{g+1}$ is circular as written; replaced by a constant base $m = \lfloor 2\delta\log_3 J_0\rfloor$.
  2. L4: the partial-block mass is $2^{1-s}3^{-m} + 2\cdot 3^{m-k_-}$, slightly better than the summary's $2^{1-s}$.
  3. G\* (b): the bound carries an extra term $2Ge^{-\varepsilon^2d^2J_0^\delta}$ from the within-block maximal inequality, negligible for fixed $\varepsilon$; the summary omits it.
  4. S in Section 38, item 17 of the ledger is applied to $N = v + 2u$, a parity class. Block 0 is then a first-parity class, whose dictionary weight has supremum 2 (Lemma 1.2 (b)); L1 is stated for such weights. The summary does not mention this; it costs a factor 2 in one term.
  5. S must be read with the exact $d = 1 - \tfrac12\log_2 3$ (Section 6); with $d = 0.2075$ literally it is false for small $\epsilon(v)$.
  6. The clause of Proposition 38.6 uses $0.278$ where the condition gives $0.27806$ (Section 7).
  7. L3's constant 50 holds with $\phi \le 3^a(1 + 2\cdot 3^a2^{-j})$; L1's bound $2C'a^{-6} + 3C'J^{-9/4} + 4e^{-2\sqrt J}$ is confirmed as an $\ell^1$ bound; the rate $\epsilon(v) \approx C'(\log\log v)^{-5}$ is confirmed.

### 8.3 Numerical checks run for this note

Two scratch scripts, `checks.py` and `checks2.py`, in a scratch folder; **they are not kept in the repository.** `checks.py` runs in about 5 s, `checks2.py` in under 3 minutes. All exact checks use rational arithmetic.

1. Affine formula, $0 \le T^Jn < 3^k$, $X = \sigma_{b(n)}$ and $A(b) = J - z$ (Lemma 1.1): all $n < 2^J$, $J = 8$ and $12$. Pass.
2. Dictionary (Lemma 1.2 (a)): $P(K = k, X \equiv x \bmod 3^{k+a}) = \sum_t w_J(t)\mu_{k,k+a}(x,t)$ for $J = 12$, $a = 2$, all $k$ including $k = 0$: 3664 cells, 0 mismatches.
3. L1 (a), the low-digit identity: $J \in \{12, 14\}$, $M \in \{2, 3\}$, all $k \ge M$ and all $x$: 0 mismatches.
4. Lemma 3.3 (i), $E_kf = E_{k+1}Rf$: 40 random rational $f$ with $k \le 4$, $a \le 3$, totals up to $k + 6$ (so both sides are finite sums): 0 failures.
5. Lemma 3.3 (ii) and (iii), $R\Pi = \Pi R$ for $m_0 \le k$ and $\|Rf\| \le 3\|f\|$: 20 random $f$. Pass.
6. Proposition 3.4, $D_k(a) \le 3D_{k+1}(a-1)$ at $m_0 = 1$ (totals truncated at $k + a + 14$; neglected mass at most $4\cdot 10^{-3}$):

   | $(k, a)$ | $D_k(a)$ | $D_{k+1}(a-1)$ | ratio |
   |---|---|---|---|
   | (1, 1) | 1.3333 | 0.9524 | 1.400 |
   | (2, 1) | 1.6296 | 0.9981 | 1.633 |
   | (1, 2) | 1.7778 | 1.6296 | 1.091 |
   | (2, 2) | 1.8764 | 1.5546 | 1.207 |
   | (3, 1) | 1.5546 | 1.0003 | 1.554 |

   All ratios are below 3, consistent with the ledger reader's 1.4 to 2.4.
7. Lemma L5's bound $2^j/(4L)$ for progressions of step $3^m$: 300 random cases. Pass. The identity $\eta_t = \sum_s 2^s/(3^{K_s+1}N)$ of Section 6, Step 3: 2000 random $(N, t)$. Pass.
8. *Sizes at small $J$ (not checks of a bound; they show that the bounds are asymptotic only).* Theorem 3.5's left side at $m_0 = k$, summed over $k$: 0.4051 ($J = 14$, $a = 1$), 1.0265 ($J = 14$, $a = 2$), 0.9370 ($J = 16$, $a = 2$). The L3 quantity $\max_\alpha d_{TV}(\lambda_\alpha, \lambda)$: 0.2214, 0.1865, 0.1721 at $a = 1$ and 0.5674, 0.4699, 0.4295 at $a = 2$, for $J = 12, 16, 18$. The L1 quantity $E(J, m)$ (an $\ell^1$ distance, at most 2): 0.9544, 0.9706, 0.9775 at $m = 1$ and 0.7944, 0.8259, 0.8362 at $m = 2$, for $J = 12, 16, 18$. At these sizes $2^J$ starts fall into about $3^{J/2}$ cells per level, a few per cell, so the fibre-level distances are dominated by sampling of a finite set; they say nothing about the asymptotic bounds.

Not checked numerically: the thinning coupling, the length recursion of L6 beyond the arithmetic shown, and Theorem 6.1 (the ledger's ad hoc tests of S in item 17 were in the range $\beta < 1 - a$, where this note claims nothing).

**The Collatz conjecture is not proved.**

### 8.4 Reader's findings on this text (12 December 2026)

An independent adversarial reader read all of this note and found no error that breaks a conclusion. Its findings, recorded here and not all applied in the body:

1. "Any block of $2^J$ integers" overstates: Theorem G\* covers aligned dyadic blocks $[h2^{J_0}, (h+1)2^{J_0})$ and their parity classes. A general interval needs the decomposition of Section 6, Step 1.
2. Hypothesis S is proved with $d$ read as the exact $1 - \tfrac12\log_2 3$. The ledger's item 17 writes $d = 0.2075$; taken literally that S is not what is proved. Proposition 38.6 is then applied with the exact $d$ and $g$.
3. The statements for $3x - 1$ are a sketch (Remark 6.3), not a proof. The reader checked exactness for negative starts exhaustively for $J \in \{6, 10, 13\}$.
4. Corollary 7.1: the constant is 0.278064 with exact $d$; "= $e^{-0.27806/c}$" should read "$\approx$", or the constant be rounded up to 0.27807.
5. Lemma L3: the constant 50 needs the condition $97.2\cdot 3^a2^{-j} \le 1.4$ (not 1.6), or 51 in place of 50; Lemma L4 should state the condition, which L6 supplies.
6. Section 8.2, item 4: "Section 7 of the ledger" should read Section 38, item 17.
7. In G\*(b) the hypothesis $\varepsilon dJ_0^\delta \ge 4$ is stronger than needed.

The reader's exact checks (own code, not kept): the dictionary at $J = 10$, $a = 2$ for all three weights, 972 cells each; Lemma L1(a) under the first-parity weight; the digit bijection and Theorem 3.5 at $J = 11$; Lemma 3.3(i) on 15 random functions; the L5 bound on 200 random cases; the thinning coupling on 300 random toy chains; the L6 recursion at $J_0 = 10^6, 10^9, 10^{12}, 10^{15}$ ($\tau_G/J_0 = 3.69, 4.57, 4.77, 4.81$ against $1/d = 4.82$). No failures. The quotation of the Lean theorem and its restatement were compared with the Lean source and match.

*Applied in the body (12 December 2026, after 8.4 was written):* findings 2, 3, 5 and 6, and finding 4 where the equality sign occurred. Findings 1 and 7 are left as stated here: the title already says "aligned dyadic block", and the stronger hypothesis in G\*(b) is harmless.
