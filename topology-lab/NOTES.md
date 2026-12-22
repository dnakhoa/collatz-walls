# 2-Adic Topology, Shift Conjugacy, and the Directional $+1$

## 1. The Accelerated Family $T_c$ on $\mathbb{Z}_2$

For any odd integer $c \in \mathbb{Z}$, define the accelerated $3x + c$ map on the 2-adic integers $\mathbb{Z}_2$:

$$
T_c(x) = \begin{cases}
x / 2 & \text{if } x \equiv 0 \pmod{2}, \\
(3x + c) / 2 & \text{if } x \equiv 1 \pmod{2}.
\end{cases}
$$

Here $c = +1$ is the standard Collatz map and $c = -1$ is the $3n - 1$ map (conjugate via $x \mapsto -x$ to $T_{+1}$ on negative integers).

Because division by $2$ is a continuous shift in $\mathbb{Z}_2$ and parity depends only on the lowest bit, $T_c : \mathbb{Z}_2 \to \mathbb{Z}_2$ is continuous and measure-preserving with respect to Haar measure on $\mathbb{Z}_2$.

Define the $k$-step parity vector $Q_k(x; c) = (p_0, p_1, \dots, p_{k-1}) \in \{0, 1\}^k$ by $p_j = T_c^j(x) \bmod 2$. Passing to the limit $k \to \infty$ gives the **2-adic shift conjugacy**

$$
Q_{\infty, c} : \mathbb{Z}_2 \xrightarrow{\;\sim\;} \{0, 1\}^{\mathbb{N}},
$$

which is a homeomorphism conjugating $T_c$ to the left shift $\sigma(p_0, p_1, p_2, \dots) = (p_1, p_2, \dots)$.

---

## 2. Why Pure $\mathbb{Z}_2$ Topology Misses $+1$

For any odd $c \in \mathbb{Z}$, the map $x \mapsto c x$ is a homeomorphism (in fact an isometry) of $\mathbb{Z}_2$ satisfying:

$$
T_c(c x) = \begin{cases}
c x / 2 = c \, T_1(x) & x \equiv 0 \pmod{2}, \\
(3cx + c) / 2 = c (3x + 1)/2 = c \, T_1(x) & x \equiv 1 \pmod{2}.
\end{cases}
$$

Since $c$ is odd, $c x \equiv x \pmod{2}$ at every step, so

$$
Q_k(c x; c) = Q_k(x; 1) \qquad \forall k \ge 1,\; \forall x \in \mathbb{Z}_2.
$$

**Implication:** Inside $\mathbb{Z}_2$ alone, $T_{+1}$ and $T_{-1}$ (and every $T_c$ for odd $c$) are **topologically conjugate and metrically identical**. Any purely 2-adic argument that ignores the embedding $\mathbb{N}^+ \hookrightarrow \mathbb{Z}_2$ and the Archimedean order $x > 0$ fails the Acid Test immediately.

---

## 3. Three Directional Effects of $+1$ When Coupled to $\mathbb{N}^+$

The sign and magnitude of $+1$ become decisive only when **2-adic parity geometry meets the Archimedean half-line $\mathbb{R}_{>0}$** inside $\mathbb{N}^+ = \mathbb{Z} \cap \mathbb{R}_{>0}$.

### Effect 1: Bernstein's Inverse Conjugacy & the Half-Space Sign Flip

Let $\vec{p} = (p_0, \dots, p_{b-1}) \in \{0,1\}^b$ be a parity word of length $b \ge 1$ with $a$ ones at indices $0 \le d_0 < d_1 < \dots < d_{a-1} < b$. Define the **Bernstein numerator**

$$
N(\vec{p}) = \sum_{j=0}^{a-1} 2^{d_j} 3^{a - 1 - j}.
$$

Iterating $T_c$ along $\vec{p}$ gives

$$
T_c^b(x) = \frac{3^a x + c \cdot N(\vec{p})}{2^b}.
$$

Therefore:
1. For any finite prefix $\vec{p}$ of length $k$, the unique cylinder residue in $\mathbb{Z}/2^k\mathbb{Z}$ mapping onto $\vec{p}$ is
   $$Q_k^{-1}(\vec{p}; c) \equiv -c \cdot N(\vec{p}) \cdot (3^a)^{-1} \pmod{2^k}.$$
2. For an infinite periodic parity word $\vec{p}^{\,\infty}$, the unique periodic point in $\mathbb{Z}_2$ (in fact in $\mathbb{Z}_{(2)} \subset \mathbb{Q}$) is
   $$x_0(\vec{p}, c) = \frac{c \cdot N(\vec{p})}{2^b - 3^a}.$$

Because $N(\vec{p}) > 0$ whenever $a \ge 1$, the requirement $x_0(\vec{p}, c) > 0$ **flips across the critical line $b = a \log_2 3$**:

- For **$c = +1$**: $x_0 > 0 \iff 2^b - 3^a > 0$ (strictly **contractive** parity words, $b / a > \log_2 3$).
- For **$c = -1$**: $x_0 > 0 \iff 3^a - 2^b > 0$ (strictly **expansive** parity words, $b / a < \log_2 3$).

Notice what happens for the smallest denominators $|2^b - 3^a| = 1$:
- $2^b - 3^a = +1$ has the unique solution $(a, b) = (1, 2)$ (Catalan/Mihăilescu, and elementary mod $4$/$3$), giving only $x_0 = 1/(4-3) = 1$.
- $3^a - 2^b = +1$ has $(a, b) = (1, 1)$ (giving $\{1\}$) **and** $(a, b) = (2, 3)$ (since $3^2 - 2^3 = 1$), immediately creating the $5 \to 7 \to 10 \to 5$ positive cycle for $T_{-1}$.

### Effect 2: Carry-Chain / Sticky-Odd Fixed-Point Duality in $\mathbb{Z}_2$

Adding $+1$ vs. $-1$ points the binary carry propagation in opposite directions:

- **Under $T_{+1}$:** Every $n = m \cdot 2^k + (2^k - 1)$ (ending in $k$ trailing `1`s) remains odd for at least $k$ consecutive steps:
  $$T_{+1}^k(m \cdot 2^k + 2^k - 1) = 3^k(m + 1) - 1.$$
  In particular, for $m = 0$, $T_{+1}^k(2^k - 1) = 3^k - 1$ (even). The infinite sticky-odd fixed point $T_{+1}(-1) = -1$ corresponds to $-1 = \dots 11111_2 \in \mathbb{Z}_2 \setminus \mathbb{N}^+$, which lies **outside** the positive integers. Every positive integer has a finite trailing run of `1`s and must eventually hit a `0` and divide by $2$.

- **Under $T_{-1}$:** Every $n = m \cdot 2^k + 1$ (a `1` separated from higher bits by $k-1$ zeros) remains odd for at least $k-1$ steps ($k$ steps when $m$ is odd, e.g. $m=1$):
  $$T_{-1}^k(m \cdot 2^k + 1) = 3^k m + 1.$$
  The infinite sticky-odd fixed point $T_{-1}(+1) = +1$ corresponds to $+1 = \dots 00001_2 \in \mathbb{N}^+$, sitting **inside** the positive integers.

Thus $+1$ injects positive carry pressure that burns off trailing `1`-blocks while expanding upward, whereas $-1$ creates a sticky trap around sparse `1` + `0`-blocks inside $\mathbb{N}^+$.

### Effect 3: Directional Multiplicative Drift Perturbation

For any odd integer $n > 0$, the single-step multiplicative ratio is

$$
\frac{T_c(n)}{n} = \frac{3}{2} + \frac{c}{2n}.
$$

On $\log_2$ scale, $+1$ adds a strictly positive drift $\log_2\bigl(1 + \frac{1}{3n}\bigr) > 0$, forcing any closed loop in $\mathbb{N}^+$ to have $2^b > 3^a$ (more divisions by $2$ than the $\log_2 3$ threshold). Conversely, $-1$ subtracts $\log_2\bigl(1 - \frac{1}{3n}\bigr) < 0$, allowing an expansive parity word with $3^a > 2^b$ to balance its net gain near small $n$ and close into a positive cycle.

---

## 4. The Open Wall (The Bridge Problem)

Effects 1–3 explain cleanly why $+1$ and $-1$ behave differently on $\mathbb{N}^+$ and why $T_{-1}$ spawns immediate extra cycles. However, they do **not** yet close the Collatz conjecture, because two hard obstructions remain:

1. **Eliminating large positive cycles for $c = +1$:** Although $2^b > 3^a$ is forced, Diophantine approximations to $\log_2 3$ produce arbitrarily large pairs $(a, b)$ where $2^b - 3^a > 0$ is tiny relative to $N(\vec{p})$ (e.g., $2^{665} - 3^{420}$). Proving $2^b - 3^a$ never divides $N(\vec{p})$ for all non-trivial primitive words $\vec{p}$ requires coupling the 2-adic/3-adic divisibility of $N(\vec{p})$ with Baker-type Archimedean lower bounds on $|2^b - 3^a|$.
2. **Eliminating divergent orbits ($T_{+1}^t(n) \to \infty$):** A divergent orbit would have a non-periodic parity sequence $\vec{p} \in \{0,1\}^{\mathbb{N}}$ whose 2-adic image $Q_\infty^{-1}(\vec{p}; +1)$ happens to be a positive integer $n \in \mathbb{N}^+$ (not just an arbitrary element of $\mathbb{Z}_2$, where non-convergent orbits exist trivially).

**Next probe:** Track orbits jointly in the product space $\mathbb{Z}_2 \times \mathbb{R}_{>0}$—comparing the 2-adic distance from $T_c^t(n)$ to the cycle parity tails with the Archimedean excursion $\log_2(T_c^t(n))$—to see how the $+1$ vs. $-1$ basins partition $\{0,1\}^k$ and $\mathbb{N}^+$.

---

## 5. Basin-Boundary Geometry & Reach-Even Findings (`basin_boundary.py`)

### The Exact Reach-Even Theorem & Macro-Block 1-Circuits

For any odd integer $n > 0$ under $T_{+1}$, $T_{+1}(n) + 1 = \frac{3}{2}(n + 1)$, so $v_2(T_{+1}(n) + 1) = v_2(n + 1) - 1$. Consequently, the exact number of consecutive odd steps before hitting an even integer is

$$
L_{+1}(n) = v_2(n + 1) < \infty \qquad \forall \text{ odd } n \in \mathbb{N}^+.
$$

For $T_{-1}$, $L_{-1}(n) = v_2(n - 1)$, which degenerates to $L_{-1}(1) = v_2(0) = \infty$ at $n = 1$ (trapping $1$ as a purely odd fixed point that never reaches an even step).

Writing $n + c = m \cdot 2^k$ with $m \ge 1$ odd, one full macro-block consists of $k = L_c(n)$ odd steps to $E = 3^k m - c$ followed by $r = v_2(E)$ halvings to $n' = E / 2^r$. A 1-circuit ($n' = n$) satisfies:
- For **$c = +1$**: $m(2^{k+r} - 3^k) = 2^r - 1$ (unique positive solution in $[1, 5000]$: $n = 1$ with $k=1, r=1, m=1$).
- For **$c = -1$**: $m(3^k - 2^{k+r}) = 2^r - 1$ (positive solution $n = 5$ with $k=2, r=1, m=1$, in addition to the $n=1$ trap).

### Why Unit Magnitude ($|c| = 1$) Matters Alongside the Sign ($+1$)

In Experiment 4 across odd $c \in \{-5, -3, -1, +1, +3, +5\}$ on odd $n \in [1, 10000]$:
- $c = +1$ and $c = +3$ collapse 100% of tested inputs to a single positive cycle (`{1, 2}` and `{3, 6}`; note $3 \nmid (2^b - 3^a)$ for $a \ge 1$).
- $c = +5$ immediately unlocks 6 positive cycles (`min = 1, 5, 19, 23, 187, 347`) because $|c| = 5$ cancels factors of $2^b - 3^a$ (e.g., $\gcd(5, 2^5 - 3^3) = 5$ for the 19-cycle and 23-cycle, and $\gcd(5, 2^{27} - 3^{17}) = 5$ for the 187-cycle and 347-cycle).
- Thus **both** the positive sign ($c > 0$, forcing $2^b > 3^a$) **and** unit magnitude ($|c| = 1$, preventing cancellation of $2^b - 3^a$) are required.

### Where the Pure 2-Adic Basin Wall Hits a Dead End

1. **No 2-adic clopen wall in $T_{-1}$ (Experiment 1):** Across all `32,767` odd integers in $[3, 2^{16})$, `0.00%` of odd cylinders $n \bmod 2^k$ are pure for any depth $k = 1 \dots 12$. For $k = 1 \dots 11$, `100.00%` of cylinders contain all three basins (`{1}`, `{5,7,10}`, `{17..136}`), and even at $k = 12$ (`2048` cylinders), `99.07%` still contain all three basins (`H(basin | mod 2^{12}) = 1.4840` bits vs. unconditional `1.5843` bits).
2. **Bit-flip hypercube boundary (Experiment 2):** Flipping bit $j$ ($n \oplus 2^j$) across $\{0,1\}^{15}$ under $T_{-1}$ crosses basins `55.51%` of the time at $j = 1$ and already saturates near the random-draw baseline (`66.65%`) by $j = 8$ (`67.06%`), while under $T_{+1}$ exact coalescence drops monotonically from `24.33%` ($j=1$) to `0.66%` ($j=12$).

**Takeaway & Pivot:** The three $T_{-1}$ basins are **everywhere dense** in $\mathbb{Z}_2$ rather than separated by a low-bit 2-adic wall. Pure bit-space / 2-adic cylinder geometry cannot isolate the basins by itself—motivating a pivot back to **Approach 1 (2-adic / 3-adic ergodic & Diophantine coupling)** to attack the divisibility obstruction $(2^b - 3^a) \mid N(\vec{p})$ and global measure-contraction bounds.

---

## 6. Approach 1 Synthesis: 3-Adic Syracuse Compression & Diophantine Coupling (`syracuse_3adic.py`)

### Bridging Experiment 3 to Tao's 3-Adic Space (Experiment 1)

Under the reach-even law $k = L_c(n) = v_2(n+c)$, writing $n + c = m \cdot 2^k$ ($m$ odd) sends one macro-block to $E = 3^k m - c$ and then $n' = E / 2^r$. Therefore:

$$
2^r n' + c \equiv 0 \pmod{3^k} \quad \Longleftrightarrow \quad M_c(n) \equiv -c \cdot 2^{-r} \pmod{3^k}.
$$

Verified on all `8,191` odd $n \in [3, 2^{14})$ for both $c = +1$ and $c = -1$:
- Whenever a trajectory climbs for $k$ consecutive odd steps, it **erases all higher 3-adic digits** of $n$ modulo $3^k$ and collapses $n'$ into $(\mathbb{Z}/3^k\mathbb{Z})^\times$ weighted geometrically by $2^{-r}$ (e.g., at $k \ge 3$ mod $27$, $r=1, 2, 3$ carry `50.00%`, `24.95%`, `12.50%` of the mass for $c=+1$).

### Macro-Block $L$-Circuit Collapse & the `187/5`, `347/5` Near-Misses (Experiment 2)

Grouping a cycle's parity word into $L$ macro-blocks $[(k_1, r_1), \dots, (k_L, r_L)]$ (with $a = \sum k_i$, $K_i = \sum_{j \le i} k_j$, $s_i = \sum_{j < i}(k_j + r_j)$) collapses $N(\vec{p})$ to the $L$-term sum

$$
N_{\text{macro}} = \sum_{i=1}^{L} 2^{s_i} (3^{k_i} - 2^{k_i}) 3^{a - K_i}.
$$

- For $T_{-1}$'s `17`-cycle ($a=7, b=11, D = -139$), the 11-step orbit collapses to just $L = 2$ macro-blocks `[(4, 1), (3, 3)]`, giving $N_{\text{macro}} = 2363 = 17 \times 139$.
- For $T_{+5}$ at $(a, b) = (17, 27)$, $D = 2^{27} - 3^{17} = 5{,}077{,}565 = 5 \times 1{,}015{,}513$. The `187`-cycle ($L=6$) and `347`-cycle ($L=7$) both satisfy $1{,}015{,}513 \mid N_{\text{macro}}$ while $5 \nmid N_{\text{macro}}$, so under $c = +1$ those exact parity words yield the rational near-misses $187/5$ and $347/5$—showing concretely why $|c| = 1$ (no extra factor of `5` to cancel $D$) is essential.

### Residue Obstruction Test at $\log_2 3$ Convergents (Experiment 3)

Enumerating all primitive canonical parity words at best-approximation pairs $(a, b)$:
- $(3, 5)$ ($D=+5$, `2` cycles): `0` zero hits;
- $(5, 8)$ ($D=+13$, `7` cycles): `0` zero hits;
- $(7, 11)$ ($D=-139$, `30` cycles): `1` zero hit (`17`-cycle);
- $(8, 13)$ ($D=+1631 = 7 \times 233$, `99` cycles): `0` zero hits (`p=7` hit `15/14.1`, `p=233` hit `0/0.4`);
- $(10, 16)$ ($D=+6487 = 13 \times 499$, `497` cycles): `0` zero hits (`p=13` hit `41/38.2`, `p=499` hit `0/1.0`);
- $(12, 19)$ ($D=-7153 = -23 \times 311$, `2652` cycles): `0` zero hits (`p=23` hit `117/115.3`, `p=311` hit `8/8.5`).

Prime factors with non-trivial sample size hit `0 mod p` near the random `Cycles / p` rate—confirming there is no simple local mod-$p$ ban; the obstruction to positive cycles comes from global compatibility across $D = 2^b - 3^a$ combined with Baker-type bounds forcing $D$ small only when $b$ is huge (making $N(\vec{p}) \sim \text{small} \times D$ extraordinarily rare).

### Exact Tao 3-Adic Syracuse Distribution & Reflection Symmetry (Experiment 4)

Computing the exact stationary distribution $\mu_{\text{Syr}, m}^{(c)}$ on $(\mathbb{Z}/3^m\mathbb{Z})^\times$ for $m = 1 \dots 5$:
- **Exact reflection symmetry:** $\mu_{\text{Syr}, m}^{(-1)}(x) = \mu_{\text{Syr}, m}^{(+1)}(-x \bmod 3^m)$ holds to machine precision for all $m$, so Tao's 3-adic Fourier magnitude spectrum is **identical** for $c=+1$ and $c=-1$.
- **Fourier decay:** $\max_{3 \nmid \xi} |\widehat{\mu_{\text{Syr}, m}}(\xi)|$ decays from `0.577350` ($m=1$) $\to$ `0.377924` ($m=2$) $\to$ `0.252237` ($m=3$) $\to$ `0.176999` ($m=4$) $\to$ `0.129274` ($m=5$), while $|\widehat{\mu}(3^{m-1})| = 1/\sqrt{3} = 0.577350$ remains constant.

**Core Takeaway:** Tao's 3-adic Fourier engine cannot distinguish $+1$ from $-1$ (hence cannot by itself rule out isolated cycles like $5$ or $17$—only measure-zero exceptions remain). Closing the full conjecture requires coupling **Tao's almost-all contraction** with the **Experiment 3 & 4 mechanisms**: positive sign ($c > 0 \implies 2^b > 3^a$ and $L_{+1}(n) = v_2(n+1) < \infty$) plus unit magnitude ($|c| = 1 \implies$ no factor cancellation of $2^b - 3^a$).

---

## 7. Direction 1: The Simultaneous $(2, q)$-Adic Resonance Trap (`resonance_2q_adic.py`)

### Universal $(q - 2)$ Laws and Why $q = 3$ Is Unique (Experiment 1)

For any odd multiplier $q \ge 3$ and odd offset $c$, define $T_{q,c}(n) = n/2$ (even) or $(qn+c)/2$ (odd). Since $(q-2)T_{q,c}(n) + c = q \cdot \frac{(q-2)n + c}{2}$ for odd $n$, any $(q, c)$ with $(q-2)n + c > 0$ satisfies two universal laws (verified across all `4,095` odd $n \in [3, 2^{13})$ for $q \in \{3, 5, 7\}, c \in \{+1, -1\}$):

1. **Universal Reach-Even Law:** $k = v_2\bigl((q - 2)n + c\bigr)$.
2. **Universal $(2, q)$-Adic Compression Law:** $(q - 2) 2^r n' + c \equiv 0 \pmod{q^k}$.

Yet $q = 3$ sits at a unique double threshold:
- **Integer sticky-odd fixed point:** $x^* = -c/(q-2) \in \mathbb{Z}$ **only** when $q - 2 = 1 \iff q = 3$ (vs. $\mp 1/3$ for $q=5$ and $\mp 1/5$ for $q=7$).
- **Contractive minimal macro-block:** The minimal block $(k=1, r=1)$ scales $n$ by $\sim q/4$, which is `< 1` **only** for $q = 3$ (`0.75`, giving mean `-0.8306` bits/block and `71.38%` contraction) vs. `1.25` (`+0.6437` bits/block) for $q = 5$ and `1.75` (`+1.6142` bits/block) for $q = 7$.

### CRT Derivation of `n = 27` vs. `n = 5` & Sustained Climb Phase Transition (Experiments 2 & 3)

For $q = 5, 7$, the generic $(k=1, r=1)$ block already expands, so orbits climb without needing $(2, q)$-adic alignment (`90.06%` of odd $n \in [3, 2^{16})$ exceed their starting value at $t = 20$ for $5n+1$, and `99.66%` for $7n+1$). Under $q = 3$, climbing requires hitting $k \ge 2$ resonance, and the fraction above $n$ collapses to `0.41%` at $t = 20$.

Solving the exact $(2, q)$-adic CRT condition $q^{k_1} m \equiv -c(2^{r_1} - 1) \pmod{2^{k_2 + r_1}}$ for double-climb resonance $(k_1=2, r_1=1) \to (k_2 \ge 2)$ recovers:
- **`n = 27`** (`k_2 = 5`) for $(3, +1)$, and
- **`n = 5`** (`n' = 5`, the fixed 1-circuit) for $(3, -1)$.

### Exponential Periodic-Climb Barrier Under $+1$ vs. $O(1)$ Under $-1$ (Experiment 4)

Because the sticky-odd periodic points $x_0(W_1, +1) = -5$ (for $W_1 = [(2,1)]$, $b=3$) and $x_0(W_2, +1) = -17$ (for $W_2 = [(4,1), (3,3)]$, $b=11$) lie in $\mathbb{Z}^-$, repeating any expanding cycle word $W$ of length $b$ for $T$ consecutive macro-cycles under $c = +1$ forces $n$ into a shrinking 2-adic neighborhood of $x_0 < 0$:

$$
n_{\min}^{(+1)}(W^T) = 2^{bT + 1} - |x_0|,
$$

costing $2^{3T + 1} - 5$ (`11` to `33,554,427` at $T=8$) for $W_1$ and $2^{11T + 1} - 17$ (`4079` to `17,179,869,167` at $T=3$) for $W_2$, while under $c = -1$ the exact same patterns repeat forever at $n = 5$ and $n = 17$ ($O(1)$).

### Literature Reality Check & Remaining Wall

- **What is known vs. what is open:** The 2-adic parity-vector bijection (Bernstein–Lagarias), Steiner's 1-circuit bounds, and Tao's observation that his 3-adic measure/Fourier engine does not separate $3n+1$ from $3n-1$ or rule out measure-zero exceptions are established in the literature. Packaging the **reach-even $(q-2)$ compression + CRT resonance + $|c|=1$ near-miss mechanism (`187/5`, `347/5`) + periodic exponential barrier** into a unified computational/analytic framework is sharp, **except** it still does not prove the full Collatz conjecture yet.
- **The exact remaining wall for Direction 1:** Experiment 4 proves an exponential cost $2^{bT+1} - |x_0|$ for **periodic** expanding patterns $W^T$, because $x_0(W, +1) < 0$ is fixed. A hypothetical divergent orbit could still be **aperiodic**—switching between different expanding patterns $W^{(1)}, W^{(2)}, \dots$ along a drifting 2-adic limit $x_\infty \in \mathbb{Z}_2 \setminus \mathbb{Q}$ rather than locking onto one periodic $x_0 < 0$. Blocking *aperiodic* expanding chains (or proving no positive integer sits in the measure-zero divergent set of $Q_\infty^{-1}$) remains open.

---

## 8. Aperiodic Climbing Steepness & Toy $2\lfloor\sqrt{n}\rfloor$ Contrast (`climb_steepness.py`)

### Why $n \mapsto 2\lfloor\sqrt{n}\rfloor$ Is Trivial vs. $3n+1$'s $\theta = 1$ Martingale Balance (Experiment 1)

Although $n \mapsto 2\lfloor\sqrt{n}\rfloor$ also forces every odd $n$ to an even integer, it satisfies $2\lfloor\sqrt{n}\rfloor < n$ for **every** odd $n \ge 3$ (verified on `[1, 10000]`, max steps to `1` is `14` at `n = 9216`). It cannot climb at all.

By contrast, $3n+1$ climbs by $(3/2)^k$ before each even-halving burst $2^{-r}$, sitting directly on the **Cramér–Lundberg martingale balance at $\theta = 1$**:
- Single step: $\frac{1}{2}(1/2)^1 + \frac{1}{2}(3/2)^1 = 1.0$,
- Macro-block: $\mathbb{E}[(3/2)^k] \cdot \mathbb{E}[2^{-r}] = 3 \cdot \frac{1}{3} = 1.0$.

### How Steep the Climb Curve Actually Is up to $2^{18}$ (Experiments 2–4)

- **Exact power-law tail ($\theta = 1$):** Across all `122,880` odd integers in $[2^{14}, 2^{18})$, $K \cdot P(\mu_{+1}(n)/n \ge K)$ stays nearly flat across $K = 2^2 \dots 2^{12}$ (`1.1969`, `1.2319`, `1.1281`, `1.1083`, `1.0750`, `1.1000`), confirming $P(\mu(n)/n \ge K) \propto K^{-1}$.
- **Single-pass vs. aperiodic frontier:**
  - At fixed horizon $t = b$, $\arg\max_{\text{odd } n < 2^b} T_{+1}^b(n)/n$ is strictly $n = 2^b - 1$ (verified for $b \le 12$), giving a single-pass steepness ceiling of $\log_2 3 - 1 \approx 0.5850$ bits/step ($\gamma = \log_2 \mu(n)/\log_2 n \approx 1.585$).
  - Allowing **aperiodic switching** across macro-blocks (e.g., `n = 27` reaches `4616` in `45` steps / `11` blocks, $\gamma = 2.560$; `n = 159487` reaches `8,601,188,876` in `35` steps / `4` blocks, $\gamma = 1.909$) lifts the extreme-value envelope toward Lagarias' **$\gamma \approx 2.0$** frontier ($\mu(n) \approx n^2$, matching $\max_{n < 2^b} \mu(n)/n \sim 2^b$ from the $K^{-1}$ tail).
- **Open gap:** The Cramér–Lundberg tail + empirical frontier show why aperiodic climbs up to $2^{18}$ stay inside $\mu(n) \lesssim n^{2+\varepsilon}$ (and drop back once their finite bit budget is spent), yet turning a statistical $\theta = 1$ tail into a deterministic proof that **no** exceptional integer climbs forever remains open.

---

## 9. The 2-Adic Entropy Tangent Law & Directional Bias Check (`entropy_barrier.py`)

### Exact Entropy Tangent Identity (Experiment 1)

For any $q \ge 3$ and odd-step density $\alpha = a/b \in (\log_q 2, 1]$, climbing requires net multiplier gain $(\alpha \log_2 q - 1)$ bits/step while fixing a parity prefix of density $\alpha$ consumes $(1 - H_2(\alpha))$ bits of the initial $B_0 = \log_2 n$ bit budget per step. Maximizing the surplus over $\alpha$:

$$
\max_{\alpha \in (0, 1)} \Bigl[(\alpha \log_2 q - 1) - \bigl(1 - H_2(\alpha)\bigr)\Bigr] = \log_2\!\left(\frac{q + 1}{4}\right),
\qquad \text{attained at } \alpha_q^* = \frac{q}{q + 1}.
$$

- **$q = 3$ ($\alpha_3^* = 3/4$):** the gap is **identically `0.0000`** (exact tangent!). At $\alpha = 3/4$, `gain/step = burn/step = 0.1887` bits/step, giving asymptotic duration $b_{\max}/B_0 = 5.2988$ and asymptotic excursion cap $\gamma_{\text{cap}} = 2.0000$—recovering the $\mu(n) \sim n^2$ envelope directly from 2-adic Shannon entropy.
- **$q = 5$ ($\alpha_5^* = 5/6$):** entropy surplus $= +\log_2(3/2) \approx +0.5850$ bits/step.
- **$q = 7$ ($\alpha_7^* = 7/8$):** entropy surplus $= +1.0000$ bits/step.

### Testing $Q_b^{-1}(\vec{p}; +1)$ vs. $Q_b^{-1}(\vec{p}; -1)$ on Expanding Words (Experiment 2)

Across both high-density expanding words ($a \ge \lceil 0.75 b \rceil$, up to $b = 18$) and all expanding words ($a > b \log_3 2$, up to $b = 16$):
- `Mean(x+/2^b)` stays centered at `0.50` (`0.4954`–`0.5201`), and counts in $[1, 2^{b/2})$ match uniform expectation (`Small+` $\approx$ `Small-` $\approx$ `ExpUnif`).
- **Falsification result:** There is **no** broad $+1$ repulsion across the bulk of expanding parity words; $Q_b^{-1}$ mixes uniformly over $[1, 2^b)$. The $+1$ vs. $-1$ difference lives strictly at the low-end cycle boundary (`min+ = 27` vs. `min- = 1`, `5`, `17`) and in finite-bit exhaustion.

### Ascent & Crash Anatomy and Shell Scaling (Experiments 3 & 4)

- **`n = 159487`** (`17.28` bits) climbs in just `4` macro-blocks (`(8,1), (3,1), (13,1), (8,2)`) to `8,601,188,876` (`33.00` bits), then immediately crashes in `3` blocks (`(2,3), (1,5), (1,3)`) down to `25.34` bits.
- **`n = 27`** (`4.75` bits) climbs across `11` macro-blocks (`45` steps) to `4616` (`12.17` bits) before crashing via `(1,3)`.
- Across dyadic shells $b = 8 \dots 18$, counts of climbers exceeding $2^{b/2}$ (`+1: 142`, `-1: 173`, expected `140.8` at $b=18$) and $2^{3b/4}$ (`+1: 3`, `-1: 4`, expected `6.2` at $b=18$) track the same $\theta = 1$ / entropy envelope for both $+1$ and $-1$.
