# Stage 228: The Second Zero and the Scale Lemma, Ported to Collatz

**Neither the Collatz conjecture nor Erdős's ternary conjecture is proved here.**
Lab: [`stage228_collatz_port_lab.py`](stage228_collatz_port_lab.py), pure Python, `exit 0`, `total_errors=0`, 37 checks, about 5 s. It imports helpers from the Stage 226 and Stage 227 labs. No Lean this stage.

Notation: $T(x) = x/2$ for even $x$ and $(3x+1)/2$ for odd $x$, on $\mathbb{Z}_2$. An itinerary $v$ of length $b$ has $a$ odd steps at positions $s_0 < \dots < s_{a-1}$, $D = 2^b - 3^a$, and $W_v(2) = \sum_j 3^{a-1-j}2^{s_j}$; the rational cycle point is $x = W_v(2)/D$. Siblings: $3x-1$, $3x+5$, $5x+1$.

## 0. Verdicts

| Port | Result | G1 | G2 | G3 |
|---|---|---|---|---|
| F1: second zero on $\mathrm{Sol}_2$, applied to the Collatz map | a complete dictionary (§1, §2), every entry classical or immediate. The kernel $\{0, \tau_+, \tau_-\}$ of tripling says only that cycle denominators are prime to 3 | partial: proved statements, none excludes a cycle | **fails, by a proved symmetry**: negation is an automorphism of $\mathrm{Sol}_2$ that conjugates $3x+1$ to $3x-1$ (§2) | holds for every period but excludes nothing |
| F1: where the Stage 223 mechanism does port | to the lock where **tripling makes no carry** (binary words with no two adjacent ones): exclusion lemma with one exceptional family, vacua, depth bound (§3). That is Erdős's problem with 2 and 3 exchanged, not Collatz | passes for that problem | new sibling: $3^n$ has no two adjacent binary ones only for $n = 0, 2, 4$ ($n \le 4000$) | fails |
| F2: scale lemma on $W_v(t)$ around $t = 2$ in $\mathbb{C}_p$ | **empty** (§4): for $p \ge 5$ the points $0, 1, -1$ are at depth 0 from 2, and the root-of-unity probe has depth $t_p = 1$, where the lemma is the congruence $W_v(\omega) \equiv W_v(2)$ | fails: tautology | fails: one polynomial serves $3x+1$, $3x-1$, $3x+5$ | fails |

Both ports land on a wall: F1 on the sign (an Archimedean input), F2 on W4.

**A factorization to keep straight.** For the $3x+5$ cycles through 187 and 347, $2^{27} - 3^{17} = 5 \cdot 71 \cdot 14303$; the cofactor $1015513 = 71 \cdot 14303$ is not prime.

## 1. The dictionary

**Solenoid.** $\mathrm{Sol}_2 = (\mathbb{R} \times \mathbb{Z}_2)/\{(m, -m)\}$. A point is a two-sided binary word, with 2-adic part $y$ and real part $\xi \in [0,1]$; multiplication by 2 is the shift. Tripling is onto and three-to-one with kernel
$$K = \{0, \tau_+, \tau_-\}, \qquad \tau_+ = (\tfrac13, -\tfrac13) = \dots 10101.01010\dots, \quad \tau_- = 2\tau_+ = (\tfrac23, -\tfrac23).$$
Multiplication by 5 has the five torsion points of order dividing 5 as kernel (E-F1a).

**Sectors.** A rational $x$ with odd denominator sits in the fibre $\xi = 0$. Its left tail is periodic; call $\lambda(x) = -x \bmod 1$ its **vacuum class**, a torsion point of $\mathrm{Sol}_2$. Positive integers have left tail $\bar 0$, negative integers left tail $\bar 1$, and both have class 0.

**Proposition 1 (the map is linear on vacua).** $\lambda(T(x)) = 3^{d}\lambda(x)/2$, where $d$ is the parity of $x$ and division by 2 is taken in the group of odd-denominator rationals modulo 1. The same holds for $3x-1$, $3x+5$ and, with 5 in place of 3, for $5x+1$.
*Proof.* The added constant is an integer, which is 0 modulo 1. ∎ (E-F1b: 11,132 cases.)

Consequences, all classical:

- A cycle with $a$ odd steps in $b$ has $(2^b - 3^a)\lambda = 0$: its denominator divides $D$ and is prime to 6 (Lagarias 1990). E-F1c: all 2,537 primitive itineraries of period $\le 14$; 135 distinct vacuum orders, the smallest being 1, 5, 7, 11, 13.
- **Where the second zeros act.** A point with $3^k$ in its denominator loses one factor 3 at each odd step and none at an even step (E-F1b, 810 points). So the 3-power torsion is transient: $\tau_+$ and $\tau_-$ are never the vacuum of a cycle, and $T(-\tfrac13) = 0$, $T(\tfrac13) = 1$. The backward tree of an integer lives in $\mathbb{Z}[\tfrac13]$, where every point has two preimages; nothing cuts it.
- **Siblings are sectors.** $3x+c$ on integers prime to $c$ is $3x+1$ on the sector whose vacuum has order $c$. The cycles of $3x+5$ through 1, 19, 23, 187, 347 are cycles of $3x+1$ through fifths, with $(a,b) = (1,3), (3,5), (3,5), (17,27), (17,27)$ (E-F1e).

**The lifted map.** $\hat T(u) = u/2$ or $(3u+1)/2$ according to the digit of $u$ at position 0. It is $T$ on the fibre $\xi = 0$ and Collatz with the parity of $\lfloor x \rfloor$ on the real line (E-F1f).

**Proposition 2 (periodic points of $\hat T$).** A periodic point with itinerary $v$ is $x_v + t$ with $x_v = W_v(2)/D$ and $t$ a torsion point with $Dt = 0$, such that no translate along the orbit changes the digit at position 0. If $D > 0$ then $t = 0$.
*Proof.* The cycle equation $D u = W_v(2)$ is linear in the group, so its solutions are $x_v + t$. Write $t = (j/|D|, -j/|D|)$; the digit condition forces every $j_i$ even, and the real part evolves by $j \mapsto j/2$ or $j \mapsto 3j/2 - |D|c$ with $c \in \{0,1\}$. Around the cycle, $j_0 D = -2^b |D| C$ with $C \ge 0$, so $j_0 \le 0$ when $D > 0$. ∎

E-F1f: the integer recursion matches brute force for every itinerary of length $\le 6$; for $b \le 9$ there is no such point over $D > 0$ and 378 over $D < 0$. The first is over the fixed point $-1$ with itinerary $(1,1,1)$: $t = j/19$, $j \in \{8, 12, 18\}$, an orbit of $z \mapsto 3z/2$ on the torsion of order 19. With the ceiling convention the roles of $D > 0$ and $D < 0$ exchange, so this asymmetry is a choice of fundamental domain.

## 2. Why F1 cannot separate $3x+1$ from $3x-1$ (proved)

**Proposition 3.** Negation $u \mapsto -u$ is a continuous automorphism of $\mathrm{Sol}_2$. On words it is the bit complement. It fixes $0$, exchanges $\tau_+$ and $\tau_-$, preserves the fibre $\xi = 0$, the real line, the torsion subgroup and the shift, and
$$-T_{3x+1}(-x) = T_{3x-1}(x).$$
(E-F1d: 2,783 rationals; 396 words; the cycles through $-1, -5, -17$ map to the cycles of $3x-1$ through $1, 5, 17$.)

So any statement built from the group structure of $\mathrm{Sol}_2$, the shift, the kernel $K$ and words up to complement holds for $3x+1$ on positive integers exactly when it holds for $3x+1$ on negative integers, where there are three cycles. A proof needs the cone $x > 0$, which is the order of the real line and not part of that structure. In Stage 223 the sectors of Erdős's problem were different torsion points; here the two sectors that matter, $\bar 0 \mid \bar 0$ and $\bar 1 \mid \bar 0$, are the same torsion point 0.

## 3. Where the mechanism does port: the carry-free lock of tripling

In Stage 223 the lock $\{0,1\}^{\mathbb{Z}}$ in base 3 is the set where doubling makes no carry. The mirror object in base 2 is
$$G = \{\text{two-sided binary words with no two adjacent ones}\},$$
the set where tripling makes no carry ($3u = u + 2u$ digit by digit). It is shift-invariant and contains $K$. It is not invariant under complement and not invariant under $T$.

**Lemma 4 (exclusion, with walls).** Let $c \in G$ and $\tau \in \{\tau_+, \tau_-\}$ with $c + \tau \in G$. Then either $c \in K$, or $3c = -2^m$ for some $m \in \mathbb{Z}$, and $\{c, c+\tau\}$ is the pair
$$h_m = -\tfrac{2^m}{3} = \dots 0101\,|\,\bar 0, \qquad h_m + 2^m\tau_+ = \dots 1010\,0\,0101\dots \ \text{(a phase slip)}.$$
*Proof.* For $c \in G$ the word of $3c$ is $c \vee 2c$: every finite run of ones has even length, and $c$ is read back from it uniquely unless the run is bi-infinite, which gives $c \in \{\tau_+, \tau_-\}$ and the point 0. Two different words are the same point only as $\dots x\,0\,\bar 1 = \dots x\,1\,\bar 0$. In the second word the run through the new 1 has even length $\ell$, so in the first the run above the 0 has odd length $\ell - 1$, unless $\ell$ is infinite. Then the point is $-2^m$, and its two words decode to $h_m$ and the phase slip. ∎

E-F1g: 987 words with tails among the three vacua and a core of width 10; the only exceptions are 23 wall pairs.

**Theorem 5 (vacua).** A torsion point of order $3^k$ lies in $G$ iff $k \le 1$.
*Proof.* 2 is a primitive root modulo $3^k$, so the shift orbit of $a/3^k$ contains a fraction in $[\tfrac34, 1)$, whose expansion begins $0.11$. For $k = 1$ the orbit is $\{\tfrac13, \tfrac23\}$. ∎ (E-F1g: $k \le 6$.)

**Corollary 6 (depth bound).** A point of $G$ with coordinates in $\mathbb{Z}[\tfrac13]$ has both tails among $\bar 0$, $\overline{01}$, $\overline{10}$, and its value lies in $\tfrac13\mathbb{Z}$. If the value is $\pm 3^n 2^a$ then $n \ge -1$. The backward tree of thirdings is cut at depth 1, by $2^2 - 3 = 1$; in Stage 223 the tree of halvings was cut at depth 3, by $3^2 - 2^3 = 1$.

**Census (E-F1g, $n \le 4000$).**

- Sector $\bar 0 \mid \bar 0$: $3^n \in G$ only for $n = 0, 2, 4$ ($1$, $9 = 1001_2$, $81 = 1010001_2$).
- Sector $\tau_+ \mid \tau_+$: $\tau_+ + N \in G$ with $N = \pm 3^n 2^a$ only for $N = -1, -3, -81$, that is $n = 0, 1, 4$ with the sign $-$. For $n = 0, 4$ the word is $\tau_+$ with ones removed, because $1$ and $81 = 1 + 16 + 64$ have base-4 digits in $\{0,1\}$ (no other $3^n$ does); $-3$ is a different word, $\dots 0101\,0010$.

This is a sibling of Erdős's problem that the port supplies: three solutions in each sector ($n = 0, 2, 4$ and $n = 0, 1, 4$), the shape of $2^n \in C$ ($n = 0, 2, 8$), with exclusion, vacua and a depth bound proved, and both sectors open beyond the range searched. A short search found no prior statement of it; "not found" is weaker than "new".

**Why it is not Collatz.** $G$ is the lock of the map $u \mapsto 3u$. The Collatz odd step is $u \mapsto (3u+1)/2$ on points that are rarely in $G$ ($27 = 11011_2$), and $G$ is not $T$-invariant. For $T$ on $\mathbb{Z}_2$ the three thirds of a point differ in their real part, so at most one lies in the fibre: the exclusion lemma for Collatz is trivial, and holds identically for $3x-1$, $3x+5$ and (with 5) $5x+1$.

## 4. F2: the scale lemma on the cycle polynomial

$W_v(t) = \sum_j (t+1)^{a-1-j} t^{s_j}$. Facts (E-F2a, 4,095 itineraries with $s_0 = 0$): degree $s_{a-1}$; leading coefficient equal to the length of the last run of consecutive odd steps (so $W_v$ is not monic in general); $W_v(0) = 1$, $W_v(-1) = (-1)^{s_{a-1}}$, $W_v(1) = 2^a - 1$. For $5x+1$ the lifts $5 = t+3 = 2t+1 = t^2+1$ give three different polynomials with the same value at 2: the roots depend on the lift, the integer $W_v(2)$ does not.

**Proposition 7 (the three small values see only 2 and 3).** For $p \ge 5$, $v_p(2 - t_1) = 0$ for $t_1 \in \{0, 1, -1\}$, since $2 - t_1 \in \{2, 1, 3\}$. The probe lemma of Stage 227 at depth 0 is empty. At $p = 2$ (probe 0, depth 1) and $p = 3$ (probe $-1$, depth 1) it says $\gcd(W_v(2), 6) = 1$. (E-F2c.)

**Proposition 8 (the root-of-unity probe sees only the residue).** Let $p \ge 5$ and $\omega(2) \in \mathbb{Z}_p$. Its depth is $t_p = v_p(2^{p-1}-1)$, which is 1 for every prime below 20,000 except the Wieferich primes 1093 and 3511. At depth 1 the probe lemma reads: if $W_v$ has a root in the residue disc of 2 then $p \mid W_v(\omega)$. That is $p \mid W_v(2)$, since $\omega \equiv 2$. (E-F2c: 20,475 cases, five primes.)

The Archimedean side is also weak: $|1 + \zeta|$ reaches 2, so $|W_v(\zeta_e)|$ grows exponentially in $a$; the measured mean of $\log_p|N W_v(\zeta_e)|/a$ at $b = 12$ is between 0.12 ($p = 7$) and 0.62 ($p = 11$). With both 2 and 3 sent to roots of unity the values are at most $a$, but the field degree is $\varphi(\mathrm{lcm}(\mathrm{ord}_p 2, \mathrm{ord}_p 3))$: at $p = 139$ it is 44, and the bound $7^{44}$ against 139 is empty. It bites only when that degree is tiny: for $5x+1$ at $p = 3$, $2 \equiv 5 \equiv -1$ and $3 \mid W_v$ iff $\sum_j (-1)^{j+s_j} \equiv 0 \pmod 3$; both real cycles (13 and 17) have all gaps between odd steps odd.

**Depth against breadth.** Erdős asks for depth $n \approx 1.585 D$ at one prime, and concentration is a statement about depth. A cycle asks for depth $v_p(D)$, usually 1, at every prime of $D$ at once. On the real cycles (E-F2b):

| cycle | $(a, b)$ | $p$ | $v_p(D)$ | $v_p(W_v(2))$ | roots of $W_v$ in the residue disc of 2 |
|---|---|---|---|---|---|
| $-17$ ($3x-1$: 17) | $(7, 11)$ | 139 | 1 | 1 | one, at depth 1 |
| 187 and 347 of $3x+5$ | $(17, 27)$ | 71 | 1 | 1 | one, at depth 1 |
| | | 14303 | 1 | 1 | one, at depth 1 |
| | | 5 | 1 | 0 | none (the factor 5 is $c$) |

"One simple root near 2" is the statement $p \,\|\, W_v(2)$.

**Residues (W4).** Over primitive necklaces with $b \le 16$ and the largest prime $p \mid D$ (12 pairs $(a,b)$), the number of necklaces with $p \mid W_v(2)$ is 20 against 24.3 expected ($z = -0.87$). A first count without the primitivity condition gave a ratio of 1.49; the excess was the repeated itineraries $u^k$, for which $D \mid W$ automatically.

## 5. Closed

- **Group-theoretic or word-symmetric statements on $\mathrm{Sol}_2$ as cycle exclusions:** negation conjugates $3x+1$ to $3x-1$ (Proposition 3).
- **The kernel of tripling as a constraint on Collatz cycles:** it gives $\gcd(\text{denominator}, 3) = 1$ and nothing else (Proposition 1).
- **Periodic points of the lifted map off the 2-adic fibre:** classified (Proposition 2); they are torsion decorations of negative cycles and depend on the fundamental domain.
- **The scale lemma on $W_v(t)$ with probes $0, \pm 1$ or $\omega(2)$:** empty or the congruence (Propositions 7, 8).
- **Root concentration for cycles:** a cycle needs one unit of valuation at each prime of $D$; concentration speaks about many units at one prime.

## 6. What is left

1. The sign. Every F1 statement is blind to it. An object on which $x > 0$ is algebraic (a cone, a height, a positivity of a pairing) is what the port lacks.
2. Breadth. $D \mid W_v(2)$ is a condition at all primes of $D$ together; the only tool that sums over primes is the product formula, which gives the size bound $x \ge 1$ and then Baker (W3).
3. The dual lock of §3 is an honest test bed with three solutions and its own accident ($81$), should a carry argument for §7.1 of Stage 227 appear.

## Sources

- [Lagarias, *The set of rational cycles for the 3x+1 problem*, Acta Arith. 56 (1990)](https://eudml.org/doc/206298): denominators of rational cycles.
- [Bernstein, Lagarias, *The 3x+1 conjugacy map*](https://dept.math.lsa.umich.edu/~lagarias/doc/bernstein.pdf): $T$ on $\mathbb{Z}_2$ as a shift; solenoidal maps.
- [Rozier, *Parity sequences of the 3x+1 map on the 2-adic integers and Euclidean embedding*](https://arxiv.org/pdf/1805.00133v6): 2-adic cycles of every period.
- [*The real 3x+1 problem*, arXiv math/0410481](https://arxiv.org/pdf/math/0410481): Collatz on the real line.
- [Dimitrov, Howe, *Powers of 3 with few nonzero bits and a conjecture of Erdős*](https://arxiv.org/pdf/2105.06440): binary expansions of $3^n$; it does not treat the no-adjacent-ones condition.
- Kari's *Cellular automata, the Collatz conjecture and powers of 3/2* treats the coupling of the 2-adic map with multiplication by $3/2$; I cite it from memory, the search did not return it.
