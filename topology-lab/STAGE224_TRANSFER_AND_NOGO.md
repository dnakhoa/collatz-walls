# Stage 224: The Sector Transfer, and No Third Local Symmetry

**Neither the Collatz conjecture nor Erdős's ternary conjecture is proved here.**
Lab: [`stage224_local_symmetry_nogo_lab.py`](stage224_local_symmetry_nogo_lab.py), pure Python, `exit 0`, `total_errors=0`, 26 checks, about 8 s. No Lean this stage.

This stage runs three ideas against the gates G1 (not a tautology), G2 (siblings), G3 (every $n$). Notation is that of [Stage 223](STAGE223_SECOND_ZERO.md): $\hat\Sigma = \{0,1\}^{\mathbb{Z}}$, $S$ = shift = multiplication by 3, $\tau = \dots111.111\dots$.

## 0. Verdicts

| Idea | G1 | G2 | G3 | Verdict |
|---|---|---|---|---|
| A1 as posed: $u + Su = (u \vee Su) + (u \wedge Su)$ on a power of two | fails: holds for every $u \in \hat\Sigma$ | fails: holds unchanged in base 5 with digits $\{0,1,2\}$ | — | dead |
| A1 on the alternating sector: transfer $d = u + Su - \tau$ (§1) | **passes, partially**: a proved bijection | **passes**: accounts for $n = 0, 1, 6$ exactly; exists only because $3 + 1 = 2^2$ | fails | kept; it is a reduction, not a bound |
| A2: local rules acting on charge (§2) | no-go proved for every window, not only radius $\le 2$ | — | — | dead |
| B: plaquette or holonomy obstruction on the sheet (§3) | no-go proved: every 0/1 row occurs in a valid sheet | — | — | dead |

## 1. A1

**As posed.** For digits in $\{0,1\}$, $\max + \min = $ sum, so the identity holds digit by digit for all $u, v \in \hat\Sigma$ (E1: all 16,384 words of length 14; base 5 with digits $\{0,1,2\}$: all 59,049 pairs). The pair map $(a,b) \mapsto (a \vee b, a \wedge b)$ is the identity after one step because $b \le a$ digitwise. The complement swaps $\vee$ and $\wedge$ (De Morgan), so coupling with $\tau$ returns the same identity. $v_2(\mathrm{val}\, a) = v_2(\mathrm{val}\, b)$ follows from $a + b = 2^{n+2}$ alone. Neither half has a charge rule: $(\mathrm{val}\,u, \mathrm{val}(u \wedge Su)) \bmod 8$ takes all 64 values, and §2 gives $g = 1$ for both.

**On the alternating sector the same identity is a change of coordinates.**

**Theorem 1 (transfer).** Let $u \in \hat\Sigma$ have alternating tails on both sides. Put
$$d = u + Su - \tau, \qquad d_j = u_j + u_{j-1} - 1 \in \{-1, 0, 1\}.$$
Then $d$ is finitely supported, $\mathrm{val}(d) = 4\,\mathrm{val}(u)$, and $d$ obeys the **parity grammar $G$**: two consecutive nonzero digits of equal sign are separated by an even number of zeros, of opposite sign by an odd number. Conversely every nonzero finitely supported $d \in G$ comes from exactly one such $u$; $d = 0$ comes from the two vacua.

*Proof.* In a tail $u_j + u_{j-1} = 1$, so $d$ has finite support; $\mathrm{val}(\tau) = 0$. Read $u_j = 1 + d_j - u_{j-1}$ upward: $d_j = 0$ flips the state, $d_j = +1$ needs $u_{j-1} = 1$ and keeps it, $d_j = -1$ needs $u_{j-1} = 0$ and keeps it. Between two nonzero digits the state flips once per zero, which is $G$. The state below the lowest nonzero digit is forced by its sign. ∎ (E6: all 4,096 cores of length 12; $G$ has exactly $2^{12} - 1$ words of length 11.)

A finitely supported word over $\{-1,0,1\}$ is the balanced ternary expansion of its value, and that expansion is unique. So:

**Corollary 2.** There is an alternating-sector soliton of charge $2^n$ iff the balanced ternary expansion of $2^{n+2}$ obeys $G$. For $m \le 6000$ this holds for $m \in \{0, 2, 3, 8\}$, i.e. $n \in \{-2, 0, 1, 6\}$: the Stage 223 census of that sector (the wall of charge $\tfrac14$ and the cores $1, 2, 64$), now from a different computation.

| $m$ | balanced ternary of $2^m$ | source |
|---|---|---|
| 0 | `1` | classical solution $1$ |
| 2 | `11` | classical solution $4$ |
| 3 | `10T` | $9 - 1 = 8$ |
| 8 | `100111` | classical solution $256$; the gap `00` is even |

**Corollary 3.** A classical solution whose zero gaps are all even is an alternating solution at $n = m - 2$, and an alternating soliton without `00` is exactly that. So the `00`-free part of the alternating conjecture follows from Erdős's conjecture; the only extra member, charge 2, is the Catalan identity $9 - 8 = 1$.

**Uniform statement.** Both open sectors now read: *the balanced ternary expansion of $2^m$ lies in a regular language of entropy $\log 2$ only for $m \le 8$*: the language $\{0,1\}^*$ for Erdős, $G$ for the alternating sector.

**Siblings.** The transfer multiplies charge by $1 + 3 = 4$. That is a power of the base charge only for 2; for $5^m$ and $7^m$, and in base 5 where $1 + 5 = 6$, the sector does not map to itself. The grammar statement alone behaves like the random model: $5^m$ obeys $G$ for $m \in \{0, 4\}$ ($625 = $ `10TT011`), $7^m$ for $m = 0$ ($m \le 2000$).

## 2. A2: local rules

A local rule of window $w$ is $F(u)_i = f(u_i, \dots, u_{i+w-1})$ with $f(0,\dots,0) = 0$. Write $f = \sum_T c_T \prod_{t \in T} x_t$ with integer coefficients, and for each translation class of sets with $|T| \ge 2$ put $C_{[T]} = \sum_k c_{T+k}\, 3^{-k}$.

**Theorem 4 (rigidity; any map, no locality).** If $F$ maps finitely supported 0/1 words to 0/1 words and $\mathrm{val}\,F(u) = p\,\mathrm{val}(u) + t$ for all $u$, then $t = 0$ and $F$ is a shift or zero.

*Proof.* $u = 0$ gives $t \in C$; $u = 3^k$ with $k$ large gives $p \in C \cdot 3^{\mathbb{Z}}$. If $p$ has two ones at distance $d$ then $p(1 + 3^d)$ has a digit 2, and ternary expansions are unique. So $p$ is a power of 3 or zero, and then a one of $u$ placed on a one of $t$ gives a 2. ∎ (E3.) On the whole solenoid the complement is the one further case.

**Theorem 5 (congruential rules).** Let $M > 1$ be prime to 3. If $\mathrm{val}\,F(u) \bmod M$ depends only on $\mathrm{val}(u) \bmod M$, then $\mathrm{val}\,F(u) \equiv p\,\mathrm{val}(u)$ with $p = \mathrm{val}\,F(e_0)$, and this holds iff $M$ divides every $C_{[T]}$.

*Proof.* Two words placed far apart, at a distance that is a multiple of the order of 3 modulo $M$, are mapped independently, so the dependence is additive, hence multiplication by $p$. The defect is $\sum_{[T]} C_{[T]} N_T(u)$ with $N_T(u) = \sum_i 3^i \prod_{t \in T} u_{i+t}$; evaluating on the indicator of $T$ and inducting on $|T|$ gives each $C_{[T]} \equiv 0$. ∎

So each rule has one number $g(F)$, the 3-free part of the gcd of the $C_{[T]}$, and its charge rules are exactly the moduli dividing $g(F)$. $g = 0$ means exact, and Theorem 4 makes that a shift.

| window | rules | $g = 0$ | $g = 1$ | $g = 2$ | $g = 4$ |
|---|---|---|---|---|---|
| 3 (radius 1) | all 128 | 4 (zero, 3 shifts) | 112 | 10 | 2 |
| 4 | all 32,768 | 5 (zero, 4 shifts) | 32,512 | 233 | 18 |
| 5 (radius 2) | 20,000 random | 0 | 20,000 | 0 | 0 |

The formula agrees with brute force on every rule tested (128, 400, 200), and for window 3 the weak form "a function of $\mathrm{val} \bmod M$" holds iff $M \mid g$ for $M \in \{2,4,8,5,13\}$. Only the zero rule and the shifts make $v_2(\mathrm{val}\,F)$ a function of $v_2(\mathrm{val})$ (window 3, length $\le 12$).

**Blindness of a fixed modulus.** $C_L$ is onto $\mathbb{Z}/M$ for small $L$ (E4: $L = 8$ suffices for $M = 64$ and $M = 80$). So whatever a rule modulo $M$ says about $u = 2^n$ it also says about some $u' \in C_L$ with $u' \equiv 2^n$, which exists. A rule can only see $2^n$ if its modulus grows with $n$, which forces $g = 0$.

**On subshifts.** An exact rule on a subshift containing all sparse words is multiplication by a 0/1 pattern $\pi$ wherever the product stays in $\hat\Sigma$: on `11`-free words, $\pi = 4$ (E3: $4u \in C$ iff $u$ is `11`-free). It sends solutions to solutions upward and gives no descent.

This is the charge analogue of the theory of additive conserved quantities of cellular automata (Hattori–Takesue; Boccara–Fukś for number conservation). The windows-3-to-5 table is a check; the theorems cover every window.

## 3. B: the sheet as a tiling

Each plaquette carries one base-6 digit $v = 2a + c = 3c' + a'$: digit $a$ and incoming carry $c$ below, digit $a'$ and outgoing carry $c'$ above. This is a bijection of six states (E5), and the sheet of $2^n$ obeys it for $n \le 200$.

**Proposition 6 (no local obstruction).** Every 0/1 word, of any width including infinite, is a row of a valid sheet, with valid patches of every height below it.

*Proof.* Above: the doubling orbit of the word. Below: halving, most significant digit first, with either incoming remainder in each row; the halving step is the tile read backwards. ∎ (E5: all 256 rows of width 8, all $2^6$ patches of height 6 beneath each.) The row $(a,c) \equiv (1,0)$ is an infinite 0/1 row with tile image $(2,0)$.

So any conservation law, plaquette invariant or holonomy defined by the local rule holds on sheets that contain 0/1 rows of every width. What singles out $2^n$ is the seed row $\dots0001$ at distance $n$ below, a two-boundary condition that no local law sees. The same proof holds on every sibling sheet.

## 4. Closed by this stage

1. The split identity as a constraint on $2^n$ in the classical sector.
2. Iterating the lattice pair map; coupling it with the complement; 2-adic valuations of its halves.
3. Any local rule of any window, and any map at all, acting on charge by an affine rule: shifts only.
4. Any local rule with a charge rule modulo a fixed $M$: classified by $g(F)$, and blind.
5. Local plaquette, conservation or holonomy obstructions on the $(2,3)$ sheet.

## 5. What is left

Both open sectors are the statement that the balanced ternary expansion of $2^m$ leaves a regular language of entropy $\log 2$. The transfer relates two such languages by a 2-block map. The no-go results say that the next object cannot be local with a bounded modulus and cannot be a local law of the sheet; it has to use the seed, that is, the distance $n$ itself.

## Sources

- T. Hattori, S. Takesue, *Additive conserved quantities in discrete-time lattice dynamical systems*, Physica D 49 (1991)
- N. Boccara, H. Fukś, *Number-conserving cellular automaton rules*, [arXiv:adap-org/9905004](https://arxiv.org/abs/adap-org/9905004)
- J. C. Lagarias, *Ternary expansions of powers of 2*, [arXiv:math/0512006](https://arxiv.org/abs/math/0512006)
