# Stage 223: The Second Zero — Vacua and Solitons of the Ternary Lock on the Solenoid

**Neither the Collatz conjecture nor Erdős's ternary conjecture is proved here.**
Lab: [`stage223_solenoid_soliton_lab.py`](stage223_solenoid_soliton_lab.py), pure Python, `exit 0`, `total_errors=0`, about 10 s. No Lean this stage.

Stage 222 ended on one sentence: every tool so far averages, and the integers are a set of measure zero in the average. This stage changes the object instead of the estimate. It completes the problem to a space where doubling has **two** zeros, solves the completed problem wherever a point has a period, and shows that Erdős's conjecture is exactly the part with no period.

## 0. What is new, what is not

| Item | Status |
|---|---|
| Sheet $q(n,m) = \lfloor 2^n/3^m \rfloor$, carry form, Kummer form (§1) | classical; the Kummer form is where Erdős's question came from (Lagarias, arXiv:math/0512006) |
| Dyadic rationals with ternary digits in $\{0,1\}$ are $0, \tfrac12, \tfrac18, \tfrac38$ (§3) | prior work for the real Cantor set (quoted by Wall 1990 in the form "$\tfrac14, \tfrac34$ are the only dyadic rationals in the Cantor set"); the two-line proof through $\tau$ is given here |
| Solenoid completion, exclusion lemma, tail theorem, depth bound, census (§2, §4, §5) | not found in a short search of the literature and the repo (0 hits for solenoid, homoclinic, dyadic rational in `topology-lab/*.md`); "not found" is weaker than "new" |

## 1. The sheet (classical, verified in E1)

Put $q(n,m) = \lfloor 2^n/3^m \rfloor$. Then for $n \le 300$, zero failures:

- $q \bmod 3$ is ternary digit $m$ of $2^n$;
- $q(n+1,m) - 2q(n,m) \in \{0,1\}$ is the carry into position $m$ when $2^n$ is doubled, and equals binary digit $n+1$ of $3^{-m}$;
- $q \bmod 6$ is base-6 digit $m$ of $2^{n+m}$, so the ternary digits of $2^n$ are read along a $45°$ line of the base-6 doubling automaton;
- $2^n \in C$ iff doubling $2^n$ makes no carry iff $3 \nmid \binom{2^{n+1}}{2^n}$ (Kummer).

So Erdős's conjecture says: the table of binary expansions of $3^{-1}, 3^{-2}, 3^{-3}, \dots$ has no all-zero column after column 9.

## 2. The completion: a number system where doubling has a second zero

**Solenoid.** $\mathrm{Sol} = (\mathbb{R} \times \mathbb{Z}_3)/\{(m,-m) : m \in \mathbb{Z}\}$. A point is a two-sided ternary word $\dots z_2 z_1 z_0 \,.\, s_1 s_2 \dots$ with 3-adic part $z$ and real part $s \in [0,1]$. Multiplication by 3 is the shift. On rational points $\mathrm{val}(s,z) = s + z$ is well defined. An integer is a word with zeros on both sides.

**The second zero.** Doubling is onto and two-to-one. Its kernel is $\{0, \tau\}$ with
$$\tau = (\tfrac12, -\tfrac12) = \dots 1111.1111\dots, \qquad 2\tau = 0, \quad \tau \ne 0 .$$
This is the same string of ones that Stage 222 met as the fixed point $-\tfrac12$ of $k \mapsto 4^k$. Every point has two halves, and they differ by $\tau$.

**The lock.** $\hat\Sigma = \{0,1\}^{\mathbb{Z}}$, the words without the digit 2. It is invariant under the shift and under the complement $u \mapsto \tau - u$ (swap 0 and 1), which sends $\mathrm{val}$ to $-\mathrm{val}$.

**Lemma 1 (exclusion).** If $c$ and $c + \tau$ both lie in $\hat\Sigma$ then $c \in \{0, \tau\}$. So of the two halves of a point at most one has digits in $\{0,1\}$, except for the halves $0, \tau$ of $0$.

*Proof.* Let $c = (s,z)$. If $s < \tfrac12$, adding $0.111\dots$ makes no carry and turns each digit $s_i$ into $s_i + 1 \le 1$, so $s = 0$; then $z + (\dots 111)$ has digits $z_i + 1 \le 1$, so $z = 0$. If $s = \tfrac12$ the real part becomes $0$ with a carry, and $z + \dots 1112$ has digits in $\{0,1\}$ only for $z = \dots 111$. ∎ (E2: exhaustive on periodic words of period $\le 14$.)

## 3. Vacua: the periodic part is solved

Torsion points are the shift-periodic words. Those of order $2^j$ are $(a/2^j, -a/2^j)$.

**Theorem 2 (vacua).** A point of 2-power order lies in $\hat\Sigma$ iff it is $0$, $\tau$, or one of the two points of order 8, $(01)^{\mathbb{Z}} = (\tfrac18, -\tfrac18)$ and $(10)^{\mathbb{Z}} = (\tfrac38, -\tfrac38)$.

*Proof.* Let $u \in \hat\Sigma$ have order $2^j$. For $j \ge 4$, $v_2(3^{2^m} - 1) = m + 2$ gives $3^{e} \equiv 1 + 2^{j-1} \pmod{2^j}$ with $e = 2^{j-3}$; for $j = 2$ take $e = 1$. Then $3^e u = u + 2^{j-1}u = u + \tau$. The shift preserves $\hat\Sigma$, so $u$ and $u + \tau$ are both in $\hat\Sigma$, and Lemma 1 gives $u \in \{0,\tau\}$, a contradiction. For $j = 3$ the powers of 3 modulo 8 are $\{1,3\}$ and miss $5 = 1 + 4$; directly $\tfrac18 = 0.\overline{01}$, $\tfrac38 = 0.\overline{10}$, $\tfrac58 = 0.\overline{12}$, $\tfrac78 = 0.\overline{21}$. ∎

The only gap in the proof, $j = 3$, is $3^2 \equiv 1 \pmod 8$, i.e. $9 - 8 = 1$; the vacuum $\tau$ exists because $3 - 2 = 1$. These are the Catalan identities of Stage 222 and of `OPEN_BARRIER.md` §21. (E3: all $a/2^j$, $j \le 18$; the congruence for $j \le 64$.)

**Corollary 3.** A word of $P$ digits in $\{0,1\}$ is divisible by the odd part of $3^P - 1$ only if it is $0$, $1\cdots1$, $01\cdots01$ or $10\cdots10$. (E3: brute force for $P \le 16$.)

## 4. Solitons: dyadic points with digits in $\{0,1\}$

**Theorem 4 (tails).** Let $u = (s,z) \in \hat\Sigma$ with $s, z \in \mathbb{Z}[\tfrac12]$. Then both tails of its word are among $\bar 0$, $\bar 1$, $\overline{01}$: precisely $s \in \{0,\tfrac12,\tfrac18,\tfrac38\}$ and $\{-z\} \in \{0,\tfrac12,\tfrac18,\tfrac38\}$.

*Proof.* $s = a/2^j$ has a purely periodic expansion, the block of the torsion point $(s,-s)$; apply Theorem 2. The 3-adic expansion of $z$ is eventually periodic with the block of $\{-z\}$; apply Theorem 2 again. ∎

So a dyadic point of $\hat\Sigma$ is a **soliton**: a finite core between two vacua. Its charge is $\mathrm{val}$.

**Corollary 5 (depth bound).** If moreover $\mathrm{val}(u) = \pm 2^n 3^a$, then $n \ge -3$, since $\mathrm{val} \in \tfrac18\mathbb{Z}$. The infinite backward tree of halvings is cut at depth 3 by a theorem.

**Proposition 6.** With sign $+$ and $n \ge 0$ the right tail is never $\bar 1$: $\dots 111 + 2^n 3^a$ has carry 1 above the top digit of $2^n$, which produces a 2.

**Selection rule.** $\mathrm{val} \equiv s - \{-z\} \pmod 1$. Unequal vacua force $n < 0$; $n \ge 0$ needs the same vacuum on both sides. Erdős's conjecture is the sector $\bar 0 \mid \bar 0$.

## 5. Census (E4)

All 0/1 words with $\mathrm{val} = +2^n 3^a$, $-40 \le n \le 6000$, $a \le 20$, modulo shift: **10 classes**. The sign $-$ census is their digit complement (10 classes, checked).

| left | core | right | width | val | |
|---|---|---|---|---|---|
| $\bar 0$ | | $\overline{10}$ | 0 | $2^{-3}$ | real $\tfrac18$ |
| $\overline{01}$ | | $\bar 1$ | 0 | $2^{-3}$ | complement is Stage 222's $-\tfrac18$ |
| $\overline{01}$ | | $\overline{10}$ | 0 | $2^{-2}$ | phase slip |
| $\bar 0$ | | $\bar 1$ | 0 | $2^{-1}$ | real $\tfrac12$; complement is Stage 222's $-\tfrac12$ |
| $\bar 0$ | 1 | $\bar 0$ | 1 | $2^{0}$ | $1$ |
| $\overline{01}$ | 1 | $\overline{10}$ | 1 | $2^{0}$ | |
| $\overline{01}$ | 10 | $\overline{01}$ | 2 | $2^{1}$ | |
| $\bar 0$ | 11 | $\bar 0$ | 2 | $2^{2}$ | $4$ |
| $\overline{01}$ | 10111 | $\overline{10}$ | 5 | $2^{6}$ | the accident of the alternating sector |
| $\bar 0$ | 100111 | $\bar 0$ | 6 | $2^{8}$ | $256$ |

Reading:

- Every wall between two different vacua has an empty core and charge $\pm\tfrac12, \pm\tfrac14, \pm\tfrac18$. All three occur, and Corollary 5 proves there are no others.
- Over the vacuum $\bar 0$ the excitations are $1, 4, 256$. Over the vacuum $\overline{01}$ they are $1, 2, 64$: "$2^n$ added to $\dots 010101$ keeps digits in $\{0,1\}$ only for $n = 0, 1, 6$" ($n \le 6000$). This is a sibling of Erdős's conjecture that the object itself supplies, with the same heuristic and its own accident.

**Completed conjecture (hypothesis, not proved).** The table is complete. Equivalently, every soliton with charge $\pm 2^n 3^a$ has core width at most 6.

## 6. Gates

| Statement | G1 not a tautology | G2 siblings | G3 every $n$ |
|---|---|---|---|
| Lemma 1, Theorem 2 | proved | same mechanism in base 5 with digits $\{0,1,2\}$, and the vacua change as predicted: orders 2 and 4 there ($5 - 1 = 4$), orders 2 and 8 here ($3^2 - 1 = 8$) | all $j$ |
| Theorem 4, Corollary 5 | proved | for $5^n$, $7^n$ in base 3 there are no vacua at all (orders $5^j$, $j \le 7$; $7^j$, $j \le 6$), and no power beyond $1$ lies in $C$ for $n \le 2000$ | all $n < 0$ and all mixed sectors |
| Completed conjecture | fails: it extends the conjecture | | |
| Sector $\bar 0 \mid \bar 0$, $n \ge 0$ | this is Erdős's conjecture | | untouched |

## 7. Why the mechanism stops, and what the next object must do

Theorem 2 has three steps: $\hat\Sigma$ has a symmetry (the shift); the symmetry carries $u$ to $u + \tau$; exclusion. The second step is a **period**. A point with the same vacuum on both sides has none: its shift orbit runs into the vacuum and never returns. That is the same statement as Stage 222's "the upper digits of $k$ vanish", now with a reason why it matters.

The affine maps of the solenoid that preserve $\hat\Sigma$ used here are the shift and the complement. A proof of the remaining sector by this route needs a third symmetry of $\{0,1\}^{\mathbb{Z}}$: one that moves an integer by a torsion point, or that acts on $\mathrm{val}$ by a known rule without being affine. Next steps:

1. Decide whether such a map exists. A cellular automaton on $\{0,1\}^{\mathbb{Z}}$ preserves the lock for free; the question is which ones act on charge by a rule. On words without `11`, multiplication by 4 is already the automaton $a_j + a_{j-1}$.
2. Run the same completion on Collatz: the 2-adic solenoid, the kernel of tripling, and the periodic points as vacua. The rational cycles are the torsion there.
3. Prove or break the alternating sector ($n = 0, 1, 6$). It is no easier than Erdős, but it is a second lock on the same key.

## Sources

- J. C. Lagarias, *Ternary expansions of powers of 2*, [arXiv:math/0512006](https://arxiv.org/abs/math/0512006)
- C. R. Wall, *Terminating decimals in the Cantor ternary set*, Fibonacci Quarterly 28 (1990), [PDF](https://www.mathstat.dal.ca/FQ/Scanned/28-2/wall.pdf)
- D. Allen, S. Baker, S. Chow, H. Yu, *A note on dyadic approximation in Cantor's set*, [arXiv:2204.09452](https://arxiv.org/abs/2204.09452)
- R. Saye, *On two conjectures concerning the ternary digits of powers of two*, [arXiv:2202.13256](https://arxiv.org/abs/2202.13256)
