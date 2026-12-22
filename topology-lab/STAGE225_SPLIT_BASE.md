# Stage 225: The Twist, Base −3, and the Split Base 3j

**Neither the Collatz conjecture nor Erdős's ternary conjecture is proved here.**
Lab: [`stage225_split_base_lab.py`](stage225_split_base_lab.py), pure Python, `exit 0`, `total_errors=0`, 18 checks, about 16 s. No Lean this stage.

Notation is that of [Stage 223](STAGE223_SECOND_ZERO.md) and [Stage 224](STAGE224_TRANSFER_AND_NOGO.md): $\hat\Sigma = \{0,1\}^{\mathbb{Z}}$, $S$ = shift, $\tau = \dots111.111\dots$, charge $\mathrm{val}$.

## 0. What this stage finds

| Result | Status |
|---|---|
| The alternating sector of Stage 223 is Erdős's problem in base $-3$ (§1) | proved |
| All 10 soliton classes of Stage 223 are accounted for: 4 in base 3, 4 in base $-3$, 2 mixed walls (§1) | proved identification, census checked |
| The Stage 224 transfer is the difference operator of base $-3$; base $\pm 3$ is the only base where both the difference and the sum operator multiply by a power of one prime (§2) | proved |
| Every known solution in either base comes from the word `1` by multiplying by $1 + z$, except one: $64 = 1 + 9 - 27 + 81$ (§3) | checked |
| A word whose base-3 and base-$(-3)$ values are both powers of two is `1` or `11`, unless a power of two has base-9 digits in $\{0,1\}$ (§4) | proved reduction; the base-9 statement is checked for $n \le 10^{18}$, not proved |

Gates: §1 to §3 pass G1 and G2 in part (proved, and they separate base $\pm 3$ from every other base). Nothing passes G3.

## 1. The twist

Let $T$ flip the digits at odd positions: $(Tu)_j = u_j \oplus [j \text{ odd}]$. It is an involution of $\hat\Sigma$. For a 0/1 word $v$ with constant tails write $\mathrm{val}_{-3}(v) = \sum_j v_j (-3)^j$, with a tail of ones summed as a geometric series.

**Theorem 1 (twist).** $T$ exchanges words with alternating tails and words with constant tails, and
$$\mathrm{val}_3(Tv) = \mathrm{val}_{-3}(v).$$
Also $T S T = \kappa S$, where $\kappa$ is the complement $u \mapsto \tau - u$.

*Proof.* At an even position the digit is unchanged. At an odd position it becomes $1 - v_j$, contributing $3^j - v_j 3^j = 3^j + v_j(-3)^j$. So $Tv = \rho + \sum_j v_j(-3)^j$ where $\rho$ has ones at the odd positions, and $\mathrm{val}_3(\rho) = \tfrac38 - \tfrac38 = 0$. ∎ (E1: all 8,188 words with core length $\le 10$.)

So the alternating-sector conjecture of Stage 223 is exactly:

> **Erdős in base $-3$.** $\pm 2^n = \sum_j \varepsilon_j (-3)^j$ with $\varepsilon_j \in \{0,1\}$ only for $1$, $-2 = 1 - 3$ and $64 = 1 + 9 - 27 + 81$.

E2 confirms this for $n \le 6000$, both signs.

**The census of Stage 223, explained.** In base $b$ a tail of ones starting at position $J$ has charge $b^J/(1-b)$: a *step* of charge $\tfrac12$ in base 3 and $\tfrac14$ in base $-3$.

| sector | step | finite words |
|---|---|---|
| base 3 (tails $\bar 0$, $\bar 1$) | $2^{-1}$ | $2^0$, $2^2$, $2^8$ |
| base $-3$ (alternating tails) | $2^{-2}$ | $2^0$, $2^1$, $2^6$ |
| wall between a base-3 vacuum and a base-$(-3)$ vacuum | $2^{-3}$, two classes | none |

That is $4 + 4 + 2 = 10$ classes, the full Stage 223 list. In Stage 223's table the tail labels of the alternating sector record the phase of the period-2 pattern, so `(01)|1|(10)` is a finite word (`1` in base $-3$) and `(01)||(10)` is the step.

**Siblings.** $\pm 5^m$ has digits 0/1 in base $-3$ only for $m = 0$; $\pm 7^m$ for $m = 0, 1$ ($7 = 1 - 3 + 9$), $m \le 2000$.

## 2. Two operators, and why base ±3

For a 0/1 word $v$ in base $b$ put $\Delta v = Sv - v$ and $\Sigma v = Sv + v$.

- $\Delta v$ has digits in $\{-1,0,1\}$ with alternating signs, is finitely supported when $v$ has constant tails, and has charge $(b-1)\,\mathrm{val}_b(v)$.
- $\Sigma v$ is a 0/1 word exactly when $v$ has no two adjacent ones, and has charge $(b+1)\,\mathrm{val}_b(v)$.

| | $\Delta$ multiplies by | $\Sigma$ multiplies by |
|---|---|---|
| base 3 | $2$ | $4$ |
| base $-3$ | $-4$ | $-2$ |

The Stage 224 transfer $d = u + Su - \tau$ is $\Delta$ in base $-3$ written in base-3 coordinates, and its parity grammar $G$ is "signs alternate after multiplying by $(-1)^j$".

**Proposition 2.** For an integer base $|b| \ge 3$, $b - 1$ and $b + 1$ are both powers of one prime, up to sign, only for $b = \pm 3$.

*Proof.* Two powers of $p$ that differ by 2 force $p = 2$ and the pair $\{2, 4\}$. ∎ (E3: $|b| \le 20{,}000$.)

So base $\pm 3$ with charge 2 is the one case in which both operators map the problem to itself. This replaces the remark in Stage 224 that the transfer exists "because $3 + 1 = 2^2$": it exists because $-3 - 1 = -2^2$, and its partner $3 - 1 = 2$ gives the classical sector the same form.

**Both sectors in one statement.** Balanced ternary expansions are unique, so:

- base 3: $2^n$ has a constant-tail word iff the balanced ternary digits of $2^{n+1}$ alternate in sign. For $m \le 6000$: $m \in \{0, 1, 3, 9\}$.
- base $-3$: iff the balanced ternary digits of $2^{n+2}$ alternate after the twist $(-1)^j$. For $m \le 6000$: $m \in \{0, 2, 3, 8\}$.

An even number of nonzero digits is a finite word, an odd number a step. $m = 3$ is in both lists: $8 = 9 - 1$ is $\Delta$ of the word `11` in both bases, because $(z-1)(z+1) = z^2 - 1$ is even.

## 3. Polynomial form

Write a finite word as $U(z) = \sum u_k z^k$. Its base-3 value is $U(3)$ and its base-$(-3)$ value is $U(-3)$. The transfer is
$$D(z) = (1 + z)\,V(-z), \qquad D(3) = 4\,V(-3),$$
with coefficients in $\{-1,0,1\}$ (E4: all 4,095 words of length 12, injective).

The known solutions:

| value | word | how it arises |
|---|---|---|
| $4$ (base 3) | $1 + z$ | $(1+z) \cdot 1$ at $z = 3$ |
| $-2$ (base $-3$) | $1 + z$ | $(1+z) \cdot 1$ at $z = -3$ |
| $8$ (both, balanced) | $z^2 - 1$ | $(z-1)(z+1)$ |
| $256$ (base 3) | $1 + z + z^2 + z^5$ | $(1+z)(1 + z^2 - z^3 + z^4) = (1+z)\,V_{64}(-z)$ |
| $64$ (base $-3$) | $1 + z^2 + z^3 + z^4$ | not a multiple of a smaller solution |

So Erdős's largest solution $256 = 4 \cdot 64$ is the image of the base-$(-3)$ solution 64, and 64 is the only solution in either base that does not come from `1`.

## 4. The split base

Adjoin $j$ with $j^2 = 1$, $j \ne \pm 1$, and use the base $\beta = 3j$. A word becomes
$$\hat u = \sum_k u_k \beta^k = E + jO, \qquad E = \sum u_{2k} 9^k, \quad O = 3 \sum u_{2k+1} 9^k,$$
and the two ring maps $j \mapsto \pm 1$ send $\hat u$ to $U(3) = E + O$ and $U(-3) = E - O$. The twist is conjugation $j \mapsto -j$ followed by adding $\rho$. In $\mathbb{Z}[\tfrac12][j]$ the units are the elements both of whose images are $\pm$ powers of two; $1 + \beta$ is one ($4$ and $-2$), and $(\beta - 1)(\beta + 1) = 8$.

**Theorem 3 (both charges).** Let $u$ be a finite 0/1 word with $u_0 = 1$, $U(3) = 2^n$ and $U(-3) = \pm 2^m$. Then either $u$ has ones only at even positions, or $u = (1 + z)\,w$ with $w$ having ones only at even positions. In both cases a power of two has all base-9 digits in $\{0,1\}$.

*Proof.* Let $L$ be the top position. Then $3^L \le U(3) < \tfrac32 3^L$, and $\tfrac58 3^L < |U(-3)| < \tfrac98 3^L$ because the digits of opposite sign sit at $L - 1, L - 3, \dots$. So $\tfrac89 < U(3)/|U(-3)| < \tfrac{12}{5}$, and a ratio of two powers of two in that range is 1 or 2.

- $U(-3) = U(3)$: $O = 0$.
- $U(-3) = -U(3)$: $E = 0$, impossible since $u_0 = 1$.
- $U(3) = 2\,U(-3)$: $E = 3O$, impossible since $E \equiv 1 \pmod 9$.
- $U(3) = -2\,U(-3)$: $O = 3E$, so $u_{2k+1} = u_{2k}$ for all $k$ and $U(3) = 4E$. ∎

(E5: among all 2,097,152 words of length $\le 22$ the bound holds and the only solutions are `1` and `11`.)

**What remains.** "No power of two except 1 has all base-9 digits in $\{0,1\}$." This follows from Erdős's conjecture and is not proved. E6 checks it exactly for every $n \le 10^{18}$ by lifting residues of $n$ modulo $6 \cdot 9^{j-1}$ (there are exactly $2^{j-1}$ admissible classes at level $j$; 607,343 nodes, 28 levels). The search reaches $10^{18}$ because this set of exponents has dimension $\log 2/\log 9 \approx 0.315$, half that of Erdős's problem.

This is the first place in these stages where the size of the number, that is the top digit, enters a proof. It only relates two charges of the same word; on one charge alone it gives nothing.

## 5. Not closed, and closed

- Not closed: Erdős in base 3, Erdős in base $-3$, and the base-9 statement of §4.
- Closed: treating the alternating sector as a problem separate from a digit problem; asking for both charges at once as a shortcut (it lands on a digit problem of the same kind in base 9).

## Sources

- J. C. Lagarias, *Ternary expansions of powers of 2*, [arXiv:math/0512006](https://arxiv.org/abs/math/0512006)
- Negative bases: [Negative base (Wikipedia)](https://www.wikipedia.org/wiki/Negaternary). No source was found in a short search for 0/1 digits of powers of two in base $-3$.
