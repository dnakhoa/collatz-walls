# Stages 21–22 — Independent Audit and Hardening of the $L$-Circuit Bound ([`THEOREM_M_CYCLES.md`](THEOREM_M_CYCLES.md))

Files: [`beast_a_audit.py`](beast_a_audit.py) (six tests, about 3 minutes), [`beast_a_exact95.py`](beast_a_exact95.py) (exact-rational recheck of the one marginal case), [`g2_second.c`](g2_second.c) + [`beast_a_second_impl.py`](beast_a_second_impl.py) (second implementation of the lemma, about 2 minutes).

## 0. Statement after hardening (Stage 22)

**Theorem (computer-assisted).** Suppose every positive integer $n \le X_0$ reaches 1 under the $3x+1$ map. Then no nontrivial positive cycle has exactly $L$ local minima for

| assumption | conclusion | status of the assumption |
|---|---|---|
| $X_0 \ge 2^{68}$ | $L \le 102$ | verified (Barina) |
| $X_0 \ge 2^{69}$ | $L \le 104$ | verified; weaker than the $704 \cdot 2^{60}$ used by Hercher (2023) for $m \le 91$ |
| $X_0 \ge 2^{71}$ | $L \le 104$ | verified, Barina, *J. Supercomput.* 81:810 (2025) |

Inputs: (i) the verification bound; (ii) Laurent–Mignotte–Nesterenko (1995), Corollary 2; (iii) the exact values of $G_2(B)$ at 130 widths $B \le 33{,}085$, now computed by two independent implementations that agree on every one; (iv) the continued fraction of $\log_2 3$ to 200 digits.

What changed in Stage 22:

- **Second implementation.** [`g2_second.c`](g2_second.c) was written from the definition without reading `g2_exact.c`, using a different technique (exact limb windows and an exact borrow comparison, no 64-bit fallback path). Types A and B are done separately in Python big integers. It matches brute force over all odd $x_0 < 2^B$ for $B = 4..18$, and matches the certificate's values on all 130 widths: $A_2$ identical, $|u_2|$ difference $\le 5.1 \times 10^{-10}$. This removes the one single-implementation link.
- **LMN constant fixed** in `beast_a_2adic_cert.py` (factor $\ln 3$ restored, $b'$ taken conservatively). The certified $L$ are unchanged; $a_{\text{LMN}}(102)$ moves from `5.817e+25` to `6.411e+25`. The corollary's form was confirmed against three papers that quote it, not against the 1995 original.
- **Hercher's paper read** (arXiv v3 and the corrigendum). His main theorem uses $X_0 = 704 \cdot 2^{60} \approx 2^{69.46}$, and its growth step is the one-block bound $n_{i+1} < n_i^{\delta}$ (his Lemma 20). No two-block argument appears there. The corrigendum repairs one derivation inside the proof of his Theorem 21 and gives a replacement argument for the same inequality.
- **Like-for-like comparison.** At $2^{69}$ this repository gives $L \le 90$ with the lemma off and $L \le 104$ with it on, against the published 91.

Still open before this could be submitted anywhere:

1. Whether a two-block argument equivalent to $G_2$ exists elsewhere in the literature (Simons–de Weger's own paper was not read; only Hercher's account of it).
2. The LMN corollary should be checked against the original paper.
3. The continued-fraction step and the pin/cut/DP logic have one implementation each; they were audited by reading and by the differential test, not re-implemented.
4. The argument needs writing as a paper. Section 8 gives the lemma and its proof.

## 1. Verdict of the Stage 21 audit

**The claim survives every test applied.** No error was found that changes the result. Stage 21 found one wrong constant, a mislabelled literature comparison, and one single-implementation link; all three were dealt with in Stage 22 (Section 0).

This is an audit by re-derivation and adversarial testing. It is not a formal proof and not a peer review.

## 2. The proof chain, link by link

A positive $L$-circuit has local minima $x_i$ with $x_i + 1 = m_i 2^{k_i}$, $m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1}$, $a = \sum k_i$, $b = \sum (k_i + r_i)$, $u_i = \log_2(x_i + 1)$, $\Lambda = b \ln 2 - a \ln 3$.

| # | link | status | how checked |
|---|---|---|---|
| 1 | $0 < \Lambda < \sum_i 1/x_i$ | correct | re-derived: the odd elements of block $i$ are $n_j \ge (3/2)^j x_i$, so $\sum_j \ln(1 + \tfrac{1}{3 n_j}) < \tfrac{1}{3x_i}\sum_j (2/3)^j < 1/x_i$ |
| 2 | Height recursion $u_{i+1} = u_i + (\delta - 1)k_i - r_i + \varepsilon_i$, $0 < \varepsilon_i < \log_2(1 + 1/x_{i+1})$ | correct | re-derived; $\varepsilon_i < 2^{-68}$ in a circuit, the code pads by $10^{-8}B$ |
| 3 | Two-block lemma $G_2(B)$: exact maxima of $k_0 + k_1$ and $u_2$ over odd $x_0 < 2^B$ | correct | case split re-derived (exhaustive, each class has a unique $m_0$); brute force A1 |
| 4 | Arc table $S[d] \ge k_0 + \dots + k_{d-1}$ for $u_0 \le B_0$ | correct | index logic read; simulated runs A6 |
| 5 | Pigeonhole "pin": $\Lambda > p/X_0 \Rightarrow$ at least $p+1$ minima below $(L-p)/(\Lambda - p/X_0)$ | correct | re-derived |
| 6 | Excluded-middle "cut" at height $U$ | correct | re-derived |
| 7 | Composition DP and its convexity shortcut | correct | the shortcut is used only after its hypothesis is checked on the table |
| 8 | Semiconvergents give $\min \Lambda$ on each interval of $a$ | correct | standard one-sided best-approximation theory; enumeration bounds read |
| 9 | Upper cut-off $a_{\text{LMN}}(L)$ | constant was wrong, result unaffected; fixed in Stage 22 | Section 4 |
| 10 | Floating-point comparisons $a_{\max} < a_{\text{lo}}$ | safe | A5 and exact recheck |

## 3. Test results

**A1 — brute force of the two-block lemma.** Every odd $x_0 < 2^B$ for $B = 4, \dots, 19$ (524,280 values) was run through two blocks straight from the definition.

| $B$ | 4 | 8 | 12 | 16 | 17 | 18 | 19 |
|---|---|---|---|---|---|---|---|
| true $\max(k_0 + k_1)$ | 5 | 10 | 18 | 19 | 20 | 20 | 23 |
| $G_2$ bound | 5 | 10 | 18 | 19 | 20 | 20 | 23 |

The bound is attained exactly at every width; `0` violations of either the count bound or the height bound. The original script tested to $B = 16$.

**A2 — C accelerator against the Python reference.** All 109 widths used by the proof up to 5,420 agree (`A_2` identical, $|u_2|$ difference $\le 5 \times 10^{-13}$). The original cross-check stopped at 479. The 21 widths above 5,500 are too slow for this Python reference; they are covered by the second implementation (Section 0).

**A3 — differential test: turn the lemma off.**

| ingredient | $x_{\min} > 2^{68}$ | $x_{\min} > 2^{71}$ |
|---|---|---|
| classical chain only ($u_{i+1} \le \delta u_i - 1$) | $L \le 88$ | $L \le 91$ |
| with $G_2$, 28-block ladder | $L \le 102$ | $L \le 104$ |

With the lemma removed the code lands at 88 and 91, the neighbourhood of the published results. So the baseline is not secretly optimistic, and the whole gain is attributable to $G_2$.

**A3b — dependence on ladder depth.**

| $G_2$ double-steps | 0 | 2 | 4 | 6 | 8 | 10 | 12 | 14 |
|---|---|---|---|---|---|---|---|---|
| $L$ at $2^{68}$ | 88 | 90 | 92 | 94 | 96 | 98 | 100 | 102 |
| $L$ at $2^{71}$ | 91 | 93 | 95 | 96 | 98 | 100 | 102 | 104 |
| largest width needed | — | 137 | 347 | 855 | 2,153 | 5,420 | 13,625 | 33,085 |

About one $L$ per double-step. A bug would be unlikely to produce a gain this regular. It also shows the stopping point is compute, not mathematics: widths grow by $\approx 1.6\times$ per double-step and the enumeration is quadratic in width.

**A5 — rounding.** Of 275 intervals killed for $L \le 102$ at $2^{68}$, one has $a_{\max}/a_{\text{lo}} = 0.99999866$ ($L = 95$, convergent 43); the next closest is $0.952$. The near-tie is an artefact: the code stops at the cheapest ladder depth that succeeds (depth 4). `beast_a_exact95.py` recomputes that candidate with exact rationals: $a_{\text{lo}} - a_{\max} = 2.74 \times 10^{14} > 0$, and at depth 14 the ratio is $0.0102$.

**A6 — arc table against simulated runs.** About 27,000 large starting values ($2^{B_0} - 1$, the adversarial $G_2$ witness, random odd numbers, numbers with long runs of trailing ones) for seven values of $B_0$, 40 blocks each, roughly one million block-prefix checks: `0` violations, with equality at $S[1] = B_0$.

## 4. Defect (fixed in Stage 22): the Laurent–Mignotte–Nesterenko constant

`a_lmn_audited` used $\log\Lambda > -24.34\,h^2$. Corollary 2 of LMN (1995) reads $\log\Lambda \ge -24.34\,D^4 h^2 \log A_1 \log A_2$ with $\log A_i \ge \max\{h(\alpha_i), |\log\alpha_i|/D, 1/D\}$. For $\alpha = 2, 3$, $D = 1$ this gives $\log A_1 = 1$ (not $\ln 2$) and $\log A_2 = \ln 3$, so the exponent is missing a factor $\ln 3 = 1.0986$. The shipped $5\%$ safety factor does not cover it.

Effect: none. With the corrected constant the frontier is unchanged (102 and 104), and it is still unchanged with the cut-off multiplied by 1000 (1,165 and 1,240 intervals tested instead of 278 and 325). Stage 22 fixed the constant in `beast_a_2adic_cert.py`; `beast_a_audit.py` keeps the original formula so the comparison stays reproducible.

## 5. Defect (fixed in Stage 22): the literature comparison

The table in `THEOREM_M_CYCLES.md` listed "Hercher (2023): $x_{\min} > 2^{68}$, $L \le 91$" and a "Wang (June 2026 preprint), $L \le 95$".

- Hercher's paper states $X_0 = 704 \cdot 2^{60}$ (its Definition 4) and proves "no $m$-cycle with $m \le 91$" (its Theorem 23). The figure $3 \cdot 2^{69}$ that appears in its abstract belongs to a different result (its Corollary 29, on the minimal cycle length), so the Stage 21 note that $m \le 91$ "needs $3 \cdot 2^{69}$" was also wrong; it came from a search summary.
- The Wang preprint could not be located and has been removed.
- The table has been rewritten from Hercher's own introduction.

## 6. What stands between this and a publishable statement

See the list at the end of Section 0.

## 7. What this method can and cannot reach

The fixed-$L$ argument needs $a_{\max}(L) < a_{\text{lo}}$, where $a_{\text{lo}} \approx 4 \times 10^{17}$ to $2 \times 10^{20}$ is set by the continued fraction of $\log_2 3$ and the verification bound. $a_{\max}$ grows exponentially in $L$:

| chain | growth of height per block | frontier |
|---|---|---|
| classical | $\delta = 1.585$ | $L \approx 88$–$91$ |
| $G_2$ on the first 28 blocks | $\approx 1.26$ there | $L \approx 102$–$104$ |
| $G_2$ on every block (needs astronomically large widths) | $\approx \delta^{1/2} = 1.26$ | $L \approx 170$–$185$ |
| a $d$-block lemma on every block | $\delta^{1/d}$ | $L \approx 88\,d$, at enumeration cost $\sim B^{2(d-1)}$ |

Two consequences:

- **The frontier is finite for every such lemma.** Each one divides the exponential rate by a constant; none removes it.
- **Large $L$ is a different problem.** A cycle whose blocks are all short ($L$ comparable to $a$) is constrained only by $0 < \Lambda < L/x_{\min}$ and the continued fraction, which force $a \gtrsim 10^{17}$ and nothing more. No bound on $a$ in terms of $L$ touches it. "All $L$" is the whole cycle problem, not the limit of this method.

The excess $E(B) = \max(k_0 + k_1) - B$ is small in every computed case (between 5 and 14 for $B$ from 74 to 30,596, of order $\log_2 B$). A proof that $E(B) = O(\log B)$ for all $B$ would remove the compute limit on the ladder. It is a statement about $v_2(m\,3^{k} + 2^{r} - 1)$ for $m < 2^{B-k}$, which is of $abc$ type and is not within reach of the tools in this repository.

## 8. The two-block lemma, with proof

Written out so that the computer supplies only finitely many maxima.

**Setting.** $x_0$ odd, $x_0 < 2^B$. Write $x_0 + 1 = m_0 2^{k_0}$ with $m_0$ odd, $w = B - k_0$ (so $m_0 < 2^w$ when $k_0 < B$), $y_0 = m_0 3^{k_0} - 1 = 2^{r_0} x_1$ with $x_1$ odd, and $k_1 = v_2(x_1 + 1)$.

**Lemma ($G_2$).** Every odd $x_0 < 2^B$ falls in exactly one of four classes, and in the last three the triple $(k_0, r_0, k_1)$ determines $m_0$:

1. **Case 1:** $k_0 + r_0 + k_1 < B$. Then $k_0 + k_1 \le B - 2$.
2. **Type A:** $k_0 = B$. Then $x_0 = 2^B - 1$.
3. **Type B:** $k_0 < B$ and $r_0 \ge w$. Then $m_0 = 3^{-k_0} \bmod 2^w$.
4. **Type C:** $k_0 < B$, $r_0 < w$ and $k_0 + r_0 + k_1 \ge B$. Then $m_0 = (1 - 2^{r_0})\,3^{-k_0} \bmod 2^w$.

*Proof.* The classes are exhaustive and disjoint by construction. Case 1: $r_0 \ge 1$. Type A: $2^B \mid x_0 + 1 \le 2^B$. Type B: $2^w \mid 2^{r_0} x_1 = m_0 3^{k_0} - 1$, and $0 < m_0 < 2^w$ makes the residue unique. Type C: $x_1 + 1 = (m_0 3^{k_0} + 2^{r_0} - 1)/2^{r_0}$ is divisible by $2^{k_1}$, so $2^{r_0 + k_1} \mid m_0 3^{k_0} + 2^{r_0} - 1$; since $r_0 + k_1 \ge w$ this fixes $m_0$ modulo $2^w$, hence $m_0$. $\qquad\blacksquare$

**Consequence.** Types A, B and C together contain at most $1 + (B - 1) + \binom{B-1}{2}$ integers, one per admissible $(k_0, r_0)$. So

$$A_2(B) := \max_{x_0}\,(k_0 + k_1) = \max\bigl(B - 2,\ \text{a maximum over fewer than } B^2/2 \text{ explicit integers}\bigr),$$

a finite computation. The same list gives the height bound, using

$$u_2 = u_0 + (\delta - 1)(k_0 + k_1) - r_0 - r_1 + \varepsilon_0 + \varepsilon_1, \qquad 0 < \varepsilon_i < \log_2\!\bigl(1 + \tfrac{1}{x_{i+1}}\bigr),$$

with $r_1 \ge 1$, $u_0 = k_0 + \log_2 m_0$ in Types A–C and $u_0 < B$ in Case 1.

**For Type C in practice.** Put $X = (1 - 2^{r_0})\,3^{-k_0} \bmod 2^{w+64} = m_0 + H\,2^w$. Then $m_0 3^{k_0} + 2^{r_0} - 1 \equiv -H\,3^{k_0}\,2^w \pmod{2^{w+64}}$, so $k_1 = (w - r_0) + v_2(H)$ whenever $H \ne 0$. Both implementations use this identity; they differ in how they obtain the bits of $X$.

## 9. Reproduce

```bash
python3 topology-lab/beast_a_audit.py
```

```bash
python3 topology-lab/beast_a_exact95.py
```

```bash
python3 topology-lab/beast_a_second_impl.py
```
