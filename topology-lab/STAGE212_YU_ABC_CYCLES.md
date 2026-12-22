# Stage 212 (Route 2): Simultaneous Yu 2-Adic + Archimedean Baker & Effective $abc$ Audit on Wall W3

**The Collatz conjecture is not proved here.** Auditing the Diophantine limits of **Wall W3** across standard $\varepsilon$-$abc$, Robert–Stewart–Tenenbaum sub-exponential $abc$, Rhin's irrationality measure, and Kunrui Yu's 2-adic linear forms in logarithms via [`stage212_yu_abc_cycles_lab.py`](stage212_yu_abc_cycles_lab.py) (`0.056s`, `exit 0`, zero errors):

---

## 1. Experiment 1 — Exact 1-Circuit $abc$-Quality

For a $1$-circuit $m(2^{k+r} - 3^k) = c(2^r - 1)$, two distinct $abc$-triples govern the obstruction:
1. **Difference Triple $(3^k,\ 2^{k+r} - 3^k,\ 2^{k+r})$:** along upper convergents `k = 5, 17, 29, 41`, exact radicals give $q_{\mathrm{abc}} = 1.2728, 1.0861, 1.0637, 1.0633$ (decaying toward `1` as $O(\ln k / k)$).
2. **Steiner Triple $(3^k,\ c(2^r - 1),\ 2^{k+r})$ (`m = 1`):** forces $q_{\mathrm{abc}} \ge \frac{\log_2 3}{\log_2 3 - 1} \approx \mathbf{2.70951}$ (`q >= 2.67093` by `k = 306` and `2.70874` by `k = 15,601`), while the $m = 1$ cofactor form $(c,\ 2^r x_0,\ 3^k)$ gives lower ceiling $\log_2 3 \approx 1.58496$.

Small exhaustive search (`k <= 19, r <= 34, c in {+1, -1, +5}`) finds **`5`** hits: `3x+1` `(k=1,r=1,m=1,x0=1)` (`q=0.7737`), `3x-1` `(k=2,r=1,m=1,x0=5)` (`q=1.2263`), and `3x+5` `(x0=5, 1, 19)` (`q=0.7737, 0.6114, 1.0190`).

---

## 2. Experiment 2 — Quantitative Diophantine Hierarchy on $b \ln 2 - a \ln 3$

Comparing $\ln(1/\Lambda_{\text{bound}})$ across 120-digit `Decimal` upper convergents of $\log_2 3$:

| Upper CF `uidx` | `a` (odd steps) | `b` (total) | Actual $\ln(1/\Lambda)$ | Baker/Rhin (`13.3 ln a`) | RST Sub-exp $abc$ (`sqrt(b / ln b)`) | $\varepsilon = 0.05$ $abc$ (`0.05/1.05 * b ln 2`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `0` | `5` | `8` | `2.95` | `21.41` | `1.80` | `0.26` |
| `2` | `306` | `485` | `6.89` | `76.12` | `7.60` | `16.01` |
| `4` | `79,335` | `125,743` | `12.52` | `150.04` | `87.53` | `4,150.40` |
| `6` | `10,781,274` | `17,087,915` | `18.22` | `215.37` | **`852.77`** | `564,020.96` |
| `10` | `137,528,045,312` | `217,976,794,617` | `27.74` | `341.11` | `76,613.26` | `7,194,761,934.11` |
| `17` | `4,640,282,259,296,926,456` | `7,354,673,373,747,273,033` | `45.06` | `571.65` | `344,017,071.45` | `2.428e+17` |

- **Exact Crossovers:** Standard $\varepsilon = 0.05$ $abc$ becomes strictly weaker than unconditional Baker/Rhin (`a^-13.3`) at **`a >= 15,601`**, and even the strong **Robert–Stewart–Tenenbaum sub-exponential $abc$ conjecture** becomes exponentially weaker than Rhin from **`a >= 10,781,274`** onward!
- **Why Dirichlet Beats Both on `Wall W3`:** Even if $abc$ were sharp down to `a^-1.01`, an $L$-circuit with $L \sim a/2$ blocks and $x_{\min} \ge a^2$ has $\sum 1/x_i \le 1/(2a)$, still inside Dirichlet's `Gap ~ 1/a`.

---

## 3. Experiment 3 — Audit of Section 55 Kunrui Yu 2-Adic Cofactor Bound

Testing $v_2(3^a u \pm 1)$ across all **`160,800`** pairs `(a=1..400, odd u=1..401, s=+-1)`:
- **Empirical constant:** `max v_2 = 18`, `max ratio v_2 / (log_2(a+1) * log_2(u+2)) = 1.4248` at `(a=1, u=5, s=+1, v_2=4)`.
- **Consecutive cycle cofactors `(m_i, x_{i+1})`:** Verified exact identity $m_i 3^{k_i} - c = 2^{r_i} x_{i+1}$ on real cycles (`3x-1`: `min=5, 17`; `3x+5`: `min=19, 23`; `max cofactor bits = 3..6`).
- **Wall W3 Closure:** Combining Matveev + Kunrui Yu DOES force large cofactor bit-lengths (`>= 81.2` bits at a single `B = 1,000` block) along giant single blocks (`Section 55` observation holds locally), **but** multi-block $L \to \infty$ circuits with $O(1)$ step lengths (`k_i, r_i <= 2`) satisfy Yu's inequality vacuously with `0` cofactor bits forced. Neither $abc$ nor simultaneous Archimedean + Yu 2-adic Baker bounds escape **Wall W3**.
