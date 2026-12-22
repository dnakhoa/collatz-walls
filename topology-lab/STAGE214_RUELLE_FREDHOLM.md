# Stage 214 (Path B1): Ruelle Zeta / Fredholm Determinant & Spectral Wall W2 / W4 Audit

**The Collatz conjecture is not proved here.** Testing whether the Ruelle–Perron–Frobenius transfer operator (on 2-adic cylinders and on positivity-cut odd integers $[1, N]$) or Stage 211 diagonal height weighting reveals any new spectral separation via [`stage214_ruelle_fredholm_lab.py`](stage214_ruelle_fredholm_lab.py) (`0.861s`, `exit 0`, zero errors):

---

## 1. Experiment 1 — Exact Spectral Wall W2 on $\mathbb{Z}_{\mathrm{odd}} / 2^m \mathbb{Z}$

Constructing the exact $2^{m-1} \times 2^{m-1}$ weighted Ruelle transfer matrix $\mathcal{M}_{q,c}^{(m, s)}$ (distributing weight $q^s / 2^{(s+1)k}$ over the $2^k$ lifts of each class with $k < m$, and distributing the $k \ge m$ geometric pole tail uniformly at $r_0 \equiv -c/q \pmod{2^m}$):

- **Exact $J$-Conjugacy (`m = 5, 6, 7`, `s = 0.0, 0.5, 1.0`):** Under $J(r) = 2^m - r$,
  $$J \, \mathcal{M}_{3,+1}^{(m, s)} \, J = \mathcal{M}_{3,-1}^{(m, s)}$$
  holds to **`0.00e+00`** pointwise error, with power traces $\mathrm{Tr}(\mathcal{M}^1 \dots \mathcal{M}^8)$ matching to **`<= 3.33e-16`**.
- **Critical $s = \theta^* = 1$ Leading Eigenvalue $\lambda_1$:**

| Modulus | `3x+1` | `3x-1` | `3x+5` | `5x+1` | Theoretical Limit ($q=3$ vs $q=5$) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `m = 5` (`dim=16`) | `0.99634` | `0.99634` | `0.99634` | `1.66056` | `1.00000` vs `1.66667` |
| `m = 6` (`dim=32`) | `0.99905` | `0.99905` | `0.99905` | `1.66509` | `1.00000` vs `1.66667` |
| `m = 7` (`dim=64`) | `0.99976` | `0.99976` | `0.99976` | `1.66627` | `1.00000` vs `1.66667` |

**Theorem SW2 (Spectral Sign-Blindness):** Every 2-adic Ruelle–Perron–Frobenius zeta function $\zeta_{3,c}^{(m)}(z, s) = \det(I - z \mathcal{M}_{3,c}^{(m, s)})^{-1}$ is **spectrally identical** across `3x+1`, `3x-1`, and `3x+5` (`Wall W2`).

---

## 2. Experiment 2 & 3 — Positivity-Cut Integer Fredholm Determinant & Gauge Invariance

Restricting to odd integers $[1, N]$ (`N = 1000, 4000, 16000`) via the positivity-cut functional operator $(\mathcal{L}_{q,c}^{(N, s)} f)(x) = (q / 2^{v_2(qx+c)})^s f(T(x))\,\mathbf{1}_{T(x) \le N}$:

- **Exact Cycle Factorization (`n = 1..12`):** $\mathrm{Tr}((\mathcal{L}_{q,c}^{(N,1)})^n) = \sum_{r_C \mid n} r_C \cdot w_C(1)^{n/r_C}$ holds with **`0.00e+00`** error across all 4 siblings and all 3 domain sizes.
- **Stage 211 Gauge Conjugation Invariance:** Conjugating edge weights by Stage 211 critical conductance $(u/v)^{\alpha}$ ($\alpha = 1$) leaves every trace and Fredholm pole invariant (`gauge_err <= 1.78e-15`).
- **Interior Spectral Radii at $s = 1$ (`[1, 16000]`):**
  - **`3x+1`:** `rho_1 = 0.75000` (`1` subcritical cycle: `{1}` at `0.7500`).
  - **`3x-1`:** `rho_1 = 1.50000` (**supercritical** across all `3` cycles: `1.5000`, `1.0607`, `1.0094`).
  - **`3x+5`:** `rho_1 = 0.99773` (`6` **subcritical** cycles: `0.3750, 0.7500, 0.9449, 0.9449, 0.9977, 0.9977`).
  - **`5x+1`:** `rho_1 = 0.99213` (`3` **subcritical** interior cycles: `0.8839, 0.9921, 0.9921`, while `98.24%` leaks to $\infty$).

### Honest Wall `W2` / `W4` Verdict
1. On $\mathbb{Z}_2$, the Ruelle–Fredholm operator cannot tell `+1`, `-1`, and `+5` apart (`Wall W2`).
2. On $\mathbb{N}_{\mathrm{odd}}$, interior spectral radius $\rho_1 < 1$ cannot rule out multiple hidden subcritical cycles (`3x+5` has `6`!) or trajectories escaping beyond truncation `[1, N]` (`Wall W4`).
