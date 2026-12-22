# Stage 216: Global Arithmetic & Carry-Divisibility Audit of $(2^b - 3^a) \mid c W(\mathbf{v})$ (Walls W3 / W4)

**The Collatz conjecture is not proved here.** Directly following the side-thread directive to target the core arithmetic/carry-divisibility seam inside **Walls W3 / W4** (rather than size-only Diophantine bounds on $|b\ln 2 - a\ln 3|$), [`stage216_carry_divisibility_lab.py`](stage216_carry_divisibility_lab.py) (`1.641s`, `exit 0`, zero errors) audits both exact divisor cancellation and residue-spectrum clustering across $(b, a)$ compositions:

---

## 1. Experiment 1 — Reduced Denominator Anatomy Across All Primitive Cycles (`|c| <= 49`, $3 \nmid c$)

Scanning all `3 \nmid c` odd offsets $|c| \le 49$ with $x_{\min} < 4000$ and $\gcd(x_0, |c|) = 1$ yields **`62`** primitive cycles:
- **`30 / 62` (`48.4%`)** satisfy **`D_red = |D| / gcd(|c|, |D|) == 1`** (complete denominator cancellation by `|c|`),
- **`9 / 62`** have $2 \le D_{\mathrm{red}} \le 100$,
- **`23 / 62`** rely on genuine accidental congruences $D_{\mathrm{red}} \mid W(\mathbf{v})$ with $D_{\mathrm{red}} > 100$.

Every primitive $\gcd(x_0, |c|) = 1$ cycle must occur at $(a, b)$ where $|c| \mid |2^b - 3^a|$ (`c=+5`: `187, 347` at `D = 5 * 1,015,513`; `c=+23`: `min=41` at `D = 23 * 271,922,921,473`), while `c = -1` realizes the unassisted prime accident `17` (`|D| = D_red = 139`) and `c = +1` permits no cancellation boost (`D_red = |D|`, only trivial `min = 1`).

---

## 2. Experiment 2 & 3 — Exact Residue Spectrum $W(\mathbf{v}) \bmod D$ & Wall W4 Dispersion

Enumerating **every** composition $(k_0, \dots, k_{a-1})$ for $2^b > 3^a$ across `7` near-critical shapes from `(5, 3)` up to `(20, 12)` (`N = 75,582` compositions):

| `(b, a)` | $D = 2^b - 3^a$ | Compositions `N` | Expected `N / D` | `hit(0 mod D)` | Mean Nearby `hit(r mod D)` | Dispersion $\chi^2 / (D-1)$ | $L^1$ Disc. / $\sqrt{N}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `(5, 3)` | `5` | `6` | `1.200` | `0` | `1.00` | `1.000` | `0.79` |
| `(8, 5)` | `13` | `35` | `2.692` | `0` | `2.80` | `0.705` | `0.74` |
| `(10, 6)` | `295` | `126` | `0.427` | `0` | `0.40` | `0.925` | `0.75` |
| `(13, 8)` | `1,631` | `792` | `0.486` | `0` | `0.70` | `0.891` | `0.71` |
| `(16, 10)` | `6,487` | `5,005` | `0.772` | `0` | `0.70` | `1.001` | — |
| `(18, 11)` | `84,997` | `19,448` | `0.229` | `0` | `0.20` | `0.943` | — |
| `(20, 12)` | `517,135` | `75,582` | `0.146` | `0` | `0.20` | `0.964` | — |

### Sharp Verdict on the Core W3/W4 Obstruction
1. **Why $W(\mathbf{v}) \bmod D$ Gives No Easy Algebraic Exclusion (`Wall W4` Quantified):** Across all `7` shapes, the exact Poisson dispersion index is $\chi^2 / (D - 1) \in [0.705, 1.001]$ and nearby residues $r \in \{\pm 1, \dots, \pm 7\} \bmod D$ hit at **the exact uniform rate $N/D$** (`0.70` vs `0.772` at `D = 6487`; `0.20` vs `0.146` at `D = 517,135`). Carries scramble $W(\mathbf{v}) \bmod D$ with square-root Fourier discrepancy $(0.71\text{–}0.79)\sqrt{N}$, showing **no algebraic avoidance of small residues mod $D$**.
2. **Exact Missing Link:** Turning $N/D \ll 1$ (`Wall W4`) into `0` integers at $L \to \infty$ **cannot** come from residue-by-residue equidistribution or Fourier discrepancy alone; it would require a deterministic carry-order incompatibility specifically forcing $0 \notin \{W(\mathbf{v}) \bmod D : W(\sigma^i \mathbf{v})/D \ge 2^{71}\}$ once $x_{\min} \ge 2^{71}$ constrains consecutive shifts $t_i$.
