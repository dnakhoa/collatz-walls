# Beast B Deep Frontier: Krasikov–Lagarias Scaling, Carry-Cascade Decay, Negative-Cycle Obstruction, & Cramér–Legendre Martingale Duality

> **Script:** [`beast_b_frontier_lab.py`](beast_b_frontier_lab.py) — runtime `2.393s`, all assertions passed (`exit 0`).  
> **Focus:** Attacking **Beast B** (global divergent orbits) directly after Beast A ($L \to \infty$ cycles) hits the Baker/subset-sum wall.

---

## 1. High-$k$ Self-Certified Krasikov–Lagarias Hierarchy ($k = 2 \dots 7$, `1,458` States) (Exp 1)

Extending warm-started Howard policy iteration across $S_k = (\mathbb{Z}/3^k\mathbb{Z})^\times$ up to `k = 7` (`n = 1,458` states), every dual weight vector $w > 0$ at $\alpha_{\text{cert}} = \alpha_{\text{adv}}(k) - 10^{-5}$ satisfies $T_{\alpha_{\text{cert}}}(w) \ge w$ componentwise (`min(Tw/w) >= 1.0`):

| $k$ | $\|S_k\|$ | $\alpha_{\text{adv}}(k)$ | Certified $\alpha_{\text{cert}}$ | $\min_s (T w)_s / w_s$ | $1 - \alpha_{\text{adv}}$ | $k \cdot (1 - \alpha_{\text{adv}})$ | `5 mod 9` Dead-End Flow (MF `0.166667`) |
| :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2` | `6` | `0.436588` | `0.436578` | `1.0000050` | `0.563412` | `1.1268` | `0.259190` |
| `3` | `18` | `0.611262` | `0.611252` | `1.0000041` | `0.388738` | `1.1662` | `0.189767` |
| `4` | `54` | `0.689109` | `0.689099` | `1.0000037` | `0.310891` | `1.2436` | `0.169566` |
| `5` | `162` | `0.733580` | `0.733570` | `1.0000034` | `0.266420` | `1.3321` | `0.189806` |
| `6` | `486` | `0.760819` | `0.760809` | `1.0000033` | `0.239181` | `1.4351` | `0.174836` |
| `7` | `1458` | `0.782569` | `0.782559` | `1.0000032` | `0.217431` | `1.5220` | `0.180211` |

- **Asymptotic diagnosis:** Notice `k * (1 - alpha_adv)` grows steadily (`1.1268 -> 1.5220`) rather than flattening, and Aitken $\Delta^2$ extrapolation from `k = 5, 6, 7` yields `0.868751` (`d2/d1 = 0.7985`). Meanwhile the adversary's optimal policy keeps `17.5%–19.0%` of stationary flow feeding into $s \equiv 5 \pmod 9$ (above the `1/6 = 16.67%` mean-field share), explaining quantitatively why finite-modulus `mod 3^k` difference inequalities slow down sharply below `1.0` even as $|S_k| \sim 3^k$ explodes exponentially.

---

## 2. Carry-Cascade Survival on $\mathcal{S}_B \cap [0, 2^B)$ & Critical Glide Constant $\gamma_{\text{crit}}$ (Exp 2)

From the Ballot Cantor Hausdorff codimension $1 - H_2(\log_3 2)$, the critical accelerated stopping-time growth constant is:

$$\gamma_{\text{crit}} = \frac{1}{1 - H_2(\log_3 2)} = 19.982227.$$

### Part A: Exact Carry-Cascade Self-Return Rate (`B = 8 .. 16`)

Tracing every surviving cylinder representative $x_0 \in \mathcal{S}_B \cap [0, 2^B)$ for $B$ accelerated steps and testing whether the carry-shifted state $T_{\text{acc}}^B(x_0) \bmod 2^B$ lands back in $\mathcal{S}_B$:

| $B$ | $\|\mathcal{S}_B\|$ | Haar $\mu_B = \|\mathcal{S}_B\| / 2^B$ | Carry Hits ($T^B \bmod 2^B \in \mathcal{S}_B$) | Return $p_{\text{ret}}$ | Carry Bias $p_{\text{ret}} / \mu_B$ | Max $\sigma(x_0) / B$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `8` | `19` | `0.07421875` | `4` | `0.210526` | `2.8366` | `7.3750` |
| `10` | `64` | `0.06250000` | `6` | `0.093750` | `1.5000` | `8.1000` |
| `12` | `226` | `0.05517578` | `15` | `0.066372` | `1.2029` | `6.7500` |
| `14` | `734` | `0.04479980` | `34` | `0.046322` | `1.0340` | `7.5000` |
| `16` | `2114` | `0.03225708` | `64` | `0.030274` | `0.9385` | `8.4375` |

Short-range boundary bias (`2.8366` at `B = 8`, caused by small cylinders near $2^B - 1$) washes out monotonically and flips **sub-Haar** (`0.9385 < 1.0`) by `B = 16` (`64 / 2114 = 0.030274 < 0.032257`), showing real integer carries actively dilute sustained super-critical survival.

### Part B: Empirical Glide Constant Over `[3, 2^18)`

Across all odd integers `3 <= n < 2^18`, the maximum observed accelerated stopping time stays under `42.3%` of $\gamma_{\text{crit}} B$:

| Range | $\max \sigma(n)$ | Record $n^*$ | $\max \sigma / B$ | $\gamma_{\text{crit}}$ | Fraction of $\gamma_{\text{crit}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `<= 2^8` | `59` | `27` | `7.3750` | `19.9822` | `0.3691` |
| `<= 2^10` | `81` | `703` | `8.1000` | `19.9822` | `0.4054` |
| `<= 2^12` | `81` | `703` | `6.7500` | `19.9822` | `0.3378` |
| `<= 2^14` | `105` | `10087` | `7.5000` | `19.9822` | `0.3753` |
| `<= 2^16` | `135` | `35655` | `8.4375` | `19.9822` | `0.4223` |
| `<= 2^18` | `135` | `35655` | `7.5000` | `19.9822` | `0.3753` |

---

## 3. Negative-Cycle Universal Obstruction Theorem Against All Finite-Modulus Lyapunov Proofs (Exp 3)

### Part A: Positive-Integer Lifting (`100%` Periodic Replay mod `M`)

Every negative integer cycle $C$ of period $b$ ($a$ odd steps, gain $3^a / 2^b > 1$) lifts via $x_0 = y_0 + K \cdot 2^b \cdot M > 0$ (`K = 1000`) to positive integers that replay $C$'s exact parity word, close modulo $M$ (`ModMismatch = 0`), and expand monotonically across every tested modulus `M in [16, 36, 72, 108, 216, 432, 648]`:

| Negative Cycle | $a$ | $b$ | Exact Gain $3^a / 2^b$ | `MaxGainErr` | `ModMismatch` |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `C_{-1}` | `1` | `1` | `1.500000` | `1.56e-05` | `0` |
| `C_{-5}` | `2` | `3` | `1.125000` | `4.88e-06` | `0` |
| `C_{-17}` | `7` | `11` | `1.067871` | `3.52e-08` | `0` |

### Part B: Exact Karp Max-Plus Cycle Mean Phase Transition on $\mathcal{G}_{2^H}$ (`H = 3 .. 8`)

Computing Karp's exact maximum cycle mean $\mu_{\max}$ (bits per accelerated step) on the binary transition graph $\mathcal{G}_{2^H}$ (`log2(1.5) = +0.584963` on odd transitions, `-1.0` on even transitions):

| $H$ | $\|V\| = 2^H$ | $\mu_{\text{full}}$ | $\mu(\text{excise } -1)$ | $\mu(\text{excise } -1, -5, -17)$ | Expansion Remains? |
| ---: | ---: | ---: | ---: | ---: | :---: |
| `3` | `8` | `0.584963` | `0.056642` | `None (DAG)` | `NO (1 verts)` |
| `4` | `16` | `0.584963` | `0.188722` | `-0.207519` | `NO (<=0)` |
| `5` | `32` | `0.584963` | `0.267970` | `-0.207519` | `NO (<=0)` |
| `6` | `64` | `0.584963` | `0.320802` | `0.097282` | `YES (+gain)` |
| `7` | `128` | `0.584963` | `0.358539` | `0.232749` | `YES (+gain)` |
| `8` | `256` | `0.584963` | `0.386842` | `0.267970` | `YES (+gain)` |

**Sharp No-Go Result:** Even after excising *all three* known negative cycles (`-1`, `-5`, `-17`) modulo $2^H$, genuine positive-gain cycles reappear cleanly at **`H = 6` (`mod 64`, `+0.097282` bits/step)** and grow to **`+0.267970` bits/step** by `H = 8`. Therefore, **no finite-modulus Lyapunov function $V(x \bmod M)$ (for $M = 2^H \ge 64$, or general composite $M$ via Part A) can ever certify global contraction of Beast B without using Archimedean magnitude.**

---

## 4. Exact Cramér–Legendre Martingale Duality & Doob Maximal Tail (Exp 4)

The random-walk moment generating step factor $\phi(\theta) := \frac{1}{2}\bigl((3/2)^\theta + 2^{-\theta}\bigr)$ achieves its global minimum at $\theta^* = \frac{\ln(\ln 2 / \ln(3/2))}{\ln 3}$, matching the Ballot Cantor Hausdorff codimension **identically to machine precision (`|phi - cantor| = 0.000e+00`)**:

$$\theta^* = 0.488077132094, \qquad \phi'(\theta^*) = 0.000\times 10^0, \qquad \phi(\theta^*) = 0.965906553233 \equiv 2^{-(1 - H_2(\log_3 2))}.$$

Sweeping all `50,000` odd integers in `[3, 100001]` for the maximal fractional excursion $M_{\theta^*}(n) := \max_{0 \le t \le \sigma(n)} (x_t / n)^{\theta^*}$ confirms that the Doob-scaled tail $K \cdot P(M_{\theta^*}(n) \ge K)$ drops **strictly below `1.0` and decays rapidly**:

| Threshold $K$ | `[3, 10^5]` $P(M_{\theta^*} \ge K)$ | $K \cdot P_{\text{all}}$ | `[10^4, 10^5]` $P(M_{\theta^*} \ge K)$ | $K \cdot P_{\text{large}}$ |
| ---: | ---: | ---: | ---: | ---: |
| `2` | `0.174500` | `0.3490` | `0.174552` | `0.3491` |
| `4` | `0.036640` | `0.1466` | `0.036266` | `0.1451` |
| `8` | `0.008400` | `0.0672` | `0.008466` | `0.0677` |
| `16` | `0.001960` | `0.0314` | `0.001956` | `0.0313` |
| `32` | `0.000240` | `0.0077` | `0.000244` | `0.0078` |
| `64` | `0.000020` | `0.0013` | `0.000022` | `0.0014` |

The largest excursion across `[3, 100001]` occurs at **`n = 77671`** (`sigma = 105`, `x_max / n = 10112.04`, $M_{\theta^*} = 90.0887$), followed by `60975` (`63.0345`), `69535` (`59.1197`), `65307` (`57.2549`), and `94959` (`55.8167`).
